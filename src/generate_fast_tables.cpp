// Fast Hilbert table generator using GF(2)^k mismatch-state DP.
//
// Two-step generation process:
//   Step 1: Generate unique Gray codes for all families
//   Step 2: Generate unique child paths for each Gray code
//
// Family priority order for Gray code ownership:
//   brgc > theoremd > balanced > corollaryb > random
//
// Usage:
//   ./generate_fast_tables --output FILE.h5 [options]
//     --output FILE.h5        Output HDF5 file (required)
//     --verbose               Print detailed output

#include "closed_form_brgc.h"
#include "generate_gray.h"

extern "C" {
#include "tables_hdf5.h"
}

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <string>
#include <vector>

namespace hilbertgen_fast
{

using u8 = std::uint8_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i32 = std::int32_t;

static inline int ctz32(u32 x)
{
    assert(x != 0u);
    return __builtin_ctz(x);
}
static inline int popcount32(u32 x) { return __builtin_popcount(x); }
static inline bool is_pow2(u32 x) { return x && ((x & (x - 1u)) == 0u); }

// Local Tables structure (same layout as hilbertgen::Tables).
struct Tables
{
    int k = 0;
    std::vector<u32> gray;        // w -> vertex label (bitmask)
    std::vector<u32> gray_rank;   // vertex label -> w
    std::vector<u32> child_entry; // w -> entry corner bitmask (local)
    std::vector<u32> child_dir;   // w -> exit direction index (0..k-1)
};

// ---------------------------------------------------------------------------
// Gray code validation and inverse map
// ---------------------------------------------------------------------------

// Validate that gray_seq is a Hamiltonian path on Q_k starting at 0,
// and populate gray_rank (the inverse permutation) and transition
// dimensions d[w] where gray[w+1] = gray[w] XOR e_{d[w]}.
// Returns false on invalid input.
static bool validate_gray_code(int k, const std::vector<u32> &gray_seq,
                               std::vector<u32> &gray_rank,
                               std::vector<u8> &transitions)
{
    const u32 N = 1u << (u32)k;
    const u32 m = N - 1u;

    if (gray_seq.size() != N)
        return false;
    if (gray_seq[0] != 0u)
        return false;

    gray_rank.assign(N, std::numeric_limits<u32>::max());
    for (u32 w = 0; w < N; w++)
    {
        const u32 v = gray_seq[w];
        if (v >= N)
            return false;
        if (gray_rank[v] != std::numeric_limits<u32>::max())
            return false;
        gray_rank[v] = w;
    }

    transitions.resize(m);
    for (u32 w = 0; w < m; w++)
    {
        const u32 diff = gray_seq[w] ^ gray_seq[w + 1u];
        if (!is_pow2(diff))
            return false;
        transitions[w] = (u8)ctz32(diff);
        if ((int)transitions[w] >= k)
            return false;
    }

    return true;
}

// ---------------------------------------------------------------------------
// Mismatch-state DP forward pass
// ---------------------------------------------------------------------------

// Iteration order for the DP. When geometry_seed is 0, axes and states are
// visited in natural order and the DP is deterministic. A nonzero seed
// shuffles the iteration order so that a different predecessor is recorded
// at each step, producing a different valid path through the same Gray code.
struct DPIterationOrder
{
    std::vector<u32> state_order;
    std::vector<u32> axis_order;

    DPIterationOrder(int k, u32 num_states, u64 geometry_seed)
        : state_order(num_states), axis_order((size_t)k)
    {
        for (u32 i = 0; i < num_states; i++) state_order[i] = i;
        for (u32 i = 0; i < (u32)k; i++) axis_order[i] = i;

        if (geometry_seed != 0)
        {
            std::mt19937_64 rng(geometry_seed);
            std::shuffle(state_order.begin(), state_order.end(), rng);
            std::shuffle(axis_order.begin(), axis_order.end(), rng);
        }
    }

    void reshuffle(std::mt19937_64 &rng)
    {
        std::shuffle(state_order.begin(), state_order.end(), rng);
        std::shuffle(axis_order.begin(), axis_order.end(), rng);
    }
};

// Result of the forward pass: predecessor pointers for reconstruction.
struct DPResult
{
    u32 N;   // 2^k
    u32 S;   // number of mismatch states (also 2^k)
    std::vector<i32> pred_state; // (layer * S) + state -> predecessor state
    std::vector<i32> pred_axis;  // (layer * S) + state -> axis used
    std::vector<u32> candidates; // reachable final states with Hamming weight 1
};

// Run the layered mismatch-state DP.
//
// At each layer w, state s can transition to s' = s XOR e_a along axis a,
// subject to the constraint that bit d_w is set in s'. This constraint
// comes from the seam condition between adjacent child cubes.
//
// The forward pass records, for each reachable (layer, state), which
// predecessor state and axis led to it. The terminal condition requires
// Hamming weight 1, ensuring the final mismatch can be resolved by a
// single axis flip.
static DPResult dp_forward(int k, const std::vector<u8> &transitions,
                           u64 geometry_seed)
{
    const u32 N = 1u << (u32)k;
    const u32 m = N - 1u;

    DPResult result;
    result.N = N;
    result.S = N;  // mismatch states live in GF(2)^k, same cardinality as vertices
    result.pred_state.assign((size_t)N * (size_t)N, -1);
    result.pred_axis.assign((size_t)N * (size_t)N, -1);

    std::vector<u8> cur((size_t)N, 0), nxt((size_t)N, 0);
    cur[0] = 1;
    result.pred_state[0] = -2; // sentinel: start

    DPIterationOrder order(k, N, geometry_seed);
    std::mt19937_64 rng(geometry_seed);

    for (u32 w = 0; w < m; w++)
    {
        std::fill(nxt.begin(), nxt.end(), 0);
        const u32 required = (u32)transitions[w];

        if (geometry_seed != 0)
            order.reshuffle(rng);

        for (u32 si = 0; si < N; si++)
        {
            u32 s = order.state_order[si];
            if (!cur[s])
                continue;

            for (u32 ai = 0; ai < (u32)k; ai++)
            {
                u32 a = order.axis_order[ai];
                const u32 s2 = s ^ (1u << a);
                if (((s2 >> required) & 1u) == 0u)
                    continue;

                if (!nxt[s2])
                {
                    nxt[s2] = 1;
                    result.pred_state[(size_t)(w + 1u) * (size_t)N + (size_t)s2] = (i32)s;
                    result.pred_axis[(size_t)(w + 1u) * (size_t)N + (size_t)s2] = (i32)a;
                }
            }
        }
        cur.swap(nxt);
    }

    // Collect reachable final states with Hamming weight 1.
    for (u32 s = 0; s < N; s++)
    {
        if (cur[s] && popcount32(s) == 1)
            result.candidates.push_back(s);
    }

    // Shuffle candidates to explore different solutions.
    if (geometry_seed != 0)
    {
        std::mt19937_64 candidate_rng(geometry_seed + (u64)k);
        std::shuffle(result.candidates.begin(), result.candidates.end(), candidate_rng);
    }

    return result;
}

// ---------------------------------------------------------------------------
// Reconstruction from a terminal mismatch state
// ---------------------------------------------------------------------------

// Walk backwards through the DP predecessor pointers to recover the full
// mismatch sequence and convert it to child_entry / child_dir tables.
static std::optional<Tables> reconstruct(int k, const std::vector<u32> &gray,
                                         const std::vector<u32> &gray_rank,
                                         const std::vector<u8> &transitions,
                                         const DPResult &dp, u32 s_last)
{
    const u32 N = dp.N;
    const u32 S = dp.S;
    const u32 m = N - 1u;

    std::vector<u32> s(N, 0u);
    std::vector<u32> dir(N, 0u);

    s[N - 1u] = s_last;
    for (u32 w = N - 1u; w >= 1u; w--)
    {
        const i32 ps = dp.pred_state[(size_t)w * (size_t)S + (size_t)s[w]];
        const i32 ax = dp.pred_axis[(size_t)w * (size_t)S + (size_t)s[w]];
        if (ps < 0 || ax < 0)
            return std::nullopt;
        s[w - 1u] = (u32)ps;
        dir[w - 1u] = (u32)ax;
    }

    dir[N - 1u] = (u32)ctz32(s_last);

    Tables result;
    result.k = k;
    result.gray = gray;
    result.gray_rank = gray_rank;
    result.child_entry.assign(N, 0u);
    result.child_dir.assign(N, 0u);
    for (u32 w = 0; w < N; w++)
    {
        result.child_entry[w] = gray[w] ^ s[w];
        result.child_dir[w] = dir[w];
    }

    // Consistency checks.
    if (result.child_entry[0] != 0u)
        return std::nullopt;
    for (u32 w = 0; w < m; w++)
    {
        if (((s[w + 1u] >> transitions[w]) & 1u) == 0u)
            return std::nullopt;
    }
    if (popcount32(s_last) != 1)
        return std::nullopt;

    return result;
}

// ---------------------------------------------------------------------------
// Top-level DP table builder
// ---------------------------------------------------------------------------

// Build tables using GF(2)^k mismatch-state DP.
// Returns empty Tables{} on failure/invalid input.
//
// geometry_seed: If non-zero, shuffle the iteration order to get
// different valid child geometries for the same Gray code.
static Tables build_tables_gf2(int k, const std::vector<u32> &gray_seq,
                               u64 geometry_seed = 0)
{
    if (k <= 0 || k > 31)
        return {};

    std::vector<u32> gray_rank;
    std::vector<u8> transitions;
    if (!validate_gray_code(k, gray_seq, gray_rank, transitions))
        return {};

    // k=1 is trivial.
    if (k == 1)
    {
        Tables t;
        t.k = k;
        t.gray = gray_seq;
        t.gray_rank = gray_rank;
        t.child_entry = {0u, 0u};
        t.child_dir = {0u, 0u};
        return t;
    }

    DPResult dp = dp_forward(k, transitions, geometry_seed);

    if (dp.candidates.empty())
        return {};

    for (u32 s_last : dp.candidates)
    {
        auto result = reconstruct(k, gray_seq, gray_rank, transitions, dp, s_last);
        if (result)
            return *result;
    }

    return {};
}

// ---------------------------------------------------------------------------
// HDF5 storage helpers
// ---------------------------------------------------------------------------

// Family names in priority order for Gray code ownership.
static const char* FAMILY_NAMES[] = {"brgc", "theoremd", "balanced", "corollaryb", "random"};
static const int NUM_FAMILIES = 5;

static graygen::GrayCodeType family_to_gray_type(const char* name)
{
    if (strcmp(name, "brgc") == 0) return graygen::GrayCodeType::BRGC;
    if (strcmp(name, "theoremd") == 0) return graygen::GrayCodeType::TheoremD;
    if (strcmp(name, "balanced") == 0) return graygen::GrayCodeType::Balanced;
    if (strcmp(name, "corollaryb") == 0) return graygen::GrayCodeType::CorollaryB;
    if (strcmp(name, "random") == 0) return graygen::GrayCodeType::Random;
    return graygen::GrayCodeType::BRGC;
}

// Convert a Tables struct to u16 arrays and store as a new path in HDF5,
// with a method attribute describing how the path was generated.
// Returns 1 if stored, 0 if duplicate (already exists), -1 on error.
static int store_path(hilbert_tables_ctx_t* ctx, const char* family, int k,
                      int gi, const Tables& t, const char* method, bool verbose)
{
    const u32 size = 1u << k;

    std::vector<uint16_t> child_entry16(size);
    std::vector<uint16_t> child_dir16(size);
    for (u32 w = 0; w < size; w++)
    {
        child_entry16[w] = (uint16_t)t.child_entry[w];
        child_dir16[w] = (uint16_t)t.child_dir[w];
    }

    if (hilbert_tables_path_exists(ctx, family, k, gi, child_entry16.data()) == 1)
        return 0;

    int path_index = hilbert_tables_path_count(ctx, family, k, gi);

    if (hilbert_tables_add_path(ctx, family, k, gi, path_index, child_entry16.data(), child_dir16.data()) < 0)
    {
        std::cerr << "Failed to write path for " << family << "/k=" << k << "/gi=" << gi << "\n";
        return -1;
    }

    if (hilbert_tables_set_method(ctx, family, k, gi, path_index, method) < 0)
    {
        std::cerr << "Warning: Failed to set method attribute for " << family
                  << "/k=" << k << "/gi=" << gi << "/" << path_index << "\n";
    }

    if (verbose)
    {
        std::cout << "    " << family << "[" << gi << "][" << path_index << "] method=" << method << "\n";
    }

    return 1;
}

// Generate a Gray code, check that it is unique across all families,
// and store it in HDF5 along with its inverse map. Builds tables
// internally to obtain gray_rank.
// Returns 1 if stored, 0 if duplicate or generation failed, -1 on error.
static int generate_and_store_gray(hilbert_tables_ctx_t* ctx, const char* family,
                                   int k, graygen::GrayCodeType gray_type,
                                   u64 seed, bool verbose)
{
    const u32 size = 1u << k;

    auto gray = graygen::gray_code(k, gray_type, seed);
    if (gray.empty())
        return 0;

    std::vector<uint16_t> gray16(size);
    for (u32 w = 0; w < size; w++)
        gray16[w] = (uint16_t)gray[w];

    if (hilbert_tables_gray_exists(ctx, k, gray16.data()) == 1)
        return 0;

    Tables t = build_tables_gf2(k, gray, seed);
    if (t.gray.empty())
        return 0;

    std::vector<uint16_t> gray_rank16(size);
    for (u32 w = 0; w < size; w++)
        gray_rank16[w] = (uint16_t)t.gray_rank[w];

    int gray_index = hilbert_tables_gray_count(ctx, family, k);

    if (hilbert_tables_add_gray(ctx, family, k, gray_index, gray16.data(), gray_rank16.data()) < 0)
    {
        std::cerr << "Failed to write Gray code for " << family << "/k=" << k << "\n";
        return -1;
    }

    if (verbose)
        std::cout << "    " << family << "[" << gray_index << "] (seed=" << seed << ")\n";

    return 1;
}

// ---------------------------------------------------------------------------
// Step 1: Generate unique Gray codes for all families
// ---------------------------------------------------------------------------

static int step1_generate_gray_codes(hilbert_tables_ctx_t* ctx, bool verbose, u64 base_seed)
{
    std::cout << "=== Step 1: Generating unique Gray codes ===\n";

    // Gray codes are cheap to generate, so 10 consecutive failures
    // (duplicates or invalid codes) is enough to conclude we've
    // exhausted the family's diversity at this dimension.
    const int MAX_RANDOM_PER_DIM = 10;
    const int MAX_CONSECUTIVE_FAILURES = 10;

    for (int k = 1; k <= 10; k++)
    {
        std::cout << "  k=" << k << ":\n";

        for (int fi = 0; fi < NUM_FAMILIES; fi++)
        {
            const char* family = FAMILY_NAMES[fi];
            graygen::GrayCodeType gray_type = family_to_gray_type(family);

            if (strcmp(family, "random") == 0)
            {
                int random_count = 0;
                int consecutive_failures = 0;

                for (u64 seed_offset = 0;
                     random_count < MAX_RANDOM_PER_DIM &&
                     consecutive_failures < MAX_CONSECUTIVE_FAILURES;
                     seed_offset++)
                {
                    u64 seed = base_seed + seed_offset * 1000 + k;
                    int result = generate_and_store_gray(ctx, family, k, gray_type, seed, verbose);
                    if (result < 0)
                        return 1;
                    if (result > 0)
                    {
                        random_count++;
                        consecutive_failures = 0;
                    }
                    else
                    {
                        consecutive_failures++;
                    }
                }

                if (verbose || random_count > 0)
                    std::cout << "    " << family << ": " << random_count << " unique Gray codes\n";
            }
            else
            {
                int result = generate_and_store_gray(ctx, family, k, gray_type, base_seed, verbose);
                if (result < 0)
                    return 1;
                if (result > 0)
                    std::cout << "    " << family << "[0]: added\n";
                else if (verbose)
                    std::cout << "    " << family << ": duplicate (already owned by another family)\n";
            }
        }
    }

    return 0;
}

// ---------------------------------------------------------------------------
// Step 2: Generate unique child paths for each Gray code
// ---------------------------------------------------------------------------

// For BRGC: First generate closed-form solutions (Hamilton, Alt A, Alt B),
//           then the hub state path, then fill with random DP paths.
// For other families: Hub state first, then random DP paths.
static int step2_generate_paths(hilbert_tables_ctx_t* ctx, bool verbose, u64 base_seed)
{
    std::cout << "\n=== Step 2: Generating unique child paths ===\n";

    const int MAX_PATHS_1D = 1;
    const int MAX_PATHS_2D = 5;
    const int MAX_PATHS_3D_PLUS = 10;

    for (int k = 1; k <= 10; k++)
    {
        std::cout << "  k=" << k << ":\n";

        int max_paths = (k == 1) ? MAX_PATHS_1D : (k == 2) ? MAX_PATHS_2D : MAX_PATHS_3D_PLUS;

        for (int fi = 0; fi < NUM_FAMILIES; fi++)
        {
            const char* family = FAMILY_NAMES[fi];

            int gray_count = hilbert_tables_gray_count(ctx, family, k);
            if (gray_count <= 0)
                continue;

            for (int gi = 0; gi < gray_count; gi++)
            {
                const u32 size = 1u << k;
                std::vector<uint16_t> gray16(size);
                if (hilbert_tables_read_gray(ctx, family, k, gi, gray16.data()) < 0)
                {
                    std::cerr << "Failed to read Gray code for " << family
                              << "/k=" << k << "/gi=" << gi << "\n";
                    continue;
                }

                std::vector<u32> gray(size);
                for (u32 w = 0; w < size; w++)
                    gray[w] = gray16[w];

                int path_count = hilbert_tables_path_count(ctx, family, k, gi);

                // BRGC closed-form solutions: Hamilton, Alt-A, Alt-B.
                if (strcmp(family, "brgc") == 0 && hilbertgen::is_brgc(k, gray))
                {
                    auto closed_forms = hilbertgen::generate_brgc_closed_forms(k);
                    for (const auto& [tables, method] : closed_forms)
                    {
                        if (path_count >= max_paths)
                            break;

                        Tables t;
                        t.k = tables.k;
                        t.gray = tables.gray;
                        t.gray_rank = tables.gray_rank;
                        t.child_entry = tables.child_entry;
                        t.child_dir = tables.child_dir;

                        int result = store_path(ctx, family, k, gi, t,
                                                method.c_str(), verbose);
                        if (result < 0)
                            return 1;
                        if (result > 0)
                            path_count++;
                    }
                }

                // Hub state path (Theorem X guarantees this succeeds for any
                // Hamiltonian Gray code, so failure here indicates a bug).
                if (path_count < max_paths)
                {
                    try
                    {
                        auto tables = hilbertgen::build_tables_hub_state(k, gray);

                        Tables t;
                        t.k = tables.k;
                        t.gray = tables.gray;
                        t.gray_rank = tables.gray_rank;
                        t.child_entry = tables.child_entry;
                        t.child_dir = tables.child_dir;

                        int result = store_path(ctx, family, k, gi, t,
                                                hilbertgen::METHOD_ALL_ONES, verbose);
                        if (result < 0)
                            return 1;
                        if (result > 0)
                            path_count++;
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "FATAL: Hub state failed for " << family
                                  << "/k=" << k << "/gi=" << gi << ": " << e.what() << "\n";
                        return 1;
                    }
                }

                // Fill remaining slots with random DP paths. The DP solution
                // space grows exponentially with k, so duplicates are rare for
                // k >= 4. We allow 100 consecutive failures (vs 10 for Gray
                // code generation in step 1) because path uniqueness checking
                // is cheap and the combinatorial space is larger.
                int consecutive_failures = 0;
                const int MAX_CONSECUTIVE_FAILURES = 100;
                u64 geometry_seed = base_seed + k * 1000 + gi * 100;

                while (path_count < max_paths && consecutive_failures < MAX_CONSECUTIVE_FAILURES)
                {
                    Tables t = build_tables_gf2(k, gray, geometry_seed++);
                    if (t.k == 0)
                    {
                        consecutive_failures++;
                        continue;
                    }

                    int result = store_path(ctx, family, k, gi, t,
                                            hilbertgen::METHOD_RANDOM, verbose);
                    if (result < 0)
                        return 1;
                    if (result > 0)
                    {
                        path_count++;
                        consecutive_failures = 0;
                    }
                    else
                    {
                        consecutive_failures++;
                    }
                }

                if (!verbose && path_count > 0)
                    std::cout << "    " << family << "[" << gi << "]: " << path_count << " paths\n";
            }
        }
    }

    return 0;
}

} // namespace hilbertgen_fast

static void print_usage(const char *prog)
{
    std::cerr << "Usage: " << prog << " --output FILE.h5 [options]\n";
    std::cerr << "  --output FILE.h5        Output HDF5 file (required)\n";
    std::cerr << "  --seed N                Base random seed (default: 12345)\n";
    std::cerr << "  --append                Append to existing file instead of truncating\n";
    std::cerr << "  --verbose               Print detailed output\n";
}

int main(int argc, char *argv[])
{
    using namespace hilbertgen_fast;

    // Parse command line arguments
    std::string output_file;
    u64 seed = 12345;
    bool append_mode = false;
    bool verbose = false;

    for (int i = 1; i < argc; i++)
    {
        std::string arg = argv[i];
        if (arg == "--output" && i + 1 < argc)
        {
            output_file = argv[++i];
        }
        else if (arg == "--seed" && i + 1 < argc)
        {
            seed = std::stoull(argv[++i]);
        }
        else if (arg == "--append")
        {
            append_mode = true;
        }
        else if (arg == "--verbose" || arg == "-v")
        {
            verbose = true;
        }
        else if (arg == "--help" || arg == "-h")
        {
            print_usage(argv[0]);
            return 0;
        }
        else
        {
            std::cerr << "Unknown argument: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    // Validate required arguments
    if (output_file.empty())
    {
        std::cerr << "Error: --output is required\n";
        print_usage(argv[0]);
        return 1;
    }

    // Open or create HDF5 file
    hilbert_tables_ctx_t *ctx;
    if (append_mode)
    {
        ctx = hilbert_tables_open_rw(output_file.c_str());
    }
    else
    {
        ctx = hilbert_tables_create(output_file.c_str());
    }
    if (!ctx)
    {
        std::cerr << "Failed to open/create HDF5 file: " << output_file << "\n";
        return 1;
    }

    std::cout << "Generating Hilbert tables to " << output_file << "...\n\n";

    // Step 1: Generate unique Gray codes
    if (step1_generate_gray_codes(ctx, verbose, seed) != 0)
    {
        hilbert_tables_close(ctx);
        return 1;
    }

    // Step 2: Generate unique child paths
    if (step2_generate_paths(ctx, verbose, seed) != 0)
    {
        hilbert_tables_close(ctx);
        return 1;
    }

    hilbert_tables_close(ctx);
    std::cout << "\nDone. Wrote " << output_file << "\n";
    return 0;
}
