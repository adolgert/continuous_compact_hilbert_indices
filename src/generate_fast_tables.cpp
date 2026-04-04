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

// Build tables using GF(2)^k mismatch-state DP.
// Returns empty Tables{} on failure/invalid input.
//
// geometry_seed: If non-zero, shuffle the candidate s_last values to get
// different valid child geometries for the same Gray code.
static Tables build_tables_gf2(int k, const std::vector<u32> &gray_seq,
                               u64 geometry_seed = 0)
{
    Tables t;
    t.k = k;

    if (k <= 0 || k > 31)
        return {};
    const u32 N = 1u << (u32)k; // number of child cubes
    const u32 S = 1u << (u32)k; // number of mismatch states (GF(2)^k)
    const u32 m = N - 1u;       // number of parent transitions

    if (gray_seq.size() != N)
        return {};
    if (gray_seq[0] != 0u)
        return {}; // start cube must be the origin cube

    t.gray = gray_seq;

    // Build inverse map and validate it's a permutation of [0,2^k).
    t.gray_rank.assign(N, std::numeric_limits<u32>::max());
    for (u32 w = 0; w < N; w++)
    {
        const u32 v = t.gray[w];
        if (v >= N)
            return {};
        if (t.gray_rank[v] != std::numeric_limits<u32>::max())
            return {};
        t.gray_rank[v] = w;
    }

    // k=1 is trivial.
    if (k == 1)
    {
        t.child_entry = {0u, 0u};
        t.child_dir = {0u, 0u};
        return t;
    }

    // Parent transition dimensions d_w: gray[w+1] = gray[w] XOR e_{d_w}.
    std::vector<u8> d(m, 0u);
    for (u32 w = 0; w < m; w++)
    {
        const u32 diff = t.gray[w] ^ t.gray[w + 1u];
        if (!is_pow2(diff))
            return {}; // not a Gray step
        d[w] = (u8)ctz32(diff);
        if ((int)d[w] >= k)
            return {};
    }

    // Layered DP over mismatch state s_w in GF(2)^k.
    //
    // pred_state[(w*S)+s] = predecessor mismatch state at layer w-1 (or -1 if unreachable)
    // pred_axis [(w*S)+s] = axis a used to go from predecessor to s (only valid if reachable and w>0)
    std::vector<i32> pred_state((size_t)N * (size_t)S, -1);
    std::vector<i32> pred_axis((size_t)N * (size_t)S, -1);

    std::vector<u8> cur((size_t)S, 0), nxt((size_t)S, 0);
    cur[0] = 1;
    pred_state[0 * (size_t)S + 0] = -2; // sentinel: start

    // Create shuffled orderings for states and axes if randomizing
    std::vector<u32> state_order(S);
    std::vector<u32> axis_order((size_t)k);
    for (u32 i = 0; i < S; i++) state_order[i] = i;
    for (u32 i = 0; i < (u32)k; i++) axis_order[i] = i;

    std::mt19937_64 rng(geometry_seed);

    for (u32 w = 0; w < m; w++)
    {
        std::fill(nxt.begin(), nxt.end(), 0);
        const u32 required = (u32)d[w];

        // Shuffle iteration order to get different predecessors recorded
        if (geometry_seed != 0)
        {
            std::shuffle(state_order.begin(), state_order.end(), rng);
            std::shuffle(axis_order.begin(), axis_order.end(), rng);
        }

        for (u32 si = 0; si < S; si++)
        {
            u32 s = state_order[si];
            if (!cur[s])
                continue;

            for (u32 ai = 0; ai < (u32)k; ai++)
            {
                u32 a = axis_order[ai];
                const u32 s2 = s ^ (1u << a);
                // Constraint: (s_{w+1})_{d_w} = 1
                if (((s2 >> required) & 1u) == 0u)
                    continue;

                if (!nxt[s2])
                {
                    nxt[s2] = 1;
                    pred_state[(size_t)(w + 1u) * (size_t)S + (size_t)s2] = (i32)s;
                    pred_axis[(size_t)(w + 1u) * (size_t)S + (size_t)s2] = (i32)a;
                }
            }
        }
        cur.swap(nxt);
    }

    // Collect all reachable final mismatch states with Hamming weight 1.
    std::vector<u32> candidates;
    for (u32 s = 0; s < S; s++)
    {
        if (!cur[s])
            continue;
        if (popcount32(s) == 1)
        {
            candidates.push_back(s);
        }
    }

    if (candidates.empty())
        return {}; // should not happen for k>=2

    // Shuffle candidates if a geometry seed is provided
    if (geometry_seed != 0)
    {
        std::mt19937_64 rng(geometry_seed + (u64)k); // Include k to vary per dimension
        std::shuffle(candidates.begin(), candidates.end(), rng);
    }

    // Lambda to reconstruct tables from a given s_last
    auto reconstruct = [&](u32 s_last) -> std::optional<Tables>
    {
        Tables result;
        result.k = k;
        result.gray = t.gray;
        result.gray_rank = t.gray_rank;

        // Reconstruct s_w and dir[w] for w=0..N-2 from predecessor pointers.
        std::vector<u32> s(N, 0u);
        std::vector<u32> dir(N, 0u);

        s[N - 1u] = s_last;
        for (u32 w = N - 1u; w >= 1u; w--)
        {
            const i32 ps = pred_state[(size_t)w * (size_t)S + (size_t)s[w]];
            const i32 ax = pred_axis[(size_t)w * (size_t)S + (size_t)s[w]];
            if (ps < 0 || ax < 0)
                return std::nullopt;
            s[w - 1u] = (u32)ps;
            dir[w - 1u] = (u32)ax;
        }

        // Last cube: its exit is the "finish corner" local mask == gray[last].
        dir[N - 1u] = (u32)ctz32(s_last);

        // Convert mismatch s_w back to child entry corners.
        result.child_entry.assign(N, 0u);
        result.child_dir.assign(N, 0u);
        for (u32 w = 0; w < N; w++)
        {
            result.child_entry[w] = result.gray[w] ^ s[w];
            result.child_dir[w] = dir[w];
        }

        // Consistency checks
        if (result.child_entry[0] != 0u)
            return std::nullopt;
        for (u32 w = 0; w < m; w++)
        {
            const u32 required = (u32)d[w];
            const u32 sw1 = s[w + 1u];
            if (((sw1 >> required) & 1u) == 0u)
                return std::nullopt;
        }
        if (popcount32(s_last) != 1)
            return std::nullopt;

        return result;
    };

    // Try each candidate s_last
    for (u32 s_last : candidates)
    {
        auto result = reconstruct(s_last);
        if (result)
            return *result;
    }

    return {}; // no valid solution found
}

// Family names in priority order for Gray code ownership
static const char* FAMILY_NAMES[] = {"brgc", "theoremd", "balanced", "corollaryb", "random"};
static const int NUM_FAMILIES = 5;

// Get GrayCodeType for a family name
static graygen::GrayCodeType family_to_gray_type(const char* name)
{
    if (strcmp(name, "brgc") == 0) return graygen::GrayCodeType::BRGC;
    if (strcmp(name, "theoremd") == 0) return graygen::GrayCodeType::TheoremD;
    if (strcmp(name, "balanced") == 0) return graygen::GrayCodeType::Balanced;
    if (strcmp(name, "corollaryb") == 0) return graygen::GrayCodeType::CorollaryB;
    if (strcmp(name, "random") == 0) return graygen::GrayCodeType::Random;
    return graygen::GrayCodeType::BRGC;
}

// Step 1: Generate unique Gray codes for all families
static int step1_generate_gray_codes(hilbert_tables_ctx_t* ctx, bool verbose, u64 base_seed)
{
    std::cout << "=== Step 1: Generating unique Gray codes ===\n";

    const int MAX_RANDOM_PER_DIM = 10;
    const int MAX_CONSECUTIVE_FAILURES = 10;

    for (int k = 1; k <= 10; k++)
    {
        std::cout << "  k=" << k << ":\n";
        const u32 size = 1u << k;

        // Process families in priority order
        for (int fi = 0; fi < NUM_FAMILIES; fi++)
        {
            const char* family = FAMILY_NAMES[fi];
            graygen::GrayCodeType gray_type = family_to_gray_type(family);

            if (strcmp(family, "random") == 0)
            {
                // Random: generate multiple Gray codes with uniqueness checking
                int random_count = 0;
                int consecutive_failures = 0;

                for (u64 seed_offset = 0; random_count < MAX_RANDOM_PER_DIM && consecutive_failures < MAX_CONSECUTIVE_FAILURES; seed_offset++)
                {
                    u64 seed = base_seed + seed_offset * 1000 + k;
                    auto gray = graygen::gray_code(k, gray_type, seed);

                    if (gray.empty())
                    {
                        consecutive_failures++;
                        continue;
                    }

                    // Convert to u16 for comparison
                    std::vector<uint16_t> gray16(size);
                    for (u32 w = 0; w < size; w++)
                        gray16[w] = (uint16_t)gray[w];

                    // Check uniqueness across all families
                    if (hilbert_tables_gray_exists(ctx, k, gray16.data()) == 1)
                    {
                        consecutive_failures++;
                        continue;
                    }

                    // Build tables to get gray_rank
                    Tables t = build_tables_gf2(k, gray, seed);
                    if (t.gray.empty())
                    {
                        consecutive_failures++;
                        continue;
                    }

                    // Convert gray_rank to u16
                    std::vector<uint16_t> gray_rank16(size);
                    for (u32 w = 0; w < size; w++)
                        gray_rank16[w] = (uint16_t)t.gray_rank[w];

                    // Get next gray_index for this family
                    int gray_index = hilbert_tables_gray_count(ctx, family, k);

                    // Add the Gray code
                    if (hilbert_tables_add_gray(ctx, family, k, gray_index, gray16.data(), gray_rank16.data()) < 0)
                    {
                        std::cerr << "Failed to write Gray code for " << family << "/k=" << k << "\n";
                        return 1;
                    }

                    random_count++;
                    consecutive_failures = 0;

                    if (verbose)
                        std::cout << "    " << family << "[" << gray_index << "] (seed=" << seed << ")\n";
                }

                if (verbose || random_count > 0)
                    std::cout << "    " << family << ": " << random_count << " unique Gray codes\n";
            }
            else
            {
                // Non-random families: generate at most 1 Gray code
                auto gray = graygen::gray_code(k, gray_type, base_seed);

                if (gray.empty())
                {
                    if (verbose)
                        std::cout << "    " << family << ": not available for k=" << k << "\n";
                    continue;
                }

                // Convert to u16 for comparison
                std::vector<uint16_t> gray16(size);
                for (u32 w = 0; w < size; w++)
                    gray16[w] = (uint16_t)gray[w];

                // Check uniqueness across all families
                if (hilbert_tables_gray_exists(ctx, k, gray16.data()) == 1)
                {
                    std::cout << "    " << family << ": duplicate (already owned by another family)\n";
                    continue;
                }

                // Build tables to get gray_rank
                Tables t = build_tables_gf2(k, gray, base_seed);
                if (t.gray.empty())
                {
                    std::cerr << "    " << family << ": failed to build tables\n";
                    continue;
                }

                // Convert gray_rank to u16
                std::vector<uint16_t> gray_rank16(size);
                for (u32 w = 0; w < size; w++)
                    gray_rank16[w] = (uint16_t)t.gray_rank[w];

                // Add as gray_index=0 (first and only for non-random families)
                if (hilbert_tables_add_gray(ctx, family, k, 0, gray16.data(), gray_rank16.data()) < 0)
                {
                    std::cerr << "Failed to write Gray code for " << family << "/k=" << k << "\n";
                    return 1;
                }

                std::cout << "    " << family << "[0]: added\n";
            }
        }
    }

    return 0;
}

// Helper: Convert Tables to u8 arrays and add path with method attribute
static int add_path_with_method(hilbert_tables_ctx_t* ctx, const char* family, int k,
                                int gi, const Tables& t, const char* method, bool verbose)
{
    const u32 size = 1u << k;

    // Convert to u16
    std::vector<uint16_t> child_entry16(size);
    std::vector<uint16_t> child_dir16(size);
    for (u32 w = 0; w < size; w++)
    {
        child_entry16[w] = (uint16_t)t.child_entry[w];
        child_dir16[w] = (uint16_t)t.child_dir[w];
    }

    // Check uniqueness within this Gray code's paths
    if (hilbert_tables_path_exists(ctx, family, k, gi, child_entry16.data()) == 1)
    {
        return 0; // Already exists, skip (not an error)
    }

    // Get next path_index
    int path_index = hilbert_tables_path_count(ctx, family, k, gi);

    // Add the path
    if (hilbert_tables_add_path(ctx, family, k, gi, path_index, child_entry16.data(), child_dir16.data()) < 0)
    {
        std::cerr << "Failed to write path for " << family << "/k=" << k << "/gi=" << gi << "\n";
        return -1;
    }

    // Set method attribute
    if (hilbert_tables_set_method(ctx, family, k, gi, path_index, method) < 0)
    {
        std::cerr << "Warning: Failed to set method attribute for " << family << "/k=" << k << "/gi=" << gi << "/" << path_index << "\n";
        // Continue anyway - this is not fatal
    }

    if (verbose)
    {
        std::cout << "    " << family << "[" << gi << "][" << path_index << "] method=" << method << "\n";
    }

    return 1; // Success, path added
}

// Step 2: Generate unique child paths for each Gray code
// For BRGC: First generate closed-form solutions (Hamilton, Alt A, Alt B),
//           then fill remaining slots with hub state technique.
// For other families: Use hub state technique exclusively.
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

        // Process each family
        for (int fi = 0; fi < NUM_FAMILIES; fi++)
        {
            const char* family = FAMILY_NAMES[fi];

            // Get number of Gray codes for this family/k
            int gray_count = hilbert_tables_gray_count(ctx, family, k);
            if (gray_count <= 0)
                continue;

            for (int gi = 0; gi < gray_count; gi++)
            {
                // Read the Gray code from HDF5 (don't regenerate - this
                // ensures we get the exact Gray code that was stored)
                const u32 size = 1u << k;
                std::vector<uint16_t> gray16(size);
                if (hilbert_tables_read_gray(ctx, family, k, gi, gray16.data()) < 0)
                {
                    std::cerr << "Failed to read Gray code for " << family
                              << "/k=" << k << "/gi=" << gi << "\n";
                    continue;
                }

                // Convert to u32 for build_tables functions
                std::vector<u32> gray(size);
                for (u32 w = 0; w < size; w++)
                    gray[w] = gray16[w];

                int path_count = hilbert_tables_path_count(ctx, family, k, gi);

                // For BRGC: Use closed-form solutions first (Hamilton, Alt-A, Alt-B)
                // Only if the stored Gray code matches the expected rotated BRGC sequence
                if (strcmp(family, "brgc") == 0 && hilbertgen::is_brgc(k, gray))
                {
                    // 1) Hamilton, 2) Alt-A, 3) Alt-B closed-form solutions
                    auto closed_forms = hilbertgen::generate_brgc_closed_forms(k);
                    for (const auto& [tables, method] : closed_forms)
                    {
                        if (path_count >= max_paths)
                            break;

                        // Convert hilbertgen::Tables to local Tables type
                        Tables t;
                        t.k = tables.k;
                        t.gray = tables.gray;
                        t.gray_rank = tables.gray_rank;
                        t.child_entry = tables.child_entry;
                        t.child_dir = tables.child_dir;

                        int result = add_path_with_method(ctx, family, k, gi, t,
                                                          method.c_str(), verbose);
                        if (result < 0)
                            return 1;
                        if (result > 0)
                            path_count++;
                    }
                }

                // 4) Hub state technique (deterministic, produces one path)
                // This is required to succeed - failure is fatal
                if (path_count < max_paths)
                {
                    try
                    {
                        auto tables = hilbertgen::build_tables_hub_state(k, gray);

                        // Convert to local Tables type
                        Tables t;
                        t.k = tables.k;
                        t.gray = tables.gray;
                        t.gray_rank = tables.gray_rank;
                        t.child_entry = tables.child_entry;
                        t.child_dir = tables.child_dir;

                        int result = add_path_with_method(ctx, family, k, gi, t,
                                                          hilbertgen::METHOD_ALL_ONES, verbose);
                        if (result < 0)
                            return 1;
                        if (result > 0)
                            path_count++;
                    }
                    catch (const std::exception& e)
                    {
                        // Hub state failure is FATAL - do not silently fall back to GF2 DP
                        std::cerr << "FATAL: Hub state failed for " << family
                                  << "/k=" << k << "/gi=" << gi << ": " << e.what() << "\n";
                        return 1;
                    }
                }

                // 5) Fill remaining slots with random GF2 DP method (using different seeds)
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

                    int result = add_path_with_method(ctx, family, k, gi, t,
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
                        // Path already exists (duplicate)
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
