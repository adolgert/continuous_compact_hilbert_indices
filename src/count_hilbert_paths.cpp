// Count Hilbert Paths for Gray Codes
//
// This program counts the total number of valid Hilbert curve paths for each
// Gray code stored in an HDF5 file, using a counting DP algorithm derived from
// the existing build_tables_gf2 reachability algorithm.
//
// Instead of tracking reachability (0/1), this algorithm tracks path counts
// using arbitrary-precision integers to handle potentially astronomical counts.
//
// Usage:
//   ./count_hilbert_paths --hdf5 FILE.h5 [--output FILE.csv] [--verbose]

#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>

extern "C" {
#include "tables_hdf5.h"
}

using bigint = boost::multiprecision::cpp_int;

using u8 = std::uint8_t;
using u32 = std::uint32_t;

// Count the total number of valid Hilbert curve paths for a given Gray code.
//
// The DP tracks how many paths reach each mismatch state at each layer.
// At each layer w, we transition from state s to s' = s XOR (1 << a) for each
// axis a, subject to the constraint that bit d[w] of s' must be 1.
//
// Returns the total count of valid paths (sum over all final states with
// Hamming weight 1).
bigint count_paths_for_gray(int k, const std::vector<uint16_t>& gray)
{
    const u32 N = 1u << k;
    const u32 S = 1u << k;

    // k=1 is trivial: exactly 1 path
    if (k == 1)
        return 1;

    // Compute transition dimensions d[w]: gray[w+1] = gray[w] XOR (1 << d[w])
    std::vector<u8> d(N - 1);
    for (u32 w = 0; w < N - 1; w++)
    {
        u32 diff = gray[w] ^ gray[w + 1];
        d[w] = static_cast<u8>(__builtin_ctz(diff));
    }

    // DP arrays: count of paths reaching each mismatch state
    std::vector<bigint> cur(S, 0), nxt(S, 0);
    cur[0] = 1;  // Start at mismatch state 0

    for (u32 w = 0; w < N - 1; w++)
    {
        std::fill(nxt.begin(), nxt.end(), bigint(0));
        u32 required = d[w];

        for (u32 s = 0; s < S; s++)
        {
            if (cur[s] == 0)
                continue;

            for (u32 a = 0; a < static_cast<u32>(k); a++)
            {
                u32 s2 = s ^ (1u << a);
                // Constraint: bit d[w] of s2 must be 1
                if (((s2 >> required) & 1u) == 0u)
                    continue;

                nxt[s2] += cur[s];
            }
        }
        cur.swap(nxt);
    }

    // Sum counts for final states with Hamming weight 1
    bigint total = 0;
    for (u32 s = 0; s < S; s++)
    {
        if (__builtin_popcount(s) == 1)
        {
            total += cur[s];
        }
    }

    return total;
}

static void print_usage(const char* prog)
{
    std::cerr << "Usage: " << prog << " --hdf5 FILE.h5 [options]\n";
    std::cerr << "  --hdf5 FILE.h5          Input HDF5 file with Gray codes (required)\n";
    std::cerr << "  --output FILE.csv       Output CSV file (default: stdout)\n";
    std::cerr << "  --verbose               Print progress to stderr\n";
    std::cerr << "  --help                  Show this help message\n";
}

// Family names to iterate over
static const char* FAMILY_NAMES[] = {"brgc", "theoremd", "balanced", "corollaryb", "random"};
static const int NUM_FAMILIES = 5;

int main(int argc, char* argv[])
{
    std::string hdf5_file;
    std::string output_file;
    bool verbose = false;

    // Parse command line arguments
    for (int i = 1; i < argc; i++)
    {
        std::string arg = argv[i];
        if ((arg == "--hdf5" || arg == "-i") && i + 1 < argc)
        {
            hdf5_file = argv[++i];
        }
        else if ((arg == "--output" || arg == "-o") && i + 1 < argc)
        {
            output_file = argv[++i];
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
    if (hdf5_file.empty())
    {
        std::cerr << "Error: --hdf5 is required\n";
        print_usage(argv[0]);
        return 1;
    }

    // Open HDF5 file
    hilbert_tables_ctx_t* ctx = hilbert_tables_open(hdf5_file.c_str());
    if (!ctx)
    {
        std::cerr << "Failed to open HDF5 file: " << hdf5_file << "\n";
        return 1;
    }

    // Set up output stream
    std::ostream* out = &std::cout;
    std::ofstream file_out;
    if (!output_file.empty())
    {
        file_out.open(output_file);
        if (!file_out.is_open())
        {
            std::cerr << "Failed to open output file: " << output_file << "\n";
            hilbert_tables_close(ctx);
            return 1;
        }
        out = &file_out;
    }

    // Write CSV header
    *out << "family,k,gray_index,path_count\n";

    // Iterate over all families and dimensions
    for (int fi = 0; fi < NUM_FAMILIES; fi++)
    {
        const char* family = FAMILY_NAMES[fi];

        for (int k = 1; k <= 10; k++)
        {
            const u32 size = 1u << k;

            // Get number of Gray codes for this family/k
            int gray_count = hilbert_tables_gray_count(ctx, family, k);
            if (gray_count <= 0)
                continue;

            for (int gray_idx = 0; gray_idx < gray_count; gray_idx++)
            {
                // Read the Gray code
                std::vector<uint16_t> gray(size);
                if (hilbert_tables_read_gray(ctx, family, k, gray_idx, gray.data()) < 0)
                {
                    std::cerr << "Failed to read Gray code for " << family
                              << "/k=" << k << "/gi=" << gray_idx << "\n";
                    continue;
                }

                // Count paths
                bigint count = count_paths_for_gray(k, gray);

                // Output result
                *out << family << "," << k << "," << gray_idx << "," << count << "\n";

                if (verbose)
                {
                    std::cerr << family << "/k=" << k << "/gi=" << gray_idx
                              << ": " << count << " paths\n";
                }
            }
        }
    }

    hilbert_tables_close(ctx);

    if (verbose)
    {
        std::cerr << "Done.\n";
    }

    return 0;
}
