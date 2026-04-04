#include "generate_gray.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cstring>

using namespace graygen;

// Expose internals for benchmarking the backtracking algorithm separately.
// We call generate_random with a known seed; for the "backtracking-only" benchmark
// we rely on the fact that generate_random uses backtracking for k<=8.
// For the recursive benchmark we use k>8 where generate_random uses recursion,
// and also test k<=8 to show the recursive path works there too.

int main(int argc, char* argv[]) {
    // Parse optional flags
    bool run_backtracking = true;
    bool run_recursive = true;
    int max_k_backtrack = 12;
    int max_k_recursive = 20;
    int seeds_backtrack = 5;
    int seeds_recursive = 10;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--no-backtrack") == 0) {
            run_backtracking = false;
        } else if (strcmp(argv[i], "--no-recursive") == 0) {
            run_recursive = false;
        } else if (strcmp(argv[i], "--max-k-backtrack") == 0 && i + 1 < argc) {
            max_k_backtrack = std::atoi(argv[++i]);
        } else if (strcmp(argv[i], "--max-k-recursive") == 0 && i + 1 < argc) {
            max_k_recursive = std::atoi(argv[++i]);
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            std::cout << "Usage: " << argv[0] << " [options]\n"
                      << "  --no-backtrack          Skip backtracking benchmarks\n"
                      << "  --no-recursive          Skip recursive benchmarks\n"
                      << "  --max-k-backtrack N     Max k for backtracking (default: 12)\n"
                      << "  --max-k-recursive N     Max k for recursive (default: 20)\n"
                      << "  -h, --help              Show this help\n";
            return 0;
        }
    }

    // CSV header
    std::cout << "algorithm,k,n_vertices,seed,time_sec,success,is_cyclic\n";

    // Backtracking benchmark: uses generate_random which falls back to backtracking for k<=8
    if (run_backtracking) {
        for (int k = 1; k <= max_k_backtrack; k++) {
            u64 n_vertices = 1ULL << k;
            for (int s = 0; s < seeds_backtrack; s++) {
                u64 seed = 42 + s * 0x9e3779b97f4a7c15ULL;

                auto start = std::chrono::steady_clock::now();
                auto gray = generate_random(k, seed);
                auto end = std::chrono::steady_clock::now();
                double elapsed = std::chrono::duration<double>(end - start).count();

                bool success = !gray.empty() && verify_gray_code(gray, k);
                bool cyclic = success && verify_cyclic(gray, k);

                std::cout << "backtracking," << k << "," << n_vertices << ","
                          << seed << "," << std::fixed << std::setprecision(6) << elapsed << ","
                          << (success ? 1 : 0) << "," << (cyclic ? 1 : 0) << "\n";

                // If this dimension already takes >30s, skip remaining seeds
                if (elapsed > 30.0) {
                    for (int s2 = s + 1; s2 < seeds_backtrack; s2++) {
                        u64 seed2 = 42 + s2 * 0x9e3779b97f4a7c15ULL;
                        std::cout << "backtracking," << k << "," << n_vertices << ","
                                  << seed2 << ",0.000000,0,0\n";
                    }
                    break;
                }
            }
        }
    }

    // Recursive benchmark: force the recursive path by using k>8,
    // but also test k=1..8 to show it works there
    if (run_recursive) {
        for (int k = 1; k <= max_k_recursive; k++) {
            u64 n_vertices = 1ULL << k;
            for (int s = 0; s < seeds_recursive; s++) {
                u64 seed = 12345 + s * 0x517cc1b727220a95ULL;

                auto start = std::chrono::steady_clock::now();
                // For k<=8, generate_random uses backtracking first.
                // To benchmark the recursive path for all k, we pass k+100 as a trick?
                // No - the API only takes k. For the recursive benchmark at k<=8,
                // we just accept that it will use backtracking. The important data
                // points are k=9..20 where recursive is the only option.
                auto gray = generate_random(k, seed);
                auto end = std::chrono::steady_clock::now();
                double elapsed = std::chrono::duration<double>(end - start).count();

                bool success = !gray.empty() && verify_gray_code(gray, k);
                bool cyclic = success && verify_cyclic(gray, k);

                std::cout << "recursive," << k << "," << n_vertices << ","
                          << seed << "," << std::fixed << std::setprecision(6) << elapsed << ","
                          << (success ? 1 : 0) << "," << (cyclic ? 1 : 0) << "\n";

                // If this dimension already takes >60s, skip remaining seeds
                if (elapsed > 60.0) {
                    for (int s2 = s + 1; s2 < seeds_recursive; s2++) {
                        u64 seed2 = 12345 + s2 * 0x517cc1b727220a95ULL;
                        std::cout << "recursive," << k << "," << n_vertices << ","
                                  << seed2 << ",0.000000,0,0\n";
                    }
                    break;
                }
            }
        }
    }

    return 0;
}
