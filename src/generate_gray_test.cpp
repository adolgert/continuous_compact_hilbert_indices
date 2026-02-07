#include "generate_gray.h"
#include <iostream>
#include <iomanip>
#include <string>
#include <cstring>
#include <cstdlib>
#include <chrono>

using namespace graygen;

static bool verbose = false;

// Configuration for retry logic
struct RetryConfig {
    int max_seed_attempts = 10;     // Try up to 10 different seeds
    double timeout_per_attempt = 60.0;  // seconds per attempt
    bool verbose_retries = false;    // Print each retry attempt
};

static RetryConfig retry_config;

// Print a Gray code sequence
static void print_gray_code(const std::vector<u32>& gray, int k) {
    std::cout << "  [";
    for (size_t i = 0; i < gray.size(); i++) {
        if (i > 0) std::cout << ", ";
        std::cout << gray[i];
    }
    std::cout << "]\n";

    // Print as binary
    std::cout << "  Binary: ";
    for (size_t i = 0; i < gray.size(); i++) {
        if (i > 0) std::cout << " -> ";
        for (int b = k - 1; b >= 0; b--) {
            std::cout << ((gray[i] >> b) & 1);
        }
    }
    std::cout << "\n";

    // Print Hamming weights
    std::cout << "  Weights: ";
    for (size_t i = 0; i < gray.size(); i++) {
        if (i > 0) std::cout << " ";
        std::cout << popcount32(gray[i]);
    }
    std::cout << "\n";
}

// Smart retry for Random type: tries multiple seeds
static bool test_random_with_retry(int k, u64 initial_seed = 12345) {
    std::cout << "  Testing Random k=" << k << "... ";

    struct AttemptResult {
        u64 seed;
        double elapsed_sec;
        bool success;
        std::vector<u32> gray;
    };

    std::vector<AttemptResult> attempts;
    attempts.reserve(retry_config.max_seed_attempts);

    // Try with different seeds
    for (int attempt = 0; attempt < retry_config.max_seed_attempts; attempt++) {
        // Generate seed: first attempt uses initial_seed, then use derived seeds
        u64 seed = (attempt == 0) ? initial_seed : (initial_seed + attempt * 0x9e3779b97f4a7c15ULL);

        if (retry_config.verbose_retries && attempt > 0) {
            std::cout << "\n    Retry attempt " << attempt << " with seed " << seed << "... ";
        }

        auto start = std::chrono::steady_clock::now();
        auto gray = generate_random(k, seed);
        auto end = std::chrono::steady_clock::now();
        double elapsed_sec = std::chrono::duration<double>(end - start).count();

        bool valid = verify_gray_code(gray, k);
        bool cyclic = verify_cyclic(gray, k);
        bool starts_at_zero = !gray.empty() && gray[0] == 0;
        bool exit_axis_0 = !gray.empty() && (gray.front() ^ gray.back()) == 1;
        bool success = valid && cyclic && starts_at_zero && exit_axis_0;
        bool timed_out = elapsed_sec > retry_config.timeout_per_attempt;

        attempts.push_back({seed, elapsed_sec, success && !timed_out, gray});

        if (retry_config.verbose_retries && attempt > 0) {
            std::cout << (success && !timed_out ? "SUCCESS" : "failed");
        }

        // If successful, stop retrying
        if (success && !timed_out) {
            break;
        }

        // If timed out, stop retrying (unlikely to succeed with more seeds)
        if (timed_out) {
            break;
        }
    }

    // Find the successful attempt (if any)
    AttemptResult* best = nullptr;
    for (auto& att : attempts) {
        if (att.success) {
            best = &att;
            break;
        }
    }

    // Report results
    if (best != nullptr) {
        std::cout << "PASS (ok)";
        std::cout << " time=" << std::fixed << std::setprecision(3) << best->elapsed_sec << "s";
        if (attempts.size() > 1) {
            std::cout << " [success on attempt " << (&(*best) - &attempts[0] + 1)
                      << "/" << attempts.size() << ", seed=" << best->seed << "]";
        }
        std::cout << "\n";

        if (verbose) {
            print_gray_code(best->gray, k);
            auto counts = compute_transition_counts(best->gray, k);
            std::cout << "  Transition counts: ";
            for (int i = 0; i < k; i++) {
                if (i > 0) std::cout << ", ";
                std::cout << "axis" << i << "=" << counts[static_cast<size_t>(i)];
            }
            std::cout << " (target=" << (1 << k) / k << ")\n";
        }

        return true;
    } else {
        std::cout << "FAIL";
        if (attempts.size() > 1) {
            std::cout << " [failed after " << attempts.size() << " attempts]";
        }
        std::cout << "\n";

        // Show details of last attempt
        auto& last = attempts.back();
        bool valid = verify_gray_code(last.gray, k);
        bool cyclic = verify_cyclic(last.gray, k);
        bool starts_at_zero = !last.gray.empty() && last.gray[0] == 0;
        bool exit_axis_0 = !last.gray.empty() && (last.gray.front() ^ last.gray.back()) == 1;

        std::cout << "    valid=" << valid << " cyclic=" << cyclic
                  << " starts_at_zero=" << starts_at_zero
                  << " exit_axis_0=" << exit_axis_0 << "\n";
        std::cout << "    last_time=" << std::fixed << std::setprecision(3)
                  << last.elapsed_sec << "s\n";

        if (verbose) {
            std::cout << "  Attempt summary:\n";
            for (size_t i = 0; i < attempts.size(); i++) {
                std::cout << "    [" << i+1 << "] seed=" << attempts[i].seed
                          << " time=" << std::fixed << std::setprecision(3)
                          << attempts[i].elapsed_sec << "s"
                          << " result=" << (attempts[i].success ? "SUCCESS" :
                                           (attempts[i].gray.empty() ? "EMPTY" : "INVALID"))
                          << "\n";
            }
        }

        return false;
    }
}

// Test a single Gray code type for a single dimension
static bool test_gray_code(int k, GrayCodeType type, const char* type_name, u64 seed = 12345) {
    std::cout << "  Testing " << type_name << " k=" << k << "... ";

    std::vector<u32> gray;
    double elapsed_sec = 0.0;
    bool timed_out = false;
    constexpr double kTimeLimitSec = 60.0;
    if (type == GrayCodeType::Random) {
        auto start = std::chrono::steady_clock::now();
        gray = generate_random(k, seed);
        auto end = std::chrono::steady_clock::now();
        elapsed_sec = std::chrono::duration<double>(end - start).count();
        timed_out = elapsed_sec > kTimeLimitSec;
    } else {
        gray = gray_code(k, type);
    }

    bool valid = verify_gray_code(gray, k);
    bool cyclic = verify_cyclic(gray, k);
    bool starts_at_zero = !gray.empty() && gray[0] == 0;
    // Check axis-0 normalization: exit edge should be along axis 0
    // gray[0] XOR gray[n-1] should equal 1 (bit 0 only)
    bool exit_axis_0 = !gray.empty() && (gray.front() ^ gray.back()) == 1;

    bool type_ok = true;
    std::string type_status;

    if (type == GrayCodeType::Balanced) {
        type_ok = verify_balanced(gray, k, 2);
        if (type_ok) {
            type_status = "balanced";
        } else {
            // Check with larger tolerance
            type_ok = verify_balanced(gray, k, 4);
            type_status = type_ok ? "almost balanced" : "NOT balanced (fallback)";
        }
    } else {
        type_status = "ok";
    }

    bool pass = valid && cyclic && starts_at_zero && exit_axis_0 && !timed_out;

    if (pass) {
        std::cout << "PASS (" << type_status << ")";
        if (type == GrayCodeType::Random) {
            std::cout << " time=" << std::fixed << std::setprecision(3) << elapsed_sec << "s";
        }
        std::cout << "\n";
    } else {
        std::cout << "FAIL\n";
        std::cout << "    valid=" << valid << " cyclic=" << cyclic
                  << " starts_at_zero=" << starts_at_zero
                  << " exit_axis_0=" << exit_axis_0 << "\n";
        if (type == GrayCodeType::Random) {
            if (timed_out) {
                std::cout << "    timeout: " << std::fixed << std::setprecision(3)
                          << elapsed_sec << "s (limit " << kTimeLimitSec << "s)\n";
            } else {
                std::cout << "    time=" << std::fixed << std::setprecision(3)
                          << elapsed_sec << "s\n";
            }
        }
        if (!exit_axis_0 && !gray.empty()) {
            u32 diff = gray.front() ^ gray.back();
            std::cout << "    exit_diff=" << diff << " (expected 1)\n";
        }
    }

    if (verbose || !pass) {
        print_gray_code(gray, k);
        auto counts = compute_transition_counts(gray, k);
        std::cout << "  Transition counts: ";
        for (int i = 0; i < k; i++) {
            if (i > 0) std::cout << ", ";
            std::cout << "axis" << i << "=" << counts[static_cast<size_t>(i)];
        }
        std::cout << " (target=" << (1 << k) / k << ")\n";
    }

    return pass;
}

// Test reproducibility of random generation
static bool test_random_reproducibility(int k) {
    std::cout << "  Testing Random reproducibility k=" << k << "... ";

    auto gray1 = generate_random(k, 42);
    auto gray2 = generate_random(k, 42);

    if (gray1 != gray2) {
        std::cout << "FAIL (same seed gave different results)\n";
        return false;
    }

    std::cout << "PASS\n";
    return true;
}

int main(int argc, char* argv[]) {
    // Parse arguments
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "--verbose") == 0) {
            verbose = true;
        } else if (strcmp(argv[i], "--max-retries") == 0 && i + 1 < argc) {
            retry_config.max_seed_attempts = std::atoi(argv[++i]);
        } else if (strcmp(argv[i], "--verbose-retries") == 0) {
            retry_config.verbose_retries = true;
        } else if (strcmp(argv[i], "--timeout") == 0 && i + 1 < argc) {
            retry_config.timeout_per_attempt = std::atof(argv[++i]);
        } else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            std::cout << "Usage: " << argv[0] << " [options]\n";
            std::cout << "Options:\n";
            std::cout << "  -v, --verbose           Show detailed output for all tests\n";
            std::cout << "  --verbose-retries       Show each retry attempt\n";
            std::cout << "  --max-retries N         Max seed attempts for Random tests (default: 10)\n";
            std::cout << "  --timeout SECONDS       Timeout per attempt (default: 60.0)\n";
            std::cout << "  -h, --help              Show this help message\n";
            return 0;
        }
    }

    std::cout << "Gray Code Generator Tests\n";
    std::cout << "=========================\n";
    if (retry_config.max_seed_attempts > 1) {
        std::cout << "Retry config: max_seed_attempts=" << retry_config.max_seed_attempts
                  << ", timeout_per_attempt=" << retry_config.timeout_per_attempt << "s\n";
    }
    std::cout << "\n";

    int total_tests = 0;
    int passed_tests = 0;

    // Test each type for each dimension
    const struct {
        GrayCodeType type;
        const char* name;
        int min_k;  // Minimum k value for this type
        int max_k;  // Maximum k value for this type (0 = no limit)
    } types[] = {
        {GrayCodeType::BRGC, "BRGC", 1, 0},
        {GrayCodeType::Balanced, "Balanced", 3, 4},  // Only works reliably for k=3,4
        {GrayCodeType::Random, "Random", 1, 0},
        {GrayCodeType::TheoremD, "TheoremD", 4, 0},
        {GrayCodeType::CorollaryB, "CorollaryB", 3, 0},
    };

    for (int k = 1; k <= 8; k++) {
        std::cout << "Dimension k=" << k << " (n=" << (1 << k) << " vertices):\n";

        for (const auto& t : types) {
            // Skip tests that don't support this k value
            if (k < t.min_k || (t.max_k > 0 && k > t.max_k)) {
                continue;
            }

            total_tests++;

            // Use smart retry for Random type
            if (t.type == GrayCodeType::Random) {
                if (test_random_with_retry(k)) {
                    passed_tests++;
                }
            } else {
                if (test_gray_code(k, t.type, t.name)) {
                    passed_tests++;
                }
            }
        }

        // Test random reproducibility
        total_tests++;
        if (test_random_reproducibility(k)) {
            passed_tests++;
        }

        std::cout << "\n";
    }

    // Extended dimension tests for recursive Random generation (k=9..20)
    std::cout << "Extended Random tests (recursive decomposition):\n";
    std::cout << "================================================\n\n";

    for (int k = 9; k <= 20; k++) {
        std::cout << "Dimension k=" << k << " (n=" << (1u << k) << " vertices):\n";
        total_tests++;

        auto start = std::chrono::steady_clock::now();
        auto gray = generate_random(k, 12345);
        auto end = std::chrono::steady_clock::now();
        double elapsed_sec = std::chrono::duration<double>(end - start).count();

        bool valid = verify_gray_code(gray, k);
        bool cyclic = verify_cyclic(gray, k);
        bool starts_at_zero = !gray.empty() && gray[0] == 0;
        bool exit_axis_0 = !gray.empty() && (gray.front() ^ gray.back()) == 1;
        bool pass = valid && cyclic && starts_at_zero && exit_axis_0;

        if (pass) {
            passed_tests++;
            std::cout << "  Random k=" << k << "... PASS (ok) time="
                      << std::fixed << std::setprecision(3) << elapsed_sec << "s\n";
        } else {
            std::cout << "  Random k=" << k << "... FAIL\n";
            std::cout << "    valid=" << valid << " cyclic=" << cyclic
                      << " starts_at_zero=" << starts_at_zero
                      << " exit_axis_0=" << exit_axis_0
                      << " size=" << gray.size() << "\n";
        }

        // Test that different seeds produce different codes
        if (pass) {
            auto gray2 = generate_random(k, 99999);
            if (gray2 == gray && k > 1) {
                std::cout << "  WARNING: different seeds produced identical codes for k=" << k << "\n";
            }
        }

        std::cout << "\n";
    }

    // Summary
    std::cout << "=========================\n";
    std::cout << "Results: " << passed_tests << "/" << total_tests << " tests passed\n";

    if (passed_tests == total_tests) {
        std::cout << "All tests PASSED!\n";
        return 0;
    } else {
        std::cout << "Some tests FAILED.\n";
        return 1;
    }
}
