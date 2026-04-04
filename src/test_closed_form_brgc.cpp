// Test suite for closed-form BRGC mismatch sequences.
//
// Tests:
// 1. hamilton_mismatch, alt_a_mismatch, alt_b_mismatch produce valid chi sequences
// 2. generate_brgc_closed_forms returns expected number of distinct variants
// 3. is_brgc correctly identifies BRGC sequences
// 4. Method ordering is correct: hamilton -> alt-a -> alt-b

#include "closed_form_brgc.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using namespace hilbertgen;

static int g_tests_run = 0;
static int g_tests_passed = 0;
static bool g_verbose = false;

#define TEST(name) do { \
    g_tests_run++; \
    if (g_verbose) std::cout << "  Running: " << name << "... "; \
    bool ok = true;

#define ASSERT(cond, msg) do { \
    if (!(cond)) { \
        if (g_verbose) std::cout << "FAIL\n"; \
        std::cerr << "  FAILED: " << msg << "\n"; \
        ok = false; \
    } \
} while (0)

#define END_TEST() \
    if (ok) { \
        g_tests_passed++; \
        if (g_verbose) std::cout << "OK\n"; \
    } \
} while (0)

// Test that hamilton_mismatch produces valid chi sequences for all k
void test_hamilton_mismatch_valid() {
    for (int k = 1; k <= 8; k++) {
        TEST("hamilton_mismatch(k=" + std::to_string(k) + ") valid")

        auto gray = brgc_sequence(k);
        auto chi = hamilton_mismatch(k);
        std::string err_msg;
        bool valid = validate_mismatch(k, gray, chi, &err_msg);

        ASSERT(valid, "k=" + std::to_string(k) + ": " + err_msg);
        END_TEST();
    }
}

// Test that alt_a_mismatch produces valid chi sequences for all k
void test_alt_a_mismatch_valid() {
    for (int k = 1; k <= 8; k++) {
        TEST("alt_a_mismatch(k=" + std::to_string(k) + ") valid")

        auto gray = brgc_sequence(k);
        auto chi = alt_a_mismatch(k);
        std::string err_msg;
        bool valid = validate_mismatch(k, gray, chi, &err_msg);

        ASSERT(valid, "k=" + std::to_string(k) + ": " + err_msg);
        END_TEST();
    }
}

// Test that alt_b_mismatch produces valid chi sequences for all k
void test_alt_b_mismatch_valid() {
    for (int k = 1; k <= 8; k++) {
        TEST("alt_b_mismatch(k=" + std::to_string(k) + ") valid")

        auto gray = brgc_sequence(k);
        auto chi = alt_b_mismatch(k);
        std::string err_msg;
        bool valid = validate_mismatch(k, gray, chi, &err_msg);

        ASSERT(valid, "k=" + std::to_string(k) + ": " + err_msg);
        END_TEST();
    }
}

// Test that generate_brgc_closed_forms returns expected counts
void test_generate_brgc_closed_forms_count() {
    // k=1,2: Only 1 unique solution (all three are identical)
    for (int k = 1; k <= 2; k++) {
        TEST("generate_brgc_closed_forms(k=" + std::to_string(k) + ") count=1")

        auto forms = generate_brgc_closed_forms(k);
        ASSERT(forms.size() == 1, "Expected 1 form for k=" + std::to_string(k) +
               ", got " + std::to_string(forms.size()));
        END_TEST();
    }

    // k>=3: Up to 3 unique solutions
    for (int k = 3; k <= 8; k++) {
        TEST("generate_brgc_closed_forms(k=" + std::to_string(k) + ") count>=1 and <=3")

        auto forms = generate_brgc_closed_forms(k);
        ASSERT(forms.size() >= 1 && forms.size() <= 3,
               "Expected 1-3 forms for k=" + std::to_string(k) +
               ", got " + std::to_string(forms.size()));
        END_TEST();
    }
}

// Test that generate_brgc_closed_forms returns methods in correct order
void test_generate_brgc_closed_forms_ordering() {
    for (int k = 3; k <= 8; k++) {
        TEST("generate_brgc_closed_forms(k=" + std::to_string(k) + ") ordering")

        auto forms = generate_brgc_closed_forms(k);

        // Expected order: hamilton, alt-a, alt-b (some may be deduplicated)
        std::vector<std::string> expected_order = {METHOD_HAMILTON, METHOD_ALT_A, METHOD_ALT_B};

        // Check that methods appear in expected order
        size_t expected_idx = 0;
        for (const auto& [tables, method] : forms) {
            while (expected_idx < expected_order.size() &&
                   expected_order[expected_idx] != method) {
                expected_idx++;
            }
            ASSERT(expected_idx < expected_order.size(),
                   "Unexpected method '" + method + "' or out of order for k=" +
                   std::to_string(k));
            expected_idx++;
        }

        END_TEST();
    }
}

// Test that all returned forms are unique
void test_generate_brgc_closed_forms_unique() {
    for (int k = 1; k <= 8; k++) {
        TEST("generate_brgc_closed_forms(k=" + std::to_string(k) + ") unique")

        auto forms = generate_brgc_closed_forms(k);

        // Check that all child_entry arrays are distinct
        std::set<std::vector<u32>> seen;
        for (const auto& [tables, method] : forms) {
            bool is_new = seen.insert(tables.child_entry).second;
            ASSERT(is_new, "Duplicate child_entry found for method '" + method +
                   "' at k=" + std::to_string(k));
        }

        END_TEST();
    }
}

// Test is_brgc correctly identifies BRGC sequences
void test_is_brgc() {
    for (int k = 1; k <= 8; k++) {
        TEST("is_brgc(k=" + std::to_string(k) + ")")

        auto brgc = brgc_sequence(k);
        ASSERT(is_brgc(k, brgc), "brgc_sequence should be identified as BRGC");

        // Modify the sequence slightly and check it's not BRGC
        if (brgc.size() > 1) {
            auto modified = brgc;
            std::swap(modified[0], modified[1]);
            ASSERT(!is_brgc(k, modified), "Modified sequence should not be BRGC");
        }

        END_TEST();
    }
}

// Test brgc_sequence produces expected rotation
void test_brgc_sequence_rotation() {
    TEST("brgc_sequence rotation")

    // For k=2, rotated BRGC should be [0, 2, 3, 1] (not standard [0, 1, 3, 2])
    auto gray2 = brgc_sequence(2);
    std::vector<u32> expected2 = {0, 2, 3, 1};
    ASSERT(gray2 == expected2, "k=2 BRGC should be [0, 2, 3, 1]");

    // For k=3, first and last elements should be 0 and 1 (entry and exit corners)
    auto gray3 = brgc_sequence(3);
    ASSERT(gray3[0] == 0, "k=3 BRGC should start at 0");
    ASSERT(gray3[7] == 1, "k=3 BRGC should end at 1 (exit at axis 0)");

    END_TEST();
}

// Test that mismatch_to_tables produces valid tables
void test_mismatch_to_tables() {
    for (int k = 1; k <= 8; k++) {
        TEST("mismatch_to_tables(k=" + std::to_string(k) + ")")

        auto gray = brgc_sequence(k);
        auto chi = hamilton_mismatch(k);
        auto tables = mismatch_to_tables(k, gray, chi);

        u32 N = 1u << k;

        ASSERT(tables.k == k, "tables.k should equal k");
        ASSERT(tables.gray.size() == N, "tables.gray size mismatch");
        ASSERT(tables.gray_rank.size() == N, "tables.gray_rank size mismatch");
        ASSERT(tables.child_entry.size() == N, "tables.child_entry size mismatch");
        ASSERT(tables.child_dir.size() == N, "tables.child_dir size mismatch");

        // Verify gray_rank is inverse of gray
        for (u32 w = 0; w < N; w++) {
            u32 g = tables.gray[w];
            ASSERT(tables.gray_rank[g] == w, "gray_rank not inverse of gray");
        }

        // Verify child_dir values are in range [0, k-1]
        for (u32 w = 0; w < N; w++) {
            ASSERT(tables.child_dir[w] < (u32)k, "child_dir out of range");
        }

        END_TEST();
    }
}

// Test build_tables_hub_state works for BRGC
void test_build_tables_hub_state_brgc() {
    for (int k = 1; k <= 8; k++) {
        TEST("build_tables_hub_state(brgc, k=" + std::to_string(k) + ")")

        auto gray = brgc_sequence(k);

        try {
            auto tables = build_tables_hub_state(k, gray);

            u32 N = 1u << k;
            ASSERT(tables.k == k, "tables.k should equal k");
            ASSERT(tables.gray.size() == N, "tables size mismatch");
        } catch (const std::exception& e) {
            ASSERT(false, std::string("Exception: ") + e.what());
        }

        END_TEST();
    }
}

// Compute the hub-state mismatch sequence for the BRGC directly from
// Proposition prop:brgc-hub-path (Eq. eq:brgc-hub-mismatch):
//
//   pref(r) = ((1 << r) - 1) << 1       (Eq. eq:prefix-mask)
//   c = n mod 2                          (Eq. eq:hub-bridge-axis)
//   delta_w = (w - n) mod 2              (Eq. eq:hub-bridge-parity)
//
//   chi_w = pref(w),                     0 <= w <= n-1
//   chi_w = ones XOR delta_w * e_c,      n <= w <= N-n
//   chi_w = pref(N - w),                 N-n+1 <= w <= N-1
//
static std::vector<u32> proposition_hub_state_mismatch(int n) {
    u32 N = 1u << n;
    u32 ones = N - 1;  // all n bits set
    int c = n % 2;     // bridge axis
    std::vector<u32> chi(N, 0);

    for (u32 w = 0; w < N; w++) {
        if ((int)w <= n - 1) {
            // Forward walk: pref(w) = ((1 << w) - 1) << 1
            chi[w] = (w == 0) ? 0 : (((1u << w) - 1u) << 1);
        } else if ((int)w >= (int)(N - (u32)n + 1u)) {
            // Reverse walk: pref(N - w)
            u32 r = N - w;
            chi[w] = (r == 0) ? 0 : (((1u << r) - 1u) << 1);
        } else {
            // Bridge: ones XOR delta_w * e_c
            u32 delta_w = (w - (u32)n) % 2;
            chi[w] = ones ^ (delta_w << c);
        }
    }

    return chi;
}

// Popcount helper for u32.
static int popcount_u32(u32 x) { return __builtin_popcount(x); }

// Test that the hub-state path for the BRGC from Proposition prop:brgc-hub-path
// produces a valid mismatch sequence and satisfies the structural properties
// claimed in the proof: hubs at w=n and w=N-n, correct bridge alternation,
// and the forward/reverse walks are monotone in Hamming weight.
void test_hub_state_matches_proposition() {
    for (int k = 3; k <= 10; k++) {
        TEST("Prop. hub-state BRGC valid (k=" + std::to_string(k) + ")")

        u32 N = 1u << k;
        auto gray = brgc_sequence(k);
        auto chi = proposition_hub_state_mismatch(k);

        // 1. The sequence satisfies all mismatch constraints (Theorem 1).
        std::string err_msg;
        bool valid = validate_mismatch(k, gray, chi, &err_msg);
        ASSERT(valid, "Proposition mismatch invalid: " + err_msg);

        // 2. Boundary: chi[0] = 0, chi[N-1] has Hamming weight 1.
        ASSERT(chi[0] == 0, "chi[0] should be 0");
        ASSERT(popcount_u32(chi[N - 1]) == 1, "chi[N-1] should have weight 1");

        // 3. Forward walk reaches hub: chi[k] = all ones.
        u32 ones = N - 1;
        ASSERT(chi[(u32)k] == ones,
               "chi[n] should be hub (all ones), got 0x" +
               std::to_string(chi[(u32)k]));

        // 4. Reverse walk starts from hub: chi[N-k] = all ones.
        ASSERT(chi[N - (u32)k] == ones,
               "chi[N-n] should be hub (all ones), got 0x" +
               std::to_string(chi[N - (u32)k]));

        // 5. Forward walk is monotone increasing in weight.
        for (u32 w = 0; w < (u32)k; w++) {
            ASSERT(popcount_u32(chi[w + 1]) == popcount_u32(chi[w]) + 1,
                   "Forward walk not monotone at w=" + std::to_string(w));
        }

        // 6. Reverse walk is monotone increasing in weight (backward).
        for (u32 w = N - 1; w > N - (u32)k; w--) {
            ASSERT(popcount_u32(chi[w - 1]) == popcount_u32(chi[w]) + 1,
                   "Reverse walk not monotone at w=" + std::to_string(w));
        }

        // 7. Bridge alternates between hub and one-bit-off-hub.
        int c = k % 2;
        for (u32 w = (u32)k; w <= N - (u32)k; w++) {
            u32 delta_w = (w - (u32)k) % 2;
            u32 expected = ones ^ (delta_w << c);
            ASSERT(chi[w] == expected,
                   "Bridge mismatch at w=" + std::to_string(w) +
                   " expected=0x" + std::to_string(expected) +
                   " got=0x" + std::to_string(chi[w]));
        }

        END_TEST();
    }
}

// --------------------------------------------------------------------------
// Single-Index BRGC Hub-State Lookup (Alg. alg:brgc-hub-state)
//
// Implements the two algorithms from the paper directly:
//
//   Mismatch(w, n):  Alg. alg:mismatch_variable
//     pref(r) = ((1 << r) - 1) << 1    (Eq. eq:prefix-mask)
//     c = n mod 2                       (Eq. eq:hub-bridge-axis)
//     if w <= n-1:       return pref(w)
//     elif w <= N-n:     return ones XOR ((w-n) mod 2) * e_c
//     else:              return pref(N-w)
//
//   SingleIndexLookup(w, n):  Alg. alg:brgc-hub-state
//     chi_w = Mismatch(w, n)
//     u_w = (w XOR (w >> 1)) XOR chi_w
//     if w < N-1:  a_w = ctz(chi_w XOR Mismatch(w+1, n))
//     else:        a_w = 1
//     return (u_w, a_w)
// --------------------------------------------------------------------------

// Mismatch Variable (Alg. alg:mismatch_variable), verbatim from paper.
static u32 paper_mismatch(u32 w, int n) {
    u32 N = 1u << n;
    int c = n % 2;
    u32 ones = N - 1;

    if ((int)w <= n - 1) {
        // pref(w) = ((1 << w) - 1) << 1
        return (w == 0) ? 0 : (((1u << w) - 1u) << 1);
    } else if (w <= N - (u32)n) {
        // ones XOR ((w - n) mod 2) * e_c
        u32 delta_w = (w - (u32)n) % 2;
        return ones ^ (delta_w << c);
    } else {
        // pref(N - w)
        u32 r = N - w;
        return (r == 0) ? 0 : (((1u << r) - 1u) << 1);
    }
}

// Rotated BRGC: G_n(w) = rotl(w ^ (w >> 1), 1, n)   (Eq. near line 551)
static u32 rotated_brgc(u32 w, int n) {
    u32 g = w ^ (w >> 1);  // standard BRGC
    // rotate left by 1 in n bits
    u32 mask = (1u << n) - 1;
    return ((g << 1) | (g >> (n - 1))) & mask;
}

// Single-Index BRGC Hub-State Lookup (Alg. alg:brgc-hub-state).
//
// u_w = G_n(w) XOR chi_w, where G_n is the rotated BRGC.
// a_w = ctz(chi_w XOR chi_{w+1}), or 1 for the last index.
//
// Note: line 1590 of the paper writes (w XOR (w >> 1)) but this should be
// the rotated BRGC G_n(w) = rho^1(w XOR (w >> 1)), consistent with
// Eq. eq:brgc-hub-recovery and the rotated BRGC convention used throughout.
static void paper_single_index_lookup(u32 w, int n, u32 *u_w, u32 *a_w) {
    u32 N = 1u << n;
    u32 chi_w = paper_mismatch(w, n);
    *u_w = rotated_brgc(w, n) ^ chi_w;
    if (w < N - 1) {
        *a_w = (u32)__builtin_ctz(chi_w ^ paper_mismatch(w + 1, n));
    } else {
        *a_w = 1;
    }
}

// Test the Single-Index BRGC Hub-State Lookup algorithm from the paper.
// Builds full tables using the paper's O(1)-per-index algorithm, then verifies:
//   1. chi_w recovered from the tables matches paper_mismatch directly
//   2. The mismatch sequence passes validate_mismatch against the rotated BRGC
//   3. child_dir values are in range and consistent with mismatch adjacency
//   4. child_entry[0] = 0 (curve starts at origin)
void test_single_index_lookup() {
    for (int k = 3; k <= 10; k++) {
        TEST("Single-Index Lookup (k=" + std::to_string(k) + ")")

        u32 N = 1u << k;
        auto gray = brgc_sequence(k);  // rotated BRGC

        // Build tables from the paper's single-index algorithm.
        std::vector<u32> child_entry(N);
        std::vector<u32> child_dir(N);
        for (u32 w = 0; w < N; w++) {
            paper_single_index_lookup(w, k, &child_entry[w], &child_dir[w]);
        }

        // Recover chi_w = G_n(w) XOR u_w, using the rotated BRGC.
        std::vector<u32> chi(N);
        for (u32 w = 0; w < N; w++) {
            chi[w] = gray[w] ^ child_entry[w];
        }

        // 1. Verify recovered chi matches paper_mismatch directly.
        bool chi_match = true;
        for (u32 w = 0; w < N; w++) {
            u32 expected = paper_mismatch(w, k);
            if (chi[w] != expected) {
                if (g_verbose) {
                    std::cerr << "    chi mismatch w=" << w
                              << " recovered=0x" << std::hex << chi[w]
                              << " direct=0x" << expected << std::dec << "\n";
                }
                chi_match = false;
            }
        }
        ASSERT(chi_match, "Recovered chi doesn't match paper_mismatch");

        // 2. Validate the mismatch sequence (Theorem 1 constraints).
        std::string err_msg;
        bool valid = validate_mismatch(k, gray, chi, &err_msg);
        ASSERT(valid, "Mismatch invalid: " + err_msg);

        // 3. child_dir in range and consistent with adjacency.
        bool dir_ok = true;
        for (u32 w = 0; w < N; w++) {
            if (child_dir[w] >= (u32)k) {
                dir_ok = false;
                if (g_verbose) {
                    std::cerr << "    child_dir[" << w << "]=" << child_dir[w]
                              << " out of range\n";
                }
            }
        }
        ASSERT(dir_ok, "child_dir values out of range");

        // Verify a_w = ctz(chi[w] ^ chi[w+1]) for w < N-1.
        bool axis_ok = true;
        for (u32 w = 0; w + 1 < N; w++) {
            u32 diff = chi[w] ^ chi[w + 1];
            if (popcount_u32(diff) != 1) {
                axis_ok = false;
                if (g_verbose) {
                    std::cerr << "    adjacency fail w=" << w << "\n";
                }
            } else {
                u32 expected_a = (u32)__builtin_ctz(diff);
                if (child_dir[w] != expected_a) {
                    axis_ok = false;
                    if (g_verbose) {
                        std::cerr << "    axis mismatch w=" << w
                                  << " child_dir=" << child_dir[w]
                                  << " expected=" << expected_a << "\n";
                    }
                }
            }
        }
        ASSERT(axis_ok, "child_dir inconsistent with mismatch adjacency");

        // 4. Curve starts at origin.
        ASSERT(child_entry[0] == 0,
               "child_entry[0] should be 0, got " + std::to_string(child_entry[0]));

        END_TEST();
    }
}

int main(int argc, char* argv[]) {
    for (int i = 1; i < argc; i++) {
        if (std::string(argv[i]) == "-v" || std::string(argv[i]) == "--verbose") {
            g_verbose = true;
        }
    }

    std::cout << "Running closed-form BRGC tests...\n\n";

    std::cout << "=== Mismatch Validation Tests ===\n";
    test_hamilton_mismatch_valid();
    test_alt_a_mismatch_valid();
    test_alt_b_mismatch_valid();

    std::cout << "\n=== generate_brgc_closed_forms Tests ===\n";
    test_generate_brgc_closed_forms_count();
    test_generate_brgc_closed_forms_ordering();
    test_generate_brgc_closed_forms_unique();

    std::cout << "\n=== BRGC Sequence Tests ===\n";
    test_is_brgc();
    test_brgc_sequence_rotation();

    std::cout << "\n=== Table Generation Tests ===\n";
    test_mismatch_to_tables();
    test_build_tables_hub_state_brgc();

    std::cout << "\n=== Hub-State Proposition Tests ===\n";
    test_hub_state_matches_proposition();

    std::cout << "\n=== Single-Index Lookup Tests ===\n";
    test_single_index_lookup();

    std::cout << "\n=== Summary ===\n";
    std::cout << "Tests: " << g_tests_passed << "/" << g_tests_run << " passed\n";

    if (g_tests_passed == g_tests_run) {
        std::cout << "All tests passed!\n";
        return 0;
    } else {
        std::cout << "SOME TESTS FAILED\n";
        return 1;
    }
}
