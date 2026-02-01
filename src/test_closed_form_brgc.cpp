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
