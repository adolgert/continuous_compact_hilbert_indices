// Closed-form Hilbert curve generation for BRGC and hub state technique.
// Provides deterministic table generation without graph search.

#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace hilbertgen {

using u32 = std::uint32_t;

// Method identifiers for HDF5 attributes
inline const char* METHOD_HAMILTON = "hamilton";
inline const char* METHOD_ALT_A = "alt-a";
inline const char* METHOD_ALT_B = "alt-b";
inline const char* METHOD_ALL_ONES = "all-ones";
inline const char* METHOD_RANDOM = "random";

// Tables structure (same as in generate_fast_tables.cpp)
struct Tables {
    int k = 0;
    std::vector<u32> gray;        // w -> vertex label (bitmask)
    std::vector<u32> gray_rank;   // vertex label -> w
    std::vector<u32> child_entry; // w -> entry corner bitmask (local)
    std::vector<u32> child_dir;   // w -> exit direction index (0..k-1)
};

// Compute mismatch chi_w sequences for the three BRGC closed-forms.
// These implement the formulas from article.tex lines 866-923.
std::vector<u32> hamilton_mismatch(int k);
std::vector<u32> alt_a_mismatch(int k);
std::vector<u32> alt_b_mismatch(int k);

// Convert mismatch sequence to child_entry and child_dir tables.
// gray must be the BRGC sequence for dimension k.
// chi must be a valid mismatch sequence (validated before conversion).
Tables mismatch_to_tables(int k, const std::vector<u32>& gray,
                          const std::vector<u32>& chi);

// Generate all unique closed-form tables for BRGC.
// Returns vector of (Tables, method_name) pairs, deduplicated.
// For k=1,2 returns only one table (all three are identical).
// For k>=3 returns up to three distinct tables.
std::vector<std::pair<Tables, std::string>> generate_brgc_closed_forms(int k);

// Generate tables using all-ones hub state technique.
// Works for any Gray code (not just BRGC).
// From article.tex lines 554-589.
Tables build_tables_hub_state(int k, const std::vector<u32>& gray);

// Validate that a mismatch sequence satisfies Hilbert boundary conditions.
// Checks:
//   1. Entry condition: chi[0] = 0
//   2. Exit condition: chi[N-1] has Hamming weight 1
//   3. Seam constraints: bit d_w is set in chi[w+1] for all w
//   4. Adjacency: chi[w] and chi[w+1] differ by exactly 1 bit
// Returns true if valid, false otherwise.
// If err_msg is provided and validation fails, stores error description.
bool validate_mismatch(int k, const std::vector<u32>& gray,
                       const std::vector<u32>& chi,
                       std::string* err_msg = nullptr);

// Generate the standard BRGC sequence for dimension k.
// Returns vector of length 2^k with gray[w] = w XOR (w >> 1).
std::vector<u32> brgc_sequence(int k);

// Check if a gray code sequence is the standard BRGC.
bool is_brgc(int k, const std::vector<u32>& gray);

} // namespace hilbertgen
