// Closed-form Hilbert curve generation for BRGC and hub state technique.

#include "closed_form_brgc.h"

#include <algorithm>
#include <cassert>
#include <stdexcept>

namespace hilbertgen {

// Helper: count trailing zeros (step direction from Gray code transition)
static inline int ctz(u32 x) {
    assert(x != 0);
    return __builtin_ctz(x);
}

// Helper: count set bits (Hamming weight)
static inline int popcount(u32 x) {
    return __builtin_popcount(x);
}

// Helper: r(t) = (ctz(t) + 1) mod k for even t > 0
// From article.tex line 858
static inline int r_func(int t, int k) {
    assert(t > 0 && (t & 1) == 0);
    return (ctz(static_cast<u32>(t)) + 1) % k;
}

// Rotate bits left by 'shift' positions within k bits
static inline u32 rotate_bits_left(u32 v, int shift, int k) {
    if (k <= 1 || shift == 0) return v;
    shift = shift % k;
    u32 mask = (1u << k) - 1;
    return ((v << shift) | (v >> (k - shift))) & mask;
}

std::vector<u32> brgc_sequence(int k) {
    const u32 N = 1u << k;
    std::vector<u32> gray(N);

    // Standard BRGC: w ^ (w >> 1)
    for (u32 w = 0; w < N; w++) {
        gray[w] = w ^ (w >> 1);
    }

    // Rotate axes so exit is at axis 0 instead of axis k-1
    // This matches the rotation used in generate_gray.cpp and article.tex line 846
    if (k > 1) {
        // The standard BRGC exits at axis k-1 (i.e., gray[N-1] = 2^(k-1))
        // We need to rotate bits so that axis k-1 becomes axis 0
        int exit_axis = k - 1;  // Standard BRGC exit axis
        int shift = k - exit_axis;  // Rotate to move exit_axis to position 0
        for (u32 w = 0; w < N; w++) {
            gray[w] = rotate_bits_left(gray[w], shift, k);
        }
    }

    return gray;
}

bool is_brgc(int k, const std::vector<u32>& gray) {
    if (static_cast<int>(gray.size()) != (1 << k)) {
        return false;
    }
    auto expected = brgc_sequence(k);
    return gray == expected;
}

// Hamilton's choice (article.tex lines 866-872)
// chi[0] = 0
// chi[w] = e_hub (w odd)
// chi[w] = e_hub XOR e_{r(w)} (w even, w > 0)
//
// Note: The article's formulas assume a "rotated base frame" BRGC.
// For standard BRGC with k=1,2, we use directly computed chi values.
std::vector<u32> hamilton_mismatch(int k) {
    const u32 N = 1u << k;
    std::vector<u32> chi(N, 0);

    if (k == 1) {
        // k=1: trivial case, only chi[0]=0, chi[1]=1
        chi[0] = 0;
        chi[1] = 1;
        return chi;
    }

    if (k == 2) {
        // k=2: For rotated BRGC [0,2,3,1] with steps d=[1,0,1]:
        // (brgc_sequence() applies rotation so exit is at axis 0)
        // Valid chi sequence: [0, 2, 3, 2]
        chi[0] = 0;
        chi[1] = 2;
        chi[2] = 3;
        chi[3] = 2;
        return chi;
    }

    const int hub = 1;  // hub bit index (article uses hub=1 for k >= 2)

    chi[0] = 0;
    for (u32 w = 1; w < N; w++) {
        if (w & 1) {
            // odd w: chi[w] = e_hub
            chi[w] = 1u << hub;
        } else {
            // even w > 0: chi[w] = e_hub XOR e_{r(w)}
            int r = r_func(static_cast<int>(w), k);
            chi[w] = (1u << hub) ^ (1u << r);
        }
    }
    return chi;
}

// Alt A "look both ways" (article.tex lines 905-911)
// Same as Hamilton for even w
// Endpoints: chi[1] = chi[N-1] = e_hub
// Interior odd w: chi[w] = e_hub XOR e_{r(w-1)} XOR e_{r(w+1)}
//
// Note: For k=1,2 there's only one valid solution, same as Hamilton.
std::vector<u32> alt_a_mismatch(int k) {
    if (k <= 2) {
        // k=1,2: Only one valid solution exists
        return hamilton_mismatch(k);
    }

    const u32 N = 1u << k;
    std::vector<u32> chi(N, 0);

    const int hub = 1;

    chi[0] = 0;
    for (u32 w = 1; w < N; w++) {
        if (w & 1) {
            // odd w
            if (w == 1 || w == N - 1) {
                // endpoints: chi[w] = e_hub
                chi[w] = 1u << hub;
            } else {
                // interior odd: chi[w] = e_hub XOR e_{r(w-1)} XOR e_{r(w+1)}
                int r_prev = r_func(static_cast<int>(w - 1), k);
                int r_next = r_func(static_cast<int>(w + 1), k);
                chi[w] = (1u << hub) ^ (1u << r_prev) ^ (1u << r_next);
            }
        } else {
            // even w > 0: same as Hamilton
            int r = r_func(static_cast<int>(w), k);
            chi[w] = (1u << hub) ^ (1u << r);
        }
    }
    return chi;
}

// Alt B "alternate free choices" (article.tex lines 914-923)
// Same as Hamilton for even w and for w in {1, N-1}
// For odd w not in {1, N-1}:
//   w = 1 (mod 4): chi[w] = e_hub
//   w = 3 (mod 4): chi[w] = e_hub XOR e_{r(w-1)} XOR e_{r(w+1)}
std::vector<u32> alt_b_mismatch(int k) {
    const u32 N = 1u << k;
    std::vector<u32> chi(N, 0);

    if (k == 1) {
        chi[0] = 0;
        chi[1] = 1;
        return chi;
    }

    if (k == 2) {
        // k=2: same as Hamilton (no interior odd values)
        return hamilton_mismatch(k);
    }

    const int hub = 1;

    chi[0] = 0;
    for (u32 w = 1; w < N; w++) {
        if (w & 1) {
            // odd w
            if (w == 1 || w == N - 1) {
                // endpoints: chi[w] = e_hub (same as Hamilton)
                chi[w] = 1u << hub;
            } else if ((w % 4) == 1) {
                // w = 1 (mod 4): chi[w] = e_hub
                chi[w] = 1u << hub;
            } else {
                // w = 3 (mod 4): chi[w] = e_hub XOR e_{r(w-1)} XOR e_{r(w+1)}
                int r_prev = r_func(static_cast<int>(w - 1), k);
                int r_next = r_func(static_cast<int>(w + 1), k);
                chi[w] = (1u << hub) ^ (1u << r_prev) ^ (1u << r_next);
            }
        } else {
            // even w > 0: same as Hamilton
            int r = r_func(static_cast<int>(w), k);
            chi[w] = (1u << hub) ^ (1u << r);
        }
    }
    return chi;
}

bool validate_mismatch(int k, const std::vector<u32>& gray,
                       const std::vector<u32>& chi,
                       std::string* err_msg) {
    const u32 N = 1u << k;

    if (chi.size() != N) {
        if (err_msg) *err_msg = "Invalid chi size";
        return false;
    }

    if (gray.size() != N) {
        if (err_msg) *err_msg = "Invalid gray size";
        return false;
    }

    // 1. Entry condition: chi[0] must be 0
    if (chi[0] != 0) {
        if (err_msg) *err_msg = "Entry condition failed: chi[0] != 0";
        return false;
    }

    // 2. Exit condition: chi[N-1] must have Hamming weight 1
    u32 final_chi = chi[N - 1];
    if (popcount(final_chi) != 1) {
        if (err_msg) {
            *err_msg = "Exit condition failed: chi[N-1] has weight " +
                       std::to_string(popcount(final_chi)) + ", expected 1";
        }
        return false;
    }

    // 3. Seam constraints: for each w, bit d_w must be 1 in chi[w+1]
    for (u32 w = 0; w < N - 1; w++) {
        u32 diff = gray[w] ^ gray[w + 1];
        if (popcount(diff) != 1) {
            if (err_msg) {
                *err_msg = "Invalid Gray code at w=" + std::to_string(w) +
                           ": consecutive values differ by " +
                           std::to_string(popcount(diff)) + " bits";
            }
            return false;
        }
        int d_w = ctz(diff);

        if (((chi[w + 1] >> d_w) & 1) == 0) {
            if (err_msg) {
                *err_msg = "Seam constraint failed at w=" + std::to_string(w) +
                           ": bit " + std::to_string(d_w) + " not set in chi[" +
                           std::to_string(w + 1) + "]=" + std::to_string(chi[w + 1]);
            }
            return false;
        }
    }

    // 4. Adjacency: chi[w] and chi[w+1] must differ by exactly 1 bit
    for (u32 w = 0; w < N - 1; w++) {
        u32 diff = chi[w] ^ chi[w + 1];
        if (popcount(diff) != 1) {
            if (err_msg) {
                *err_msg = "Adjacency failed at w=" + std::to_string(w) +
                           ": chi[" + std::to_string(w) + "]=" + std::to_string(chi[w]) +
                           " and chi[" + std::to_string(w + 1) + "]=" + std::to_string(chi[w + 1]) +
                           " differ by " + std::to_string(popcount(diff)) + " bits";
            }
            return false;
        }
    }

    return true;
}

Tables mismatch_to_tables(int k, const std::vector<u32>& gray,
                          const std::vector<u32>& chi) {
    // Validate first
    std::string err;
    if (!validate_mismatch(k, gray, chi, &err)) {
        throw std::runtime_error("mismatch_to_tables: validation failed: " + err);
    }

    const u32 N = 1u << k;
    Tables t;
    t.k = k;
    t.gray = gray;

    // Build gray_rank (inverse mapping)
    t.gray_rank.assign(N, 0);
    for (u32 w = 0; w < N; w++) {
        t.gray_rank[gray[w]] = w;
    }

    // Compute child_entry and child_dir from chi
    // child_entry[w] = gray[w] XOR chi[w]
    // child_dir[w] = bit index of (chi[w] XOR chi[w+1])
    t.child_entry.resize(N);
    t.child_dir.resize(N);

    for (u32 w = 0; w < N; w++) {
        t.child_entry[w] = gray[w] ^ chi[w];

        if (w < N - 1) {
            u32 diff = chi[w] ^ chi[w + 1];
            t.child_dir[w] = static_cast<u32>(ctz(diff));
        } else {
            // Last subcube: exit direction is the final chi bit
            t.child_dir[w] = static_cast<u32>(ctz(chi[w]));
        }
    }

    return t;
}

std::vector<std::pair<Tables, std::string>> generate_brgc_closed_forms(int k) {
    auto gray = brgc_sequence(k);
    std::vector<std::pair<Tables, std::string>> result;

    // Generate all three mismatch sequences
    auto chi_hamilton = hamilton_mismatch(k);
    auto chi_alt_a = alt_a_mismatch(k);
    auto chi_alt_b = alt_b_mismatch(k);

    // Convert to tables
    auto t_hamilton = mismatch_to_tables(k, gray, chi_hamilton);
    auto t_alt_a = mismatch_to_tables(k, gray, chi_alt_a);
    auto t_alt_b = mismatch_to_tables(k, gray, chi_alt_b);

    // Add Hamilton (always first)
    result.emplace_back(std::move(t_hamilton), METHOD_HAMILTON);

    // Add Alt A if different from Hamilton
    if (chi_alt_a != chi_hamilton) {
        result.emplace_back(std::move(t_alt_a), METHOD_ALT_A);
    }

    // Add Alt B if different from both Hamilton and Alt A
    if (chi_alt_b != chi_hamilton && chi_alt_b != chi_alt_a) {
        result.emplace_back(std::move(t_alt_b), METHOD_ALT_B);
    }

    return result;
}

Tables build_tables_hub_state(int k, const std::vector<u32>& gray) {
    const u32 N = 1u << k;

    if (gray.size() != N) {
        throw std::runtime_error("build_tables_hub_state: invalid gray size");
    }

    // Compute step directions from Gray code
    std::vector<int> d(N - 1);
    for (u32 w = 0; w < N - 1; w++) {
        u32 diff = gray[w] ^ gray[w + 1];
        if (popcount(diff) != 1) {
            throw std::runtime_error("build_tables_hub_state: invalid Gray code");
        }
        d[w] = ctz(diff);
    }

    // Build mismatch sequence using hub state technique
    // From article.tex lines 554-589, Section "Existence of Paths":
    //
    // Three-phase algorithm:
    // 1. Forward walk (w=0 to k-1): Only turn bits ON to reach hub at chi[k]
    // 2. Bridge (w=k to N-k-1): Maintain hub by toggling a free axis off and back on
    // 3. Reverse walk: Compute BACKWARDS from chi[N-1] to chi[N-k] turning bits OFF
    //
    // Key insight: "Constraints require turning on a particular axis but never require
    // turning it off" (line 571-572). This applies to both directions from their
    // respective starting points.

    std::vector<u32> chi(N, 0);

    // Phase boundaries
    const u32 first_hub_idx = static_cast<u32>(k);        // chi[k] is first hub
    const u32 second_hub_idx = N - static_cast<u32>(k);   // chi[N-k] is second hub

    // ========== PHASE 1: Forward walk (compute chi[0] to chi[k]) ==========
    chi[0] = 0;
    for (u32 w = 0; w < first_hub_idx; w++) {
        int d_w = d[w];
        u32 d_bit = 1u << d_w;
        u32 current = chi[w];

        if ((current & d_bit) == 0) {
            // Required bit not set - turn it ON
            chi[w + 1] = current | d_bit;
        } else {
            // Turn ON any other zero bit to move toward hub
            for (int b = 0; b < k; b++) {
                if (b != d_w && ((current >> b) & 1) == 0) {
                    chi[w + 1] = current | (1u << b);
                    break;
                }
            }
        }
    }
    // chi[k] should now be hub (all ones)

    // ========== PHASE 3: Reverse walk (compute chi[N-1] down to chi[N-k]) ==========
    // Start from chi[N-1] = e_{d[N-2]} (weight 1, with the last required bit set)
    chi[N - 1] = 1u << d[N - 2];

    // Work backwards: for transition w, constraint is bit d[w] set in chi[w+1]
    // We're computing chi[w] from chi[w+1].
    // The constraint for transition w-1 is: bit d[w-1] must be set in chi[w].
    // So we need to ensure chi[w] has bit d[w-1] set.
    for (u32 w = N - 2; w >= second_hub_idx; w--) {
        u32 next = chi[w + 1];

        // Constraint for transition w-1: bit d[w-1] must be set in chi[w]
        // (Exception: when w = second_hub_idx, there's no w-1 constraint in reverse phase)
        int required_bit = (w > second_hub_idx) ? d[w - 1] : -1;

        if (required_bit >= 0 && ((next >> required_bit) & 1) == 0) {
            // Required bit for transition w-1 is not in chi[w+1], so we must add it
            chi[w] = next | (1u << required_bit);
        } else {
            // Required bit is already set (or no requirement), add any other zero bit
            // to increase weight toward hub
            bool found = false;
            for (int b = 0; b < k && !found; b++) {
                if (((next >> b) & 1) == 0) {
                    chi[w] = next | (1u << b);
                    found = true;
                }
            }
            if (!found) {
                // All bits are 1 in chi[w+1] = hub, flip any bit off
                // (but this shouldn't happen since we start from weight 1)
                chi[w] = next ^ 1u;  // flip bit 0
            }
        }

        if (w == 0) break;  // Prevent underflow
    }
    // chi[N-k] should now be hub (all ones)

    // ========== PHASE 2: Bridge (compute chi[k+1] to chi[N-k-1]) ==========
    // Connect forward hub to reverse hub by maintaining hub state
    for (u32 w = first_hub_idx; w < second_hub_idx; w++) {
        int d_w = d[w];
        u32 d_bit = 1u << d_w;
        u32 current = chi[w];

        if ((current & d_bit) == 0) {
            // Required bit not set - turn it ON
            chi[w + 1] = current | d_bit;
        } else {
            // At or near hub - toggle a free bit
            if (popcount(current) == k) {
                // At hub - flip any other bit OFF
                for (int b = 0; b < k; b++) {
                    if (b != d_w) {
                        chi[w + 1] = current ^ (1u << b);
                        break;
                    }
                }
            } else {
                // Not at hub - flip a zero bit ON to return toward hub
                for (int b = 0; b < k; b++) {
                    if (b != d_w && ((current >> b) & 1) == 0) {
                        chi[w + 1] = current | (1u << b);
                        break;
                    }
                }
            }
        }
    }

    // Validate the result
    std::string err;
    if (!validate_mismatch(k, gray, chi, &err)) {
        throw std::runtime_error("build_tables_hub_state: validation failed: " + err);
    }

    return mismatch_to_tables(k, gray, chi);
}

} // namespace hilbertgen
