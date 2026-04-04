#include "generate_gray.h"
#include <algorithm>
#include <functional>
#include <cassert>
#include <stack>

namespace graygen {

// Maximum number of backtracks before giving up
static constexpr size_t MAX_BACKTRACKS = 10000000;
static constexpr size_t MAX_BACKTRACKS_MONOTONE = 100000;

// ============================================================================
// Utility functions
// ============================================================================

static int get_transition_axis(u32 a, u32 b);

// Rotate left by r bits within a k-bit word
static inline u32 rotl_bits(u32 x, int r, int k) {
    if (k == 0) return x;
    u32 mask = (1u << k) - 1;
    x &= mask;
    r = r % k;
    if (r == 0) return x;
    return ((x << r) | (x >> (k - r))) & mask;
}

// Build transition sequence (axes) for a Gray code.
static std::vector<int> build_transition_sequence(const std::vector<u32>& gray, int k) {
    std::vector<int> seq;
    if (gray.empty()) return seq;
    size_t n = gray.size();
    seq.reserve(n);
    for (size_t i = 0; i < n; i++) {
        size_t next = (i + 1) % n;
        int axis = get_transition_axis(gray[i], gray[next]);
        if (axis < 0 || axis >= k) return {};
        seq.push_back(axis);
    }
    return seq;
}

// Build a Gray code from a transition sequence (cyclic).
static std::vector<u32> build_gray_from_transition_sequence(const std::vector<int>& seq, int k) {
    std::vector<u32> gray;
    if (seq.empty()) return gray;
    size_t n = seq.size();
    gray.reserve(n);
    u32 v = 0;
    gray.push_back(v);
    for (size_t i = 0; i + 1 < n; i++) {
        int axis = seq[i];
        if (axis < 0 || axis >= k) return {};
        v ^= (1u << axis);
        gray.push_back(v);
    }
    return gray;
}

// Rotate array so it starts at vertex 0 (if present).
static void rotate_to_start_zero(std::vector<u32>& gray) {
    auto it = std::find(gray.begin(), gray.end(), 0u);
    if (it != gray.begin() && it != gray.end()) {
        std::rotate(gray.begin(), it, gray.end());
    }
}

// Swap two axes in all vertices (coordinate permutation).
static void swap_axes(std::vector<u32>& gray, int a, int b, int k) {
    if (a == b || k <= 1) return;
    u32 mask = (1u << k) - 1;
    u32 bit_a = 1u << a;
    u32 bit_b = 1u << b;
    for (u32& v : gray) {
        v &= mask;
        bool has_a = (v & bit_a) != 0;
        bool has_b = (v & bit_b) != 0;
        if (has_a != has_b) {
            v ^= (bit_a | bit_b);
        }
    }
}

// Ensure path starts at 0 and ends at e0 = 1, via rotation + axis swap.
static void normalize_start_end_e0(std::vector<u32>& gray, int k) {
    if (gray.empty()) return;
    rotate_to_start_zero(gray);
    u32 last = gray.back();
    if (last == 1u) return;
    if (last == 0u || (last & (last - 1u)) != 0u) return;
    int exit_axis = __builtin_ctz(last);
    if (exit_axis != 0) {
        swap_axes(gray, 0, exit_axis, k);
    }
}

// Expand subsequence u with (a, b): u, a, reverse(u), b, u.
static std::vector<int> expand_subseq(const std::vector<int>& u, int a, int b) {
    std::vector<int> out;
    out.reserve(u.size() * 3 + 2);
    out.insert(out.end(), u.begin(), u.end());
    out.push_back(a);
    out.insert(out.end(), u.rbegin(), u.rend());
    out.push_back(b);
    out.insert(out.end(), u.begin(), u.end());
    return out;
}

// Balanced construction using an extended Robinson-Cohn method (van Zanten).
static std::vector<int> build_balanced_transition_sequence(int k) {
    if (k <= 2) return build_transition_sequence(generate_brgc(k), k);

    auto base_gray = generate_balanced(k - 2);
    auto base_seq = build_transition_sequence(base_gray, k - 2);
    if (base_seq.empty()) return {};

    size_t base_len = base_seq.size();
    int new_low = k - 2;
    int new_high = k - 1;

    // Compute a_n (even integer with a_n <= 2^k / k < a_n + 2).
    u64 total = 1u << k;
    int m = static_cast<int>(total / static_cast<u64>(k));
    int a_n = (m % 2 == 0) ? m : (m - 1);

    std::vector<int> tc_base(static_cast<size_t>(k - 2), 0);
    for (int axis : base_seq) {
        tc_base[static_cast<size_t>(axis)]++;
    }

    int s1 = base_seq[0];
    int s2 = base_seq[1];

    for (int l_choice = 0; l_choice < 2; l_choice++) {
        int l = (l_choice == 0) ? a_n : (a_n + 2);
        if (l <= 0) continue;

        int remaining_total = static_cast<int>(total) - 2 * l;
        int base_bits = k - 2;
        int delta = remaining_total - base_bits * a_n;
        if (delta < 0 || (delta % 2) != 0) continue;
        int need_dn = delta / 2;
        if (need_dn < 0 || need_dn > base_bits) continue;

        std::vector<int> target_counts(static_cast<size_t>(base_bits), a_n);
        std::vector<int> b_counts(static_cast<size_t>(base_bits), 0);
        std::vector<int> candidate_a2;

        for (int i = 0; i < base_bits; i++) {
            int b_if_a = 2 * tc_base[static_cast<size_t>(i)] - a_n / 2;
            int b_if_a2 = b_if_a - 1;
            bool ok_a = (b_if_a >= 0 && b_if_a <= tc_base[static_cast<size_t>(i)]);
            bool ok_a2 = (b_if_a2 >= 0 && b_if_a2 <= tc_base[static_cast<size_t>(i)]);
            if (ok_a2) {
                candidate_a2.push_back(i);
            }
            b_counts[static_cast<size_t>(i)] = ok_a ? b_if_a : -1;
        }

        if (s1 < base_bits && b_counts[static_cast<size_t>(s1)] < 1) continue;
        if (s2 < base_bits && b_counts[static_cast<size_t>(s2)] < 1) continue;
        if (static_cast<int>(candidate_a2.size()) < need_dn) continue;

        // Choose a_n+2 targets from candidates, preferring larger base counts.
        std::sort(candidate_a2.begin(), candidate_a2.end(), [&](int a, int b) {
            return tc_base[static_cast<size_t>(a)] > tc_base[static_cast<size_t>(b)];
        });
        for (int idx = 0; idx < need_dn; idx++) {
            int bit = candidate_a2[static_cast<size_t>(idx)];
            target_counts[static_cast<size_t>(bit)] = a_n + 2;
        }

        bool ok = true;
        int sum_b = 0;
        for (int i = 0; i < base_bits; i++) {
            int target = target_counts[static_cast<size_t>(i)];
            int b = 2 * tc_base[static_cast<size_t>(i)] - target / 2;
            if (b < 0 || b > tc_base[static_cast<size_t>(i)]) {
                ok = false;
                break;
            }
            b_counts[static_cast<size_t>(i)] = b;
            sum_b += b;
        }
        if (!ok || sum_b != l) continue;
        if (b_counts[static_cast<size_t>(s1)] < 1 || b_counts[static_cast<size_t>(s2)] < 1) continue;

        // Select subsequence T with required counts, starting with s1, s2.
        std::vector<std::vector<size_t>> axis_positions(static_cast<size_t>(base_bits));
        for (size_t p = 0; p < base_len; p++) {
            axis_positions[static_cast<size_t>(base_seq[p])].push_back(p);
        }

        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (static_cast<u64>(k) << 16) ^ static_cast<u64>(l));
        std::vector<size_t> positions;

        for (int attempt = 0; attempt < 200; attempt++) {
            std::vector<int> rem = b_counts;
            positions.clear();
            positions.reserve(static_cast<size_t>(l));
            positions.push_back(0);
            positions.push_back(1);
            rem[static_cast<size_t>(s1)]--;
            rem[static_cast<size_t>(s2)]--;
            if (rem[static_cast<size_t>(s1)] < 0 || rem[static_cast<size_t>(s2)] < 0) {
                continue;
            }

            for (int axis = 0; axis < base_bits; axis++) {
                auto pos = axis_positions[static_cast<size_t>(axis)];
                // Remove fixed positions (0,1) if they belong to this axis.
                pos.erase(std::remove(pos.begin(), pos.end(), 0), pos.end());
                pos.erase(std::remove(pos.begin(), pos.end(), 1), pos.end());
                std::shuffle(pos.begin(), pos.end(), rng);
                int need = rem[static_cast<size_t>(axis)];
                if (need < 0 || static_cast<int>(pos.size()) < need) {
                    positions.clear();
                    break;
                }
                for (int i = 0; i < need; i++) {
                    positions.push_back(pos[static_cast<size_t>(i)]);
                }
            }

            if (positions.empty()) continue;
            std::sort(positions.begin(), positions.end());
            if (positions.size() != static_cast<size_t>(l) || positions[0] != 0 || positions[1] != 1) {
                continue;
            }

            // Build U by replacing u-blocks in Sn-2 (Construction B).
            std::vector<int> U;
            U.reserve(base_len * 3 + 2);
            U.push_back(base_seq[positions[0]]);
            U.push_back(new_low);  // u0 = empty replaced by n-1
            U.push_back(base_seq[positions[1]]);
            for (int j = 1; j <= l - 2; j++) {
                size_t start = positions[static_cast<size_t>(j)] + 1;
                size_t end = positions[static_cast<size_t>(j + 1)];
                std::vector<int> u;
                if (start < end) {
                    u.insert(u.end(), base_seq.begin() + start, base_seq.begin() + end);
                }
                if (j == 1) {
                    auto tmp = expand_subseq(u, new_low, new_high);
                    U.insert(U.end(), tmp.begin(), tmp.end());
                } else {
                    auto tmp = expand_subseq(u, new_high, new_low);
                    U.insert(U.end(), tmp.begin(), tmp.end());
                }
                U.push_back(base_seq[positions[static_cast<size_t>(j + 1)]]);
            }

            std::vector<int> v;
            size_t v_start = positions.back() + 1;
            if (v_start < base_len) {
                v.insert(v.end(), base_seq.begin() + v_start, base_seq.end());
                U.insert(U.end(), v.begin(), v.end());
            }

            std::vector<int> V;
            V.insert(V.end(), v.rbegin(), v.rend());
            V.push_back(new_high);
            V.insert(V.end(), v.begin(), v.end());

            std::vector<int> W;
            W.reserve(base_len + 2);
            W.push_back(new_low);
            W.insert(W.end(), base_seq.begin(), base_seq.end());
            W.push_back(new_high);

            std::vector<int> Wp = W;
            if (Wp.size() >= 2) {
                std::swap(Wp[0], Wp[1]);
            }

            std::vector<int> Sn;
            Sn.reserve(1u << k);
            Sn.insert(Sn.end(), U.rbegin(), U.rend());
            Sn.insert(Sn.end(), V.begin(), V.end());
            Sn.insert(Sn.end(), Wp.begin(), Wp.end());

            auto gray = build_gray_from_transition_sequence(Sn, k);
            if (!gray.empty() && verify_gray_code(gray, k) && verify_cyclic(gray, k) &&
                verify_balanced(gray, k, 2)) {
                return Sn;
            }
        }
    }

    return {};
}

// Normalize a Gray code so the exit edge is along axis 0.
// The exit edge is from gray[n-1] back to gray[0].
// After normalization: gray[0] XOR gray[n-1] == 1 (axis 0 direction).
static void normalize_exit_axis(std::vector<u32>& gray, int k) {
    if (gray.size() < 2 || k < 1) return;

    u32 diff = gray.front() ^ gray.back();
    if (diff == 0) return;  // Not a valid Gray code

    int exit_axis = __builtin_ctz(diff);
    if (exit_axis == 0) return;  // Already normalized

    // Rotate all vertices so exit_axis becomes axis 0
    // rotate left by (k - exit_axis) moves bit at exit_axis to position 0
    int rotation = (k - exit_axis) % k;

    for (u32& v : gray) {
        v = rotl_bits(v, rotation, k);
    }
}

// Warnsdorff degree: count of unvisited neighbors
// NOTE: This function is kept for reference but is no longer used in production code.
// The iterative_hamilton function now uses incremental degree tracking for better performance.
static int warnsdorff_degree(u32 v, const std::vector<bool>& visited, int k) {
    int count = 0;
    for (int i = 0; i < k; i++) {
        u32 neighbor = v ^ (1u << i);
        if (!visited[neighbor]) count++;
    }
    return count;
}

// Get the axis (bit position) that differs between two adjacent vertices
static int get_transition_axis(u32 a, u32 b) {
    u32 diff = a ^ b;
    assert(diff != 0 && (diff & (diff - 1)) == 0);  // exactly one bit set
    return __builtin_ctz(diff);
}

std::vector<u32> compute_inverse(const std::vector<u32>& gray) {
    std::vector<u32> inv(gray.size());
    for (size_t w = 0; w < gray.size(); w++) {
        inv[gray[w]] = static_cast<u32>(w);
    }
    return inv;
}

std::vector<int> compute_transition_counts(const std::vector<u32>& gray, int k) {
    std::vector<int> counts(static_cast<size_t>(k), 0);
    size_t n = gray.size();
    for (size_t i = 0; i < n; i++) {
        size_t next = (i + 1) % n;  // cyclic
        int axis = get_transition_axis(gray[i], gray[next]);
        counts[static_cast<size_t>(axis)]++;
    }
    return counts;
}

// ============================================================================
// Verification functions
// ============================================================================

bool verify_gray_code(const std::vector<u32>& gray, int k) {
    size_t n = 1u << k;
    if (gray.size() != n) return false;

    // Check that all vertices are visited exactly once
    std::vector<bool> seen(n, false);
    for (u32 v : gray) {
        if (v >= n) return false;
        if (seen[v]) return false;
        seen[v] = true;
    }

    // Check adjacency: consecutive elements differ by exactly 1 bit
    for (size_t i = 0; i + 1 < n; i++) {
        if (hamming_dist(gray[i], gray[i + 1]) != 1) return false;
    }

    return true;
}

bool verify_cyclic(const std::vector<u32>& gray, int k) {
    (void)k;  // unused but kept for API consistency
    if (gray.empty()) return false;
    return hamming_dist(gray.front(), gray.back()) == 1;
}

bool verify_monotone(const std::vector<u32>& gray) {
    // Monotone: |v_i| <= |v_{i+2}| for all valid i
    for (size_t i = 0; i + 2 < gray.size(); i++) {
        if (popcount32(gray[i]) > popcount32(gray[i + 2])) {
            return false;
        }
    }
    return true;
}

bool verify_balanced(const std::vector<u32>& gray, int k, int tolerance) {
    auto counts = compute_transition_counts(gray, k);
    size_t n = gray.size();
    int target = static_cast<int>(n) / k;

    for (int c : counts) {
        if (c < target - tolerance || c > target + tolerance) {
            return false;
        }
    }
    return true;
}

// ============================================================================
// BRGC generation
// ============================================================================

std::vector<u32> generate_brgc(int k) {
    size_t n = 1u << k;
    std::vector<u32> gray(n);
    for (size_t w = 0; w < n; w++) {
        gray[w] = static_cast<u32>(w ^ (w >> 1));
    }
    // Normalize so exit is along axis 0
    normalize_exit_axis(gray, k);
    return gray;
}

// ============================================================================
// Iterative backtracking with Warnsdorff heuristic
// ============================================================================

struct SearchState {
    u32 vertex;
    int next_candidate_idx;
};

// Get sorted candidates using Warnsdorff heuristic
static std::vector<u32> get_sorted_candidates(
    u32 current,
    const std::vector<bool>& visited,
    int k,
    const std::vector<int>& degrees,
    std::mt19937_64* rng = nullptr
) {
    std::vector<u32> candidates;
    for (int i = 0; i < k; i++) {
        u32 v = current ^ (1u << i);
        if (!visited[v]) {
            candidates.push_back(v);
        }
    }

    if (candidates.empty()) return candidates;

    // Optional shuffle before sorting (for random variant)
    if (rng) {
        std::shuffle(candidates.begin(), candidates.end(), *rng);
    }

    // Sort by Warnsdorff heuristic (fewest unvisited neighbors first)
    std::stable_sort(candidates.begin(), candidates.end(),
        [&](u32 a, u32 b) {
            return degrees[a] < degrees[b];
        });

    return candidates;
}

// Iterative Hamiltonian path search with Warnsdorff heuristic
static std::vector<u32> iterative_hamilton(int k, std::mt19937_64* rng = nullptr) {
    size_t n = 1u << k;

    std::vector<u32> path;
    path.reserve(n);
    path.push_back(0);

    std::vector<bool> visited(n, false);
    visited[0] = true;

    // Incremental degree tracking: degrees[v] = count of unvisited neighbors of v
    std::vector<int> degrees(n, k);

    // Initialize degrees based on vertex 0 being visited
    for (int axis = 0; axis < k; axis++) {
        u32 neighbor = 0u ^ (1u << axis);
        degrees[neighbor]--;
    }

    // Stack of (candidates, next_idx) for each position
    std::vector<std::pair<std::vector<u32>, size_t>> choice_stack;
    choice_stack.push_back({get_sorted_candidates(0, visited, k, degrees, rng), 0});

    size_t backtrack_count = 0;

    while (path.size() < n && backtrack_count < MAX_BACKTRACKS) {
        auto& [candidates, idx] = choice_stack.back();

        if (idx >= candidates.size()) {
            // No more candidates at this level, backtrack
            backtrack_count++;

            if (path.size() <= 1) {
                // Can't backtrack further
                return {};
            }

            u32 last = path.back();
            visited[last] = false;
            path.pop_back();
            choice_stack.pop_back();

            // Restore degrees: increment neighbors of the vertex we're unvisiting
            for (int axis = 0; axis < k; axis++) {
                u32 neighbor = last ^ (1u << axis);
                degrees[neighbor]++;
            }
            continue;
        }

        u32 next = candidates[idx];
        idx++;  // Move to next candidate for future backtracking

        path.push_back(next);
        visited[next] = true;

        // Update degrees: decrement unvisited neighbors of the newly visited vertex
        for (int axis = 0; axis < k; axis++) {
            u32 neighbor = next ^ (1u << axis);
            if (!visited[neighbor]) {
                degrees[neighbor]--;
            }
        }

        if (path.size() < n) {
            choice_stack.push_back({get_sorted_candidates(next, visited, k, degrees, rng), 0});
        }
    }

    if (path.size() == n) {
        // Check cyclic property
        if (hamming_dist(path.front(), path.back()) == 1) {
            return path;
        }
        // Not cyclic, but this is rare with Warnsdorff - just return it anyway
        // for non-cyclic use cases, or try again
    }

    return {};  // Failed
}

// ============================================================================
// Randomized Hamiltonian search
// ============================================================================

static std::vector<u32> randomized_hamiltonian_search(int k, std::mt19937_64& rng) {
    for (int attempt = 0; attempt < 20; attempt++) {
        auto path = iterative_hamilton(k, &rng);
        if (!path.empty() && hamming_dist(path.front(), path.back()) == 1) {
            normalize_start_end_e0(path, k);
            return path;
        }
    }
    return {};
}

// ============================================================================
// Recursive hypercube decomposition (Knuth Answer 49: "0P, 1P^R")
// ============================================================================

// Build a Hamiltonian cycle in Q_k using recursive decomposition.
// Q_k splits into two copies of Q_{k-1}. Given a Hamiltonian path P in Q_{k-1},
// the cycle in Q_k is: 0|P, 1|P^R (forward path in low half, reversed in high half).
static std::vector<u32> recursive_gray_cycle(int k, std::mt19937_64& rng) {
    if (k > 30) return {};  // u32 overflow protection

    if (k <= 0) return {};
    if (k == 1) return {0, 1};

    // Base case: use existing backtracking for small k
    if (k <= 4) {
        auto path = iterative_hamilton(k, &rng);
        if (!path.empty() && hamming_dist(path.front(), path.back()) == 1) {
            return path;
        }
        // Retry a few times for the base case
        for (int attempt = 0; attempt < 10; attempt++) {
            path = iterative_hamilton(k, &rng);
            if (!path.empty() && hamming_dist(path.front(), path.back()) == 1) {
                return path;
            }
        }
        return {};
    }

    // Recursive case: get a path in Q_{k-1}, then build cycle in Q_k
    // First get a cycle in Q_{k-1}, then break it into a path
    auto sub_cycle = recursive_gray_cycle(k - 1, rng);
    if (sub_cycle.empty()) return {};

    size_t n_sub = sub_cycle.size();  // 2^{k-1}

    // Break the cycle at a random position to get a path
    std::uniform_int_distribution<size_t> dist(0, n_sub - 1);
    size_t break_pos = dist(rng);

    // Build path: sub_cycle[break_pos], sub_cycle[break_pos+1], ..., sub_cycle[break_pos-1]
    std::vector<u32> path(n_sub);
    for (size_t i = 0; i < n_sub; i++) {
        path[i] = sub_cycle[(break_pos + i) % n_sub];
    }

    // Build the cycle in Q_k: forward path in low half, reversed path in high half
    u32 high_bit = 1u << (k - 1);
    size_t n = 2 * n_sub;  // 2^k
    std::vector<u32> cycle;
    cycle.reserve(n);

    // First half: 0|path (forward)
    for (size_t i = 0; i < n_sub; i++) {
        cycle.push_back(path[i]);
    }
    // Second half: 1|path (reversed)
    for (size_t i = n_sub; i > 0; i--) {
        cycle.push_back(path[i - 1] | high_bit);
    }

    return cycle;
}

// Apply random hypercube isometry: coordinate permutation + bit flip mask.
static void apply_random_symmetry(std::vector<u32>& cycle, int k, std::mt19937_64& rng) {
    if (cycle.empty() || k <= 1) return;

    // Random coordinate permutation (shuffle bit positions)
    std::vector<int> perm(k);
    for (int i = 0; i < k; i++) perm[i] = i;
    std::shuffle(perm.begin(), perm.end(), rng);

    // Random bit flip mask
    std::uniform_int_distribution<u32> flip_dist(0, (1u << k) - 1);
    u32 flip_mask = flip_dist(rng);

    // Apply permutation then XOR
    for (u32& v : cycle) {
        u32 permuted = 0;
        for (int i = 0; i < k; i++) {
            if (v & (1u << i)) {
                permuted |= (1u << perm[i]);
            }
        }
        v = permuted ^ flip_mask;
    }
}

// ============================================================================
// Random Gray code generation
// ============================================================================

std::vector<u32> generate_random(int k, u64 seed) {
    std::mt19937_64 rng(seed);

    // For small k, try existing backtracking first (preserves current behavior)
    if (k <= 8) {
        auto path = randomized_hamiltonian_search(k, rng);
        if (!path.empty()) {
            return path;
        }
    }

    // For k > 8, or if backtracking failed: use recursive decomposition
    auto cycle = recursive_gray_cycle(k, rng);
    if (!cycle.empty()) {
        apply_random_symmetry(cycle, k, rng);
        normalize_start_end_e0(cycle, k);
        return cycle;
    }

    return {};
}

// ============================================================================
// Monotone Gray code generation (Savage-Winkler style)
// ============================================================================

// Monotone Gray codes satisfy: popcount(v_i) <= popcount(v_{i+2}) for all i.
// This means they oscillate between adjacent Hamming weight levels without
// going backwards. Finding these via search is difficult; the Savage-Winkler
// construction is more reliable but complex to implement.

// For k=2, BRGC happens to be monotone: 0,1,3,2 has weights 0,1,2,1
// Check: w[0]=0 <= w[2]=2 ✓, and it's cyclic.

// Try to build monotone code using iterative approach with weight constraint
static std::vector<u32> try_monotone_iterative(int k) {
    size_t n = 1u << k;

    std::vector<u32> path;
    path.reserve(n);
    path.push_back(0);

    std::vector<bool> visited(n, false);
    visited[0] = true;

    // Track the minimum weight we need (based on path[i-2])
    auto get_min_weight = [&]() -> u32 {
        if (path.size() < 2) return 0;
        return popcount32(path[path.size() - 2]);
    };

    // Get candidates respecting monotone constraint
    auto get_monotone_candidates = [&](u32 current) -> std::vector<u32> {
        std::vector<u32> candidates;
        u32 min_w = get_min_weight();

        for (int i = 0; i < k; i++) {
            u32 v = current ^ (1u << i);
            if (!visited[v] && popcount32(v) >= min_w) {
                candidates.push_back(v);
            }
        }

        // Sort by (weight, then Warnsdorff)
        std::sort(candidates.begin(), candidates.end(),
            [&](u32 a, u32 b) {
                u32 wa = popcount32(a), wb = popcount32(b);
                if (wa != wb) return wa < wb;
                return warnsdorff_degree(a, visited, k) < warnsdorff_degree(b, visited, k);
            });

        return candidates;
    };

    std::vector<std::pair<std::vector<u32>, size_t>> choice_stack;
    choice_stack.push_back({get_monotone_candidates(0), 0});

    size_t backtrack_count = 0;

    while (path.size() < n && backtrack_count < MAX_BACKTRACKS_MONOTONE) {
        auto& [candidates, idx] = choice_stack.back();

        if (idx >= candidates.size()) {
            backtrack_count++;

            if (path.size() <= 1) {
                return {};
            }

            u32 last = path.back();
            visited[last] = false;
            path.pop_back();
            choice_stack.pop_back();
            continue;
        }

        u32 next = candidates[idx];
        idx++;

        path.push_back(next);
        visited[next] = true;

        if (path.size() < n) {
            choice_stack.push_back({get_monotone_candidates(next), 0});
        }
    }

    if (path.size() == n && hamming_dist(path.front(), path.back()) == 1) {
        return path;
    }

    return {};
}

std::vector<u32> generate_monotone(int k) {
    // Fail for small k instead of using BRGC
    if (k <= 2) return {};

    // Try iterative search with monotone constraint
    auto path = try_monotone_iterative(k);
    if (!path.empty()) {
        normalize_exit_axis(path, k);
        return path;
    }

    // Fail instead of falling back to BRGC
    return {};
}

// ============================================================================
// Balanced Gray code generation
// ============================================================================

// Try to build balanced code using greedy approach with balance heuristic
static std::vector<u32> try_balanced_iterative(int k, int tolerance, std::mt19937_64* rng = nullptr) {
    size_t n = 1u << k;
    int target = static_cast<int>(n) / k;

    std::vector<u32> path;
    path.reserve(n);
    path.push_back(0);

    std::vector<bool> visited(n, false);
    visited[0] = true;

    std::vector<int> axis_counts(static_cast<size_t>(k), 0);

    // Get candidates preferring under-used axes
    auto get_balanced_candidates = [&](u32 current) -> std::vector<u32> {
        std::vector<u32> candidates;

        for (int i = 0; i < k; i++) {
            u32 v = current ^ (1u << i);
            if (!visited[v]) {
                // Don't exceed tolerance
                if (axis_counts[static_cast<size_t>(i)] < target + tolerance) {
                    candidates.push_back(v);
                }
            }
        }

        if (rng) {
            std::shuffle(candidates.begin(), candidates.end(), *rng);
        }

        // Sort by (axis count, then Warnsdorff)
        std::sort(candidates.begin(), candidates.end(),
            [&](u32 a, u32 b) {
                int axis_a = get_transition_axis(current, a);
                int axis_b = get_transition_axis(current, b);
                int count_a = axis_counts[static_cast<size_t>(axis_a)];
                int count_b = axis_counts[static_cast<size_t>(axis_b)];
                if (count_a != count_b) return count_a < count_b;
                return warnsdorff_degree(a, visited, k) < warnsdorff_degree(b, visited, k);
            });

        return candidates;
    };

    std::vector<std::tuple<std::vector<u32>, size_t, int>> choice_stack;
    // (candidates, idx, axis_used_for_this_step)
    choice_stack.push_back({get_balanced_candidates(0), 0, -1});

    size_t backtrack_count = 0;

    while (path.size() < n && backtrack_count < MAX_BACKTRACKS) {
        auto& [candidates, idx, prev_axis] = choice_stack.back();

        if (idx >= candidates.size()) {
            backtrack_count++;

            if (path.size() <= 1) {
                return {};
            }

            // Undo the axis count increment
            if (prev_axis >= 0) {
                axis_counts[static_cast<size_t>(prev_axis)]--;
            }

            u32 last = path.back();
            visited[last] = false;
            path.pop_back();
            choice_stack.pop_back();
            continue;
        }

        u32 current = path.back();
        u32 next = candidates[idx];
        int axis = get_transition_axis(current, next);
        idx++;

        path.push_back(next);
        visited[next] = true;
        axis_counts[static_cast<size_t>(axis)]++;

        if (path.size() < n) {
            choice_stack.push_back({get_balanced_candidates(next), 0, axis});
        }
    }

    if (path.size() == n && hamming_dist(path.front(), path.back()) == 1) {
        // Check final balance (including the closing edge)
        int final_axis = get_transition_axis(path.back(), path.front());
        axis_counts[static_cast<size_t>(final_axis)]++;

        bool balanced = true;
        for (int c : axis_counts) {
            if (c < target - tolerance || c > target + tolerance) {
                balanced = false;
                break;
            }
        }

        if (balanced) {
            return path;
        }
    }

    return {};
}

std::vector<u32> generate_balanced(int k) {
    // BRGC is perfectly balanced for k=1 (counts: 2) and k=2 (counts: 2,2)
    if (k <= 2) return generate_brgc(k);

    // Constructive balanced code (Robinson-Cohn / van Zanten).
    auto seq = build_balanced_transition_sequence(k);
    if (!seq.empty()) {
        auto gray = build_gray_from_transition_sequence(seq, k);
        if (!gray.empty()) {
            normalize_start_end_e0(gray, k);
            return gray;
        }
    }

    // Try with increasing tolerance
    for (int tolerance = 2; tolerance <= 6; tolerance += 2) {
        u64 base_seed = 0x9e3779b97f4a7c15ULL ^ static_cast<u64>(k);
        for (int attempt = 0; attempt < 10; attempt++) {
            u64 seed = base_seed + static_cast<u64>(attempt) + (static_cast<u64>(tolerance) << 32);
            std::mt19937_64 rng(seed);
            auto path = try_balanced_iterative(k, tolerance, &rng);
            if (!path.empty()) {
                normalize_exit_axis(path, k);
                return path;
            }
        }
    }

    // Fail instead of falling back to BRGC
    return {};
}

// ============================================================================
// Theorem D Gray code generation (Knuth)
// ============================================================================

// Apply Theorem D formula to extend an n-bit Gray code to (n+2)-bit.
// Formula: For delta sequence α₁j₁α₂j₂...αₗjₗ (l odd), produce:
//   For odd k:  αₖ (n+1) αₖᴿ n αₖ [jₖ if k<l]
//   For even k: αₖ n αₖᴿ (n+1) αₖ [jₖ if k<l]
//   Finale: (n+1) αₗᴿ jₗ₋₁ αₗ₋₁ᴿ ... j₁ α₁ᴿ n
static std::vector<int> apply_theorem_d(const std::vector<int>& base_seq, int n,
                                         const std::vector<size_t>& j_positions) {
    size_t l = j_positions.size();
    if (l == 0 || l % 2 == 0) return {};  // l must be odd and >= 1

    int new_low = n;      // new coordinate n
    int new_high = n + 1; // new coordinate n+1

    // Parse into alpha segments and j values
    // base_seq = α₁ j₁ α₂ j₂ ... αₗ jₗ
    std::vector<std::vector<int>> alphas(l);
    std::vector<int> js(l);

    size_t prev = 0;
    for (size_t i = 0; i < l; i++) {
        size_t pos = j_positions[i];
        if (pos >= base_seq.size()) return {};
        // αᵢ₊₁ is from prev to pos (exclusive)
        for (size_t p = prev; p < pos; p++) {
            alphas[i].push_back(base_seq[p]);
        }
        js[i] = base_seq[pos];
        prev = pos + 1;
    }

    std::vector<int> result;
    result.reserve(1u << (n + 2));

    // Build main body for k = 1, 2, ..., l
    for (size_t k = 0; k < l; k++) {
        const auto& alpha = alphas[k];
        std::vector<int> alpha_r(alpha.rbegin(), alpha.rend());

        if (k % 2 == 0) {
            // Odd k (1-indexed): α (n+1) αᴿ n α
            result.insert(result.end(), alpha.begin(), alpha.end());
            result.push_back(new_high);
            result.insert(result.end(), alpha_r.begin(), alpha_r.end());
            result.push_back(new_low);
            result.insert(result.end(), alpha.begin(), alpha.end());
        } else {
            // Even k (1-indexed): α n αᴿ (n+1) α
            result.insert(result.end(), alpha.begin(), alpha.end());
            result.push_back(new_low);
            result.insert(result.end(), alpha_r.begin(), alpha_r.end());
            result.push_back(new_high);
            result.insert(result.end(), alpha.begin(), alpha.end());
        }

        // Add jₖ transition (except for k = l)
        if (k < l - 1) {
            result.push_back(js[k]);
        }
    }

    // Finale: (n+1) αₗᴿ jₗ₋₁ αₗ₋₁ᴿ jₗ₋₂ ... j₁ α₁ᴿ n
    result.push_back(new_high);

    // αₗᴿ
    std::vector<int> alpha_l_r(alphas[l - 1].rbegin(), alphas[l - 1].rend());
    result.insert(result.end(), alpha_l_r.begin(), alpha_l_r.end());

    // jₗ₋₁ αₗ₋₁ᴿ jₗ₋₂ αₗ₋₂ᴿ ... j₁ α₁ᴿ
    for (size_t k = l - 1; k > 0; k--) {
        result.push_back(js[k - 1]);
        std::vector<int> alpha_k_r(alphas[k - 1].rbegin(), alphas[k - 1].rend());
        result.insert(result.end(), alpha_k_r.begin(), alpha_k_r.end());
    }

    result.push_back(new_low);

    return result;
}

// Choose j_positions for Theorem D application.
// Strategy: spread l positions across the sequence with last at end.
static std::vector<size_t> choose_j_positions(size_t seq_len, size_t target_l) {
    std::vector<size_t> positions;
    if (seq_len == 0) return positions;

    size_t l = target_l;
    if (l > seq_len) l = seq_len;
    if (l % 2 == 0) l--;  // ensure odd
    if (l == 0) l = 1;

    if (l == 1) {
        positions.push_back(seq_len - 1);
    } else {
        // Spread positions evenly, with last at seq_len - 1
        for (size_t i = 0; i < l - 1; i++) {
            size_t pos = ((i + 1) * seq_len) / l;
            if (pos >= seq_len) pos = seq_len - 1;
            positions.push_back(pos);
        }
        positions.push_back(seq_len - 1);

        // Ensure strictly increasing unique positions
        std::sort(positions.begin(), positions.end());
        positions.erase(std::unique(positions.begin(), positions.end()), positions.end());

        // Ensure odd count
        while (positions.size() > 1 && positions.size() % 2 == 0) {
            positions.erase(positions.begin());
        }
    }

    return positions;
}

std::vector<u32> generate_theoremd(int k) {
    // Base cases: use BRGC for recursion base (k <= 3)
    if (k <= 0) return {};
    if (k <= 3) return generate_brgc(k);

    // Recursively get (k-2)-bit base code
    auto base = generate_theoremd(k - 2);
    auto base_seq = build_transition_sequence(base, k - 2);
    if (base_seq.empty()) return {};

    // Choose j_positions with l = 3 (or 1 for very small sequences)
    size_t target_l = (base_seq.size() >= 3) ? 3 : 1;
    auto j_positions = choose_j_positions(base_seq.size(), target_l);

    if (j_positions.empty() || j_positions.size() % 2 == 0) {
        return {};
    }

    // Apply Theorem D
    auto new_seq = apply_theorem_d(base_seq, k - 2, j_positions);
    if (new_seq.empty()) return {};

    // Build Gray code from transition sequence
    auto gray = build_gray_from_transition_sequence(new_seq, k);

    // Verify and normalize
    if (!gray.empty() && verify_gray_code(gray, k) && verify_cyclic(gray, k)) {
        normalize_start_end_e0(gray, k);
        return gray;
    }

    // Fail instead of falling back to BRGC
    return {};
}

// ============================================================================
// Corollary B Gray code generation (Knuth) - Optimally balanced
// ============================================================================

// Compute the optimally balanced transition counts for a k-bit Gray code.
// Formula: c_j = 2 * floor((2^{k-1} + j) / k) for j = 0..k-1
// This gives |c_i - c_j| <= 2 for all i, j (optimal balance).
static std::vector<int> compute_optimal_balanced_counts(int k) {
    std::vector<int> counts(static_cast<size_t>(k));
    u64 half = 1ULL << (k - 1);  // 2^{k-1}
    for (int j = 0; j < k; j++) {
        counts[static_cast<size_t>(j)] = static_cast<int>(2 * ((half + static_cast<u64>(j)) / static_cast<u64>(k)));
    }
    return counts;
}

// Select j_positions for Corollary B to achieve balanced transition counts.
// Following Answer 51 from Knuth:
// - l = 2 * floor(2^{n+1} / (n+2)) + 1 (odd)
// - b_j = underline weight for coordinate j
// - Put an underlined 0 last (j_l = some occurrence of coordinate 0)
static std::vector<size_t> select_corollaryb_positions(
    const std::vector<int>& base_seq,
    int n,  // base dimension
    int k   // target dimension = n + 2
) {
    std::vector<size_t> positions;
    if (base_seq.empty() || n <= 0 || k != n + 2) return positions;

    // Compute base transition counts
    std::vector<int> base_counts(static_cast<size_t>(n), 0);
    for (int axis : base_seq) {
        if (axis >= 0 && axis < n) {
            base_counts[static_cast<size_t>(axis)]++;
        }
    }

    // Compute target counts for k-bit balanced code
    auto target = compute_optimal_balanced_counts(k);

    // Compute l: the number of underlined positions (must be odd)
    // From Answer 51: l = 2 * floor(2^{n+1} / (n+2)) + 1
    // The new coordinates n and n+1 each get l+1 transitions.
    // We want l+1 close to target[n] and target[n+1].
    u64 power_n1 = 1ULL << (n + 1);  // 2^{n+1}
    int l = static_cast<int>(2 * (power_n1 / static_cast<u64>(k))) + 1;

    // Ensure l is odd and within bounds
    if (l % 2 == 0) l++;
    if (l < 1) l = 1;
    int max_l = static_cast<int>(base_seq.size());
    if (l > max_l) {
        l = max_l;
        if (l % 2 == 0) l--;
    }
    if (l < 1) return positions;

    // Build position lists for each coordinate
    std::vector<std::vector<size_t>> coord_positions(static_cast<size_t>(n));
    for (size_t i = 0; i < base_seq.size(); i++) {
        int axis = base_seq[i];
        if (axis >= 0 && axis < n) {
            coord_positions[static_cast<size_t>(axis)].push_back(i);
        }
    }

    // Compute underline weights u[j] for each old coordinate j.
    // From the proof: new_count[j] = 4 * base_count[j] - (underline contribution)
    // where contribution is 2 for each j_k (k < l) and 4 for j_l.
    // So: u[j] = 4 * base_count[j] - target[j]
    std::vector<int> u(static_cast<size_t>(n));
    for (int j = 0; j < n; j++) {
        u[static_cast<size_t>(j)] = 4 * base_counts[static_cast<size_t>(j)] - target[static_cast<size_t>(j)];
        if (u[static_cast<size_t>(j)] < 0) u[static_cast<size_t>(j)] = 0;
    }

    // j_l must be at the END of the base sequence for Theorem D parsing to work.
    // The j_l position is base_seq.size() - 1, and jl_coord is the axis at that position.
    size_t jl_pos = base_seq.size() - 1;
    int jl_coord = base_seq[jl_pos];
    if (jl_coord < 0 || jl_coord >= n) return positions;

    // Compute how many times each coordinate should appear in j_1..j_{l-1}
    // (not counting j_l which contributes 4 instead of 2)
    std::vector<int> count_not_last(static_cast<size_t>(n));
    for (int j = 0; j < n; j++) {
        if (j == jl_coord) {
            // j_l contributes 4, so remaining contribution is u[j] - 4, at 2 each
            count_not_last[static_cast<size_t>(j)] = (u[static_cast<size_t>(j)] - 4) / 2;
        } else {
            // Each appearance contributes 2
            count_not_last[static_cast<size_t>(j)] = u[static_cast<size_t>(j)] / 2;
        }
        if (count_not_last[static_cast<size_t>(j)] < 0) {
            count_not_last[static_cast<size_t>(j)] = 0;
        }
        // Can't use more positions than available (minus 1 for jl_coord)
        int available = static_cast<int>(coord_positions[static_cast<size_t>(j)].size());
        if (j == jl_coord) available--;  // reserve one for j_l
        if (count_not_last[static_cast<size_t>(j)] > available) {
            count_not_last[static_cast<size_t>(j)] = available;
        }
    }

    // Verify and adjust total to equal l - 1
    int total_not_last = 0;
    for (int j = 0; j < n; j++) {
        total_not_last += count_not_last[static_cast<size_t>(j)];
    }

    // Adjust counts to match l - 1, but respect the target contribution limits
    // We want to adjust axes with the highest u[j] first (they have more budget)
    while (total_not_last < l - 1) {
        bool found = false;
        // Find axis with highest remaining budget that can be incremented
        int best_j = -1;
        int best_budget = -1;
        for (int j = 0; j < n; j++) {
            int available = static_cast<int>(coord_positions[static_cast<size_t>(j)].size());
            if (j == jl_coord) available--;
            if (count_not_last[static_cast<size_t>(j)] < available) {
                // Budget = how much more this axis can absorb
                int current_contribution = count_not_last[static_cast<size_t>(j)] * 2;
                if (j == jl_coord) current_contribution += 4;
                int target_contribution = u[static_cast<size_t>(j)];
                int remaining_budget = target_contribution - current_contribution;
                if (remaining_budget >= 2 && remaining_budget > best_budget) {
                    best_j = j;
                    best_budget = remaining_budget;
                }
            }
        }
        if (best_j >= 0) {
            count_not_last[static_cast<size_t>(best_j)]++;
            total_not_last++;
            found = true;
        }
        if (!found) {
            // No axis has budget, just increment any available axis
            for (int j = 0; j < n; j++) {
                int available = static_cast<int>(coord_positions[static_cast<size_t>(j)].size());
                if (j == jl_coord) available--;
                if (count_not_last[static_cast<size_t>(j)] < available) {
                    count_not_last[static_cast<size_t>(j)]++;
                    total_not_last++;
                    found = true;
                    break;
                }
            }
        }
        if (!found) break;
    }
    while (total_not_last > l - 1) {
        bool found = false;
        for (int j = n - 1; j >= 0; j--) {
            if (count_not_last[static_cast<size_t>(j)] > 0) {
                count_not_last[static_cast<size_t>(j)]--;
                total_not_last--;
                found = true;
                break;
            }
        }
        if (!found) break;
    }

    if (total_not_last != l - 1) {
        return positions;  // couldn't achieve required count
    }

    // Select positions
    std::vector<bool> used(base_seq.size(), false);

    // Reserve position for j_l (must be the last position in the sequence)
    // jl_pos was already set above to base_seq.size() - 1
    used[jl_pos] = true;

    // Select positions for j_1..j_{l-1}
    for (int j = 0; j < n; j++) {
        int need = count_not_last[static_cast<size_t>(j)];
        int have = 0;
        for (size_t pos : coord_positions[static_cast<size_t>(j)]) {
            if (!used[pos] && have < need) {
                positions.push_back(pos);
                used[pos] = true;
                have++;
            }
        }
    }

    // Sort positions and add j_l at the end
    std::sort(positions.begin(), positions.end());
    positions.push_back(jl_pos);

    return positions;
}

std::vector<u32> generate_corollaryb(int k) {
    // Fail for small k instead of using BRGC
    if (k <= 0) return {};
    if (k == 1) return {};
    if (k == 2) return {};

    // For k = 3, use balanced 3-bit code with counts [2,2,4] per Corollary B formula.
    // BRGC has counts [4,2,2] which doesn't match. We need c_j = 2*floor((4+j)/3).
    // IMPORTANT: The closing edge must be on axis 2 (highest count) for Corollary B
    // recursion to work, since j_l must be at the last position with u[jl_coord] >= 4.
    // Delta sequence [0,2,1,2,0,2,1,2] gives counts (2,2,4) with closing edge on axis 2.
    // Path: 0,1,5,7,3,2,6,4 with closing 4->0 on axis 2.
    if (k == 3) {
        std::vector<int> balanced_3bit = {0,2,1,2,0,2,1,2};
        auto gray = build_gray_from_transition_sequence(balanced_3bit, 3);
        if (!gray.empty() && verify_gray_code(gray, 3) && verify_cyclic(gray, 3)) {
            // Normalize: rotate to start at 0, then rotate bits so exit axis is 0
            rotate_to_start_zero(gray);
            normalize_exit_axis(gray, 3);
            return gray;
        }
        return {};
    }

    // For k = 4, use a known balanced 4-bit code (base case for recursion).
    // BRGC for k=4 has counts (8,4,2,2) which is not balanced.
    // We need counts (4,4,4,4). This verified sequence achieves it.
    // Vertices: 0,1,3,2,6,14,10,11,9,13,15,7,5,4,12,8 (Hamiltonian cycle)
    if (k == 4) {
        // Verified balanced 4-bit Gray code delta sequence
        // Counts: 0->4, 1->4, 2->4, 3->4
        std::vector<int> balanced_4bit = {0,1,0,2,3,2,0,1,2,1,3,1,0,3,2,3};
        auto gray = build_gray_from_transition_sequence(balanced_4bit, 4);
        if (!gray.empty() && verify_gray_code(gray, 4) && verify_cyclic(gray, 4)) {
            // Normalize: rotate to start at 0, then rotate bits so exit axis is 0
            rotate_to_start_zero(gray);
            normalize_exit_axis(gray, 4);
            return gray;
        }
        return {};
    }

    // For k >= 5, use recursive construction from Corollary B
    // Get balanced (k-2)-bit base code
    auto base = generate_corollaryb(k - 2);
    auto base_seq = build_transition_sequence(base, k - 2);
    if (base_seq.empty()) return {};

    int n = k - 2;  // base dimension

    // Select positions using Corollary B formula
    auto j_positions = select_corollaryb_positions(base_seq, n, k);

    if (j_positions.empty() || j_positions.size() % 2 == 0) {
        return {};  // fail instead of fallback
    }

    // Apply Theorem D
    auto new_seq = apply_theorem_d(base_seq, n, j_positions);
    if (new_seq.empty()) return {};

    // Build Gray code from transition sequence
    auto gray = build_gray_from_transition_sequence(new_seq, k);

    // Verify and normalize
    if (!gray.empty() && verify_gray_code(gray, k) && verify_cyclic(gray, k)) {
        // Normalize: rotate sequence to start at 0, then rotate bits so exit axis is 0
        rotate_to_start_zero(gray);
        normalize_exit_axis(gray, k);
        return gray;
    }

    // Fail instead of falling back to BRGC
    return {};
}

// ============================================================================
// Convenience wrapper
// ============================================================================

std::vector<u32> gray_code(int k, GrayCodeType type, u64 seed) {
    switch (type) {
        case GrayCodeType::BRGC:
            return generate_brgc(k);
        case GrayCodeType::Monotone:
            return generate_monotone(k);
        case GrayCodeType::Balanced:
            return generate_balanced(k);
        case GrayCodeType::Random:
            return generate_random(k, seed);
        case GrayCodeType::TheoremD:
            return generate_theoremd(k);
        case GrayCodeType::CorollaryB:
            return generate_corollaryb(k);
        default:
            return generate_brgc(k);
    }
}

} // namespace graygen
