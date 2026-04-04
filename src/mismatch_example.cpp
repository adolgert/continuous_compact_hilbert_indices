/*
 * mismatch_example.cpp
 *
 * Generates a mismatch walk table for a 3D two-level Hilbert curve
 * using a non-BRGC Gray code (balanced or theoremd).
 * Outputs LaTeX tabular format for inclusion in article.tex.
 */

#include <cstdio>
#include <cstdint>
#include <cstring>
#include "setup_hilbert.h"

// Format a k-bit value as binary string
static void format_binary(uint16_t val, int k, char* buf) {
    for (int i = k - 1; i >= 0; i--) {
        buf[k - 1 - i] = ((val >> i) & 1) ? '1' : '0';
    }
    buf[k] = '\0';
}

// Find which axis changed between two k-bit values (returns -1 if none or multiple)
static int find_changed_axis(uint16_t chi_w, uint16_t chi_next, int k) {
    uint16_t diff = chi_w ^ chi_next;
    if (diff == 0) return -1;

    // Check if exactly one bit changed
    if ((diff & (diff - 1)) != 0) return -1; // More than one bit

    // Find which bit position
    for (int i = 0; i < k; i++) {
        if ((diff >> i) & 1) return i;
    }
    return -1;
}

int main(int argc, char** argv) {
    const char* hdf5_file = "hilbert_tables.h5";
    const char* gray_type = "balanced";  // Use balanced Gray code (not BRGC)
    int gray_index = 0;
    int path_index = 0;  // First curve (Hub state)
    int k = 3;  // 3 dimensions
    int num_children = 1 << k;  // 2^3 = 8

    // Initialize Hilbert tables (only need dimension 3)
    if (hilbert_tables_init(hdf5_file, gray_type, gray_index, path_index, 3) < 0) {
        fprintf(stderr, "Failed to initialize Hilbert tables from %s\n", hdf5_file);
        fprintf(stderr, "Run 'make hilbert_tables.h5' first.\n");
        return 1;
    }

    // Note: fallback to BRGC is used automatically for dimensions without the requested table

    // Arrays to store values for all positions
    uint16_t h[8], d[8], u[8], chi[8];
    int a[8];

    // Compute values for each child position
    for (int w = 0; w < num_children; w++) {
        h[w] = hilbert_gray(k, w);
        d[w] = hilbert_child_dir(k, w);
        u[w] = hilbert_child_entry(k, w);
        chi[w] = h[w] ^ u[w];  // Mismatch state
    }

    // Compute axis changes after all chi values are computed
    for (int w = 0; w < num_children; w++) {
        if (w < num_children - 1) {
            a[w] = find_changed_axis(chi[w], chi[w + 1], k);
        } else {
            a[w] = -1;  // No next position
        }
    }

    // Output LaTeX tabular
    printf("\\begin{tabular}{llllll} \\hline\n");
    printf("$w$ & $h_w$ & $d_w$ & $\\chi_w$ & $u_w$ & $a_w$ \\\\ \\hline\n");

    char buf_h[4], buf_u[4], buf_chi[4];
    for (int w = 0; w < num_children; w++) {
        format_binary(h[w], k, buf_h);
        format_binary(u[w], k, buf_u);
        format_binary(chi[w], k, buf_chi);

        printf("%d & %s & %d & %s & %s & ",
               w, buf_h, d[w], buf_chi, buf_u);

        if (a[w] >= 0) {
            printf("%d", a[w]);
        } else {
            printf("--");
        }
        printf(" \\\\\n");
    }

    printf("\\hline\n");
    printf("\\end{tabular}\n");

    hilbert_tables_cleanup();
    return 0;
}
