/*
 * haverkort_distribution.c
 *
 * Computes the Haverkort WL_inf (Chebyshev/L-infinity) locality metric
 * for ALL Hilbert curves stored in an HDF5 tables file.
 *
 * This program iterates over all curve families, Gray codes, and child paths
 * in the HDF5 file, computing sampled metrics for each configuration on a
 * 256x128x128 (8-bit x 7-bit x 7-bit = 22-bit) 3D domain.
 *
 * Output is CSV format with columns:
 *   gray_name, gray_index, path_index, wl_inf
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include "setup_hilbert.h"
#include "tables_hdf5.h"

/* Forward declaration from hilbert_general.c (linked separately) */
extern void hilbert_affine_decode_64(uint64_t h, const int *m, int n, uint32_t *point);

/* ========================================================================== */
/* Configuration                                                              */
/* ========================================================================== */

#define N_SAMPLES_DEFAULT 100000
#define RANDOM_SEED_DEFAULT 42
#define MAX_DIMS 8

/* Domain: 256x128x128x128 = 8 bits x 7 bits x 7 bits x 7 bits = 29 bits total */
static const int DOMAIN_M[4] = {8, 7, 7, 7};
static const int DOMAIN_N = 4;

/* Family names to iterate over */
static const char* FAMILIES[] = {"brgc", "theoremd", "balanced", "corollaryb", "random"};
#define N_FAMILIES 5

/* ========================================================================== */
/* Decoder Wrapper                                                            */
/* ========================================================================== */

static void lc_chi_decode_wrapper(uint64_t h, const int *m, int n, uint32_t *point)
{
    hilbert_affine_decode_64(h, m, n, point);
}

/* ========================================================================== */
/* Curve Points Storage (adapted from haverkort_metrics.c)                    */
/* ========================================================================== */

typedef void (*decode_fn_t)(uint64_t h, const int *m, int n, uint32_t *point);

typedef struct {
    uint32_t *points;
    uint64_t n_points;
    int n_dims;
    int m[MAX_DIMS];
} curve_points_t;

static int curve_points_alloc(curve_points_t *c, decode_fn_t decode,
                              const int *m, int n)
{
    if (!c || !decode || !m || n <= 0 || n > MAX_DIMS) {
        return -1;
    }

    int total_bits = 0;
    for (int i = 0; i < n; i++) {
        if (m[i] < 0 || m[i] > 32) return -1;
        c->m[i] = m[i];
        total_bits += m[i];
    }
    if (total_bits > 63) {
        return -1;
    }

    c->n_dims = n;
    c->n_points = (uint64_t)1 << total_bits;

    c->points = (uint32_t *)malloc(c->n_points * (uint64_t)n * sizeof(uint32_t));
    if (!c->points) {
        return -1;
    }

    for (uint64_t h = 0; h < c->n_points; h++) {
        decode(h, m, n, c->points + h * (uint64_t)n);
    }

    return 0;
}

static void curve_points_free(curve_points_t *c)
{
    if (c && c->points) {
        free(c->points);
        c->points = NULL;
    }
}

static inline const uint32_t *curve_point_at(const curve_points_t *c, uint64_t h)
{
    return c->points + h * (uint64_t)c->n_dims;
}

/* ========================================================================== */
/* Sampled Metrics Computation (adapted from haverkort_metrics.c)             */
/* ========================================================================== */

/* Simple xorshift64 PRNG for reproducibility */
static uint64_t xorshift64_state;

static void xorshift64_seed(uint64_t seed)
{
    xorshift64_state = seed ? seed : (uint64_t)time(NULL);
    for (int i = 0; i < 10; i++) {
        xorshift64_state ^= xorshift64_state >> 12;
        xorshift64_state ^= xorshift64_state << 25;
        xorshift64_state ^= xorshift64_state >> 27;
    }
}

static uint64_t xorshift64_next(void)
{
    xorshift64_state ^= xorshift64_state >> 12;
    xorshift64_state ^= xorshift64_state << 25;
    xorshift64_state ^= xorshift64_state >> 27;
    return xorshift64_state * 0x2545F4914F6CDD1DULL;
}

static uint64_t rand_uint64(uint64_t max)
{
    if (max == 0) return 0;
    return xorshift64_next() % max;
}

static uint64_t rand_log_uniform(uint64_t min_len, uint64_t max_len)
{
    if (min_len >= max_len) return min_len;
    double log_min = log((double)min_len);
    double log_max = log((double)max_len);
    double log_len = log_min + (log_max - log_min) * ((double)xorshift64_next() / (double)UINT64_MAX);
    uint64_t len = (uint64_t)exp(log_len);
    if (len < min_len) len = min_len;
    if (len > max_len) len = max_len;
    return len;
}

/*
 * Compute WL_inf ratio for a single section [a, b].
 */
static double compute_section_wl_inf(const curve_points_t *c, uint64_t a, uint64_t b)
{
    int n = c->n_dims;
    uint64_t section_size = b - a + 1;

    const uint32_t *pa = curve_point_at(c, a);
    const uint32_t *pb = curve_point_at(c, b);

    /* Compute Chebyshev distance between endpoints */
    int d_inf = 0;
    for (int i = 0; i < n; i++) {
        int diff = (int)pb[i] - (int)pa[i];
        int abs_diff = (diff < 0) ? -diff : diff;
        if (abs_diff > d_inf) d_inf = abs_diff;
    }

    /* WL_inf = d_inf^2 / |S| */
    return (double)(d_inf * d_inf) / (double)section_size;
}

/*
 * Compute WL_inf metric using random sampling.
 */
static double compute_wl_inf_sampled(const curve_points_t *c,
                                     uint64_t n_samples, uint64_t seed)
{
    double max_wl_inf = 0.0;

    uint64_t N = c->n_points;
    if (N < 2) return 0.0;

    xorshift64_seed(seed);

    uint64_t min_len = 2;
    uint64_t max_len = N / 10;
    if (max_len < min_len) max_len = min_len;

    for (uint64_t i = 0; i < n_samples; i++) {
        uint64_t len = rand_log_uniform(min_len, max_len);
        uint64_t a = rand_uint64(N - len + 1);
        uint64_t b = a + len - 1;

        double wl_inf = compute_section_wl_inf(c, a, b);
        if (wl_inf > max_wl_inf) max_wl_inf = wl_inf;
    }

    return max_wl_inf;
}

/* ========================================================================== */
/* Main                                                                       */
/* ========================================================================== */

static void print_usage(const char *prog)
{
    fprintf(stderr, "Usage: %s [OPTIONS]\n", prog);
    fprintf(stderr, "\nCompute WL_inf metric for all Hilbert curves in HDF5 file.\n");
    fprintf(stderr, "\nOptions:\n");
    fprintf(stderr, "  --output FILE    Write CSV to FILE (default: stdout)\n");
    fprintf(stderr, "  --hdf5 FILE      HDF5 tables file (default: hilbert_tables.h5)\n");
    fprintf(stderr, "  --samples N      Number of samples (default: %d)\n", N_SAMPLES_DEFAULT);
    fprintf(stderr, "  --seed N         Random seed (default: %d)\n", RANDOM_SEED_DEFAULT);
    fprintf(stderr, "  --help           Show this help\n");
    fprintf(stderr, "\nOutput columns: gray_name,gray_index,path_index,wl_inf\n");
}

int main(int argc, char **argv)
{
    const char *output_file = NULL;
    const char *hdf5_file = "hilbert_tables.h5";
    uint64_t n_samples = N_SAMPLES_DEFAULT;
    uint64_t random_seed = RANDOM_SEED_DEFAULT;

    /* Parse arguments */
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--output") == 0 && i + 1 < argc) {
            output_file = argv[++i];
        } else if (strcmp(argv[i], "--hdf5") == 0 && i + 1 < argc) {
            hdf5_file = argv[++i];
        } else if (strcmp(argv[i], "--samples") == 0 && i + 1 < argc) {
            n_samples = (uint64_t)atoll(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            random_seed = (uint64_t)atoll(argv[++i]);
        } else if (strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return 0;
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            print_usage(argv[0]);
            return 1;
        }
    }

    /* Open HDF5 file for enumeration */
    hilbert_tables_ctx_t *ctx = hilbert_tables_open(hdf5_file);
    if (!ctx) {
        fprintf(stderr, "ERROR: Cannot open HDF5 file: %s\n", hdf5_file);
        return 1;
    }

    /* Open output file */
    FILE *csv_fp = stdout;
    if (output_file) {
        csv_fp = fopen(output_file, "w");
        if (!csv_fp) {
            fprintf(stderr, "ERROR: Cannot open output file: %s\n", output_file);
            hilbert_tables_close(ctx);
            return 1;
        }
    }

    /* Write CSV header */
    fprintf(csv_fp, "gray_name,gray_index,path_index,wl_inf\n");

    fprintf(stderr, "Domain: %dx%dx%dx%d (%d-bit x %d-bit x %d-bit x %d-bit = %d bits total)\n",
            1 << DOMAIN_M[0], 1 << DOMAIN_M[1], 1 << DOMAIN_M[2], 1 << DOMAIN_M[3],
            DOMAIN_M[0], DOMAIN_M[1], DOMAIN_M[2], DOMAIN_M[3],
            DOMAIN_M[0] + DOMAIN_M[1] + DOMAIN_M[2] + DOMAIN_M[3]);
    fprintf(stderr, "Samples: %llu, Seed: %llu\n",
            (unsigned long long)n_samples, (unsigned long long)random_seed);
    fprintf(stderr, "\n");

    int total_curves = 0;
    int successful_curves = 0;

    /* Iterate over all families */
    for (int fam = 0; fam < N_FAMILIES; fam++) {
        const char *family = FAMILIES[fam];

        /* Get count of Gray codes for this family at k=3 */
        int gray_count = hilbert_tables_gray_count(ctx, family, DOMAIN_N);
        if (gray_count < 0) {
            fprintf(stderr, "Family '%s': not found or error\n", family);
            continue;
        }
        if (gray_count == 0) {
            fprintf(stderr, "Family '%s': no Gray codes for k=%d\n", family, DOMAIN_N);
            continue;
        }

        fprintf(stderr, "Family '%s': %d Gray code(s) for k=%d\n", family, gray_count, DOMAIN_N);

        /* Iterate over Gray codes */
        for (int gray_idx = 0; gray_idx < gray_count; gray_idx++) {
            /* Get count of paths for this Gray code */
            int path_count = hilbert_tables_path_count(ctx, family, DOMAIN_N, gray_idx);
            if (path_count < 0) {
                fprintf(stderr, "  Gray %d: error getting path count\n", gray_idx);
                continue;
            }
            if (path_count == 0) {
                fprintf(stderr, "  Gray %d: no paths\n", gray_idx);
                continue;
            }

            fprintf(stderr, "  Gray %d: %d path(s)\n", gray_idx, path_count);

            /* Iterate over paths */
            for (int path_idx = 0; path_idx < path_count; path_idx++) {
                total_curves++;

                fprintf(stderr, "    Processing %s/%d/%d... ", family, gray_idx, path_idx);
                fflush(stderr);

                /* Initialize global tables for this curve */
                if (hilbert_tables_init(hdf5_file, family, gray_idx, path_idx, 8) != 0) {
                    fprintf(stderr, "FAILED (init)\n");
                    continue;
                }

                /* Allocate and decode curve points */
                curve_points_t curve = {0};
                if (curve_points_alloc(&curve, lc_chi_decode_wrapper, DOMAIN_M, DOMAIN_N) != 0) {
                    fprintf(stderr, "FAILED (alloc)\n");
                    hilbert_tables_cleanup();
                    continue;
                }

                /* Compute WL_inf metric (sampled) */
                double wl_inf = compute_wl_inf_sampled(&curve, n_samples, random_seed);

                /* Write CSV row */
                fprintf(csv_fp, "%s,%d,%d,%.6f\n",
                        family, gray_idx, path_idx, wl_inf);
                fflush(csv_fp);

                fprintf(stderr, "wl_inf=%.4f\n", wl_inf);

                /* Cleanup */
                curve_points_free(&curve);
                hilbert_tables_cleanup();

                successful_curves++;
            }
        }
    }

    fprintf(stderr, "\nProcessed %d/%d curves successfully.\n", successful_curves, total_curves);

    /* Cleanup */
    hilbert_tables_close(ctx);

    if (output_file) {
        fclose(csv_fp);
        fprintf(stderr, "Results written to: %s\n", output_file);
    }

    return 0;
}
