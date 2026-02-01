/*
 * range_query_clustering.c
 *
 * Computes range-query clustering statistics for space-filling curves.
 * Measures how many disjoint index intervals a query window produces.
 *
 * Reference: Moon, Jagadish, Faloutsos, Saltz, "Analysis of the Clustering
 * Properties of the Hilbert Space-Filling Curve"
 *
 * ==========================================================================
 * METRIC DEFINITIONS
 * ==========================================================================
 *
 * For a rectangular query window Q placed on a grid mapped by curve C:
 *
 * CLUSTER: A maximal set of grid points inside Q whose curve indices
 *          form a contiguous interval [i, i+1, i+2, ..., j].
 *
 * NUMBER OF CLUSTERS: Count of disjoint index intervals covering all
 *                     points in Q. Equivalently: (number of gaps) + 1,
 *                     where a gap occurs when consecutive sorted indices
 *                     differ by more than 1.
 *
 * INTERPRETATION:
 *   - Each cluster = one contiguous disk read (no seek needed within)
 *   - Fewer clusters = better locality = faster range queries
 *   - Ideal: 1 cluster (all points contiguous along curve)
 *
 * ASYMPTOTIC FORMULA (Theorem 1 from Moon et al.):
 *   For d-dimensional query with total surface area S_q:
 *     E[clusters] = S_q / (2d)
 *
 *   For 2D rectangle with sides a × b:
 *     E[clusters] ≈ (2a + 2b) / 4 = (a + b) / 2
 *
 * BASELINE (from paper):
 *   - 2×2 query: Hilbert = 2.0, Z-curve = 2.625, Gray-coded = 2.5
 *   - Hilbert achieves ~25% fewer clusters than Z-curve
 *
 * ==========================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <assert.h>

/* Hamilton implementation header */
#include "hamilton.h"

/* LC-CHI implementation (table-based) */
#include "setup_hilbert.h"

/* Forward declarations from hilbert_general.c (linked separately) */
extern uint64_t hilbert_affine_encode_64(const uint32_t *point, const int *m, int n);

/* ========================================================================== */
/* Constants and Configuration                                                */
/* ========================================================================== */

#define CLUSTER_MAX_DIMS 8
#define CLUSTER_MAX_QUERY_AREA (256 * 256 * 64)  /* Max supported query window volume */

/* ========================================================================== */
/* Index Buffer (for sorting indices within a query window)                   */
/* ========================================================================== */

typedef struct {
    uint64_t *indices;     /* curve indices of points in window */
    int capacity;          /* max query area */
    int count;             /* current count */
} index_buffer_t;

static int index_buffer_alloc(index_buffer_t *buf, int max_area)
{
    if (!buf || max_area <= 0) return -1;
    buf->indices = (uint64_t *)malloc(max_area * sizeof(uint64_t));
    if (!buf->indices) return -1;
    buf->capacity = max_area;
    buf->count = 0;
    return 0;
}

static void index_buffer_free(index_buffer_t *buf)
{
    if (buf && buf->indices) {
        free(buf->indices);
        buf->indices = NULL;
    }
}

/* Comparison function for qsort on uint64_t */
static int compare_uint64(const void *a, const void *b)
{
    uint64_t ua = *(const uint64_t *)a;
    uint64_t ub = *(const uint64_t *)b;
    if (ua < ub) return -1;
    if (ua > ub) return 1;
    return 0;
}

/* ========================================================================== */
/* Index Grid (precomputed curve indices for all grid points)                 */
/* ========================================================================== */

typedef struct {
    uint64_t *indices;           /* Flattened array of curve indices */
    int dims[CLUSTER_MAX_DIMS];  /* Size in each dimension */
    int n;                       /* Number of dimensions */
    uint64_t total_points;       /* Product of all dims */
} index_grid_t;

/*
 * Linearize n-dimensional coordinates to a flat index.
 * Uses row-major order: last dimension varies fastest.
 */
static inline uint64_t linearize_coords(const int *coords, const int *dims, int n)
{
    uint64_t idx = 0;
    for (int i = 0; i < n; i++) {
        idx = idx * (uint64_t)dims[i] + (uint64_t)coords[i];
    }
    return idx;
}

/*
 * Callback type for encoding a point to a Hilbert index.
 */
typedef uint64_t (*encode_fn_t)(const uint32_t *point, const int *m, int n);

/* Encoder wrappers */
static uint64_t hamilton_encode_wrapper(const uint32_t *point, const int *m, int n)
{
    hamilton_coord_t ham_point[HAMILTON_MAX_DIMS];
    for (int i = 0; i < n; i++) {
        ham_point[i] = point[i];
    }
    return hamilton_encode_64(ham_point, m, n);
}

static uint64_t lc_chi_encode_wrapper(const uint32_t *point, const int *m, int n)
{
    return hilbert_affine_encode_64(point, m, n);
}

/*
 * Build index grid for an n-dimensional domain.
 * Returns 0 on success, -1 on error.
 */
static int index_grid_alloc(index_grid_t *grid, encode_fn_t encode,
                            const int *m, int n)
{
    if (!grid || !encode || !m || n <= 0 || n > CLUSTER_MAX_DIMS) {
        return -1;
    }

    /* Compute dimensions and total points */
    uint64_t total = 1;
    for (int i = 0; i < n; i++) {
        grid->dims[i] = 1 << m[i];
        total *= (uint64_t)grid->dims[i];
    }
    grid->n = n;
    grid->total_points = total;

    /* Allocate index array */
    grid->indices = (uint64_t *)malloc(total * sizeof(uint64_t));
    if (!grid->indices) return -1;

    /* Encode all points using linearized iteration */
    uint32_t point[CLUSTER_MAX_DIMS];
    int coords[CLUSTER_MAX_DIMS];
    memset(coords, 0, sizeof(coords));

    for (uint64_t idx = 0; idx < total; idx++) {
        /* Convert linearized index to coordinates */
        uint64_t tmp = idx;
        for (int d = n - 1; d >= 0; d--) {
            coords[d] = (int)(tmp % (uint64_t)grid->dims[d]);
            tmp /= (uint64_t)grid->dims[d];
            point[d] = (uint32_t)coords[d];
        }
        grid->indices[idx] = encode(point, m, n);
    }

    fprintf(stderr, "    Allocated index grid: %llu points (", (unsigned long long)total);
    for (int i = 0; i < n; i++) {
        fprintf(stderr, "%d%s", grid->dims[i], (i < n-1) ? "x" : "");
    }
    fprintf(stderr, ")\n");

    return 0;
}

static void index_grid_free(index_grid_t *grid)
{
    if (grid && grid->indices) {
        free(grid->indices);
        grid->indices = NULL;
    }
}

/* ========================================================================== */
/* Cluster Counting                                                           */
/* ========================================================================== */

/*
 * Count clusters for a single n-dimensional query window.
 *
 * Parameters:
 *   grid         - precomputed index grid
 *   query_pos    - query window corner (n values)
 *   query_size   - query window size in each dimension (n values)
 *   buf          - scratch buffer for sorting
 *
 * Returns:
 *   Number of clusters (disjoint index intervals)
 */
static int count_clusters_nd(const index_grid_t *grid,
                             const int *query_pos,
                             const int *query_size,
                             index_buffer_t *buf)
{
    int n = grid->n;

    /* Compute total points in query window */
    uint64_t query_volume = 1;
    for (int d = 0; d < n; d++) {
        query_volume *= (uint64_t)query_size[d];
    }

    /* Collect indices from query window into buffer using linearized iteration */
    buf->count = 0;
    int rel_coords[CLUSTER_MAX_DIMS];
    int abs_coords[CLUSTER_MAX_DIMS];

    for (uint64_t qi = 0; qi < query_volume; qi++) {
        /* Convert linearized query index to relative coordinates */
        uint64_t tmp = qi;
        for (int d = n - 1; d >= 0; d--) {
            rel_coords[d] = (int)(tmp % (uint64_t)query_size[d]);
            tmp /= (uint64_t)query_size[d];
            abs_coords[d] = query_pos[d] + rel_coords[d];
        }

        /* Get the Hilbert index at this position */
        uint64_t grid_idx = linearize_coords(abs_coords, grid->dims, n);
        buf->indices[buf->count++] = grid->indices[grid_idx];
    }

    /* Sort indices */
    qsort(buf->indices, buf->count, sizeof(uint64_t), compare_uint64);

    /* Count gaps (where index[i] != index[i-1] + 1) */
    int clusters = 1;
    for (int i = 1; i < buf->count; i++) {
        if (buf->indices[i] != buf->indices[i - 1] + 1) {
            clusters++;
        }
    }

    return clusters;
}

/* ========================================================================== */
/* Clustering Statistics                                                      */
/* ========================================================================== */

typedef struct {
    double mean_clusters;
    double p95_clusters;
    int max_clusters;
    int min_clusters;
    uint64_t num_queries;  /* number of window positions tested */
} clustering_stats_t;

/* Comparison function for qsort on int */
static int compare_int(const void *a, const void *b)
{
    int ia = *(const int *)a;
    int ib = *(const int *)b;
    return ia - ib;
}

/*
 * Compute percentile of a sorted array of ints.
 * p should be in [0.0, 1.0].
 */
static double percentile_int(const int *sorted_values, int count, double p)
{
    if (count == 0) return 0.0;
    if (count == 1) return (double)sorted_values[0];

    /* Use linear interpolation for percentile */
    double index = p * (count - 1);
    int lower = (int)index;
    int upper = lower + 1;
    if (upper >= count) upper = count - 1;

    double frac = index - lower;
    return (double)sorted_values[lower] * (1.0 - frac) + (double)sorted_values[upper] * frac;
}

/*
 * Compute statistics over all valid window positions (exhaustive) - n-dimensional.
 * Note: Only practical for small grids due to exponential position count.
 */
static clustering_stats_t compute_clustering_exhaustive_nd(
    const index_grid_t *grid,
    const int *query_size)
{
    clustering_stats_t result = {0.0, 0.0, 0, 0, 0};
    int n = grid->n;

    /* Number of valid query positions per dimension and total */
    int n_positions_per_dim[CLUSTER_MAX_DIMS];
    uint64_t total_positions = 1;
    for (int d = 0; d < n; d++) {
        n_positions_per_dim[d] = grid->dims[d] - query_size[d] + 1;
        if (n_positions_per_dim[d] <= 0) {
            fprintf(stderr, "ERROR: Query window too large for grid in dim %d\n", d);
            return result;
        }
        total_positions *= (uint64_t)n_positions_per_dim[d];
    }

    result.num_queries = total_positions;

    /* Allocate array for cluster counts */
    int *cluster_counts = (int *)malloc(total_positions * sizeof(int));
    if (!cluster_counts) {
        fprintf(stderr, "ERROR: Failed to allocate cluster_counts array\n");
        return result;
    }

    /* Compute query volume for buffer allocation */
    uint64_t query_volume = 1;
    for (int d = 0; d < n; d++) {
        query_volume *= (uint64_t)query_size[d];
    }

    index_buffer_t buf;
    if (index_buffer_alloc(&buf, (int)query_volume) != 0) {
        fprintf(stderr, "ERROR: Failed to allocate index buffer\n");
        free(cluster_counts);
        return result;
    }

    /* Compute cluster counts for all positions */
    int64_t sum_clusters = 0;
    int max_clusters = 0;
    int min_clusters = (int)query_volume + 1;
    int query_pos[CLUSTER_MAX_DIMS];

    for (uint64_t pi = 0; pi < total_positions; pi++) {
        /* Convert linearized position index to query position */
        uint64_t tmp = pi;
        for (int d = n - 1; d >= 0; d--) {
            query_pos[d] = (int)(tmp % (uint64_t)n_positions_per_dim[d]);
            tmp /= (uint64_t)n_positions_per_dim[d];
        }

        int clusters = count_clusters_nd(grid, query_pos, query_size, &buf);
        cluster_counts[pi] = clusters;
        sum_clusters += clusters;
        if (clusters > max_clusters) max_clusters = clusters;
        if (clusters < min_clusters) min_clusters = clusters;
    }

    /* Compute mean */
    result.mean_clusters = (double)sum_clusters / (double)total_positions;
    result.max_clusters = max_clusters;
    result.min_clusters = min_clusters;

    /* Sort for percentile */
    qsort(cluster_counts, total_positions, sizeof(int), compare_int);
    result.p95_clusters = percentile_int(cluster_counts, (int)total_positions, 0.95);

    index_buffer_free(&buf);
    free(cluster_counts);

    return result;
}

/*
 * Simple xorshift64 PRNG for sampling.
 */
static uint64_t xorshift64(uint64_t *state)
{
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

/*
 * Compute statistics over random window positions (sampled) - n-dimensional.
 */
static clustering_stats_t compute_clustering_sampled_nd(
    const index_grid_t *grid,
    const int *query_size,
    int num_samples,
    uint64_t seed)
{
    clustering_stats_t result = {0.0, 0.0, 0, 0, 0};
    int n = grid->n;

    /* Number of valid query positions per dimension */
    int n_positions_per_dim[CLUSTER_MAX_DIMS];
    for (int d = 0; d < n; d++) {
        n_positions_per_dim[d] = grid->dims[d] - query_size[d] + 1;
        if (n_positions_per_dim[d] <= 0) {
            fprintf(stderr, "ERROR: Query window too large for grid in dim %d\n", d);
            return result;
        }
    }

    result.num_queries = (uint64_t)num_samples;

    /* Allocate array for cluster counts (for percentile computation) */
    int *cluster_counts = (int *)malloc(num_samples * sizeof(int));
    if (!cluster_counts) {
        fprintf(stderr, "ERROR: Failed to allocate cluster_counts array\n");
        return result;
    }

    /* Compute query volume for buffer allocation */
    uint64_t query_volume = 1;
    for (int d = 0; d < n; d++) {
        query_volume *= (uint64_t)query_size[d];
    }

    index_buffer_t buf;
    if (index_buffer_alloc(&buf, (int)query_volume) != 0) {
        fprintf(stderr, "ERROR: Failed to allocate index buffer\n");
        free(cluster_counts);
        return result;
    }

    /* Initialize PRNG */
    uint64_t rng_state = seed ? seed : 0xDEADBEEFCAFEBABEULL;

    /* Sample random positions */
    int64_t sum_clusters = 0;
    int max_clusters = 0;
    int min_clusters = (int)query_volume + 1;
    int query_pos[CLUSTER_MAX_DIMS];

    for (int i = 0; i < num_samples; i++) {
        /* Generate random position in each dimension */
        for (int d = 0; d < n; d++) {
            query_pos[d] = (int)(xorshift64(&rng_state) % (uint64_t)n_positions_per_dim[d]);
        }

        int clusters = count_clusters_nd(grid, query_pos, query_size, &buf);
        cluster_counts[i] = clusters;
        sum_clusters += clusters;
        if (clusters > max_clusters) max_clusters = clusters;
        if (clusters < min_clusters) min_clusters = clusters;
    }

    /* Compute mean */
    result.mean_clusters = (double)sum_clusters / num_samples;
    result.max_clusters = max_clusters;
    result.min_clusters = min_clusters;

    /* Sort for percentile */
    qsort(cluster_counts, num_samples, sizeof(int), compare_int);
    result.p95_clusters = percentile_int(cluster_counts, num_samples, 0.95);

    index_buffer_free(&buf);
    free(cluster_counts);

    return result;
}

/* ========================================================================== */
/* Output Functions                                                           */
/* ========================================================================== */

static void print_clustering_stats(const clustering_stats_t *s,
                                   const int *query_size, int n,
                                   const char *method, const char *label)
{
    fprintf(stderr, "%s (query=", label);
    for (int i = 0; i < n; i++) {
        fprintf(stderr, "%d%s", query_size[i], (i < n-1) ? "x" : "");
    }
    fprintf(stderr, ", method=%s):\n", method);
    fprintf(stderr, "  mean_clusters = %.4f\n", s->mean_clusters);
    fprintf(stderr, "  p95_clusters  = %.2f\n", s->p95_clusters);
    fprintf(stderr, "  max_clusters  = %d\n", s->max_clusters);
    fprintf(stderr, "  min_clusters  = %d\n", s->min_clusters);
    fprintf(stderr, "  num_queries   = %llu\n", (unsigned long long)s->num_queries);
}

static void print_csv_header(FILE *fp)
{
    fprintf(fp, "curve,dims,m0,m1,m2,m3,total_points,q0,q1,q2,q3,"
            "method,num_queries,mean_clusters,p95_clusters,max_clusters,min_clusters\n");
}

static void print_csv_row(FILE *fp, const char *curve_name, const int *m, int n,
                          uint64_t n_points, const int *query_size,
                          const char *method, const clustering_stats_t *stats)
{
    fprintf(fp, "%s,%d,%d,%d,%d,%d,%llu,%d,%d,%d,%d,%s,%llu,%.6f,%.2f,%d,%d\n",
            curve_name, n,
            m[0], (n > 1) ? m[1] : 0, (n > 2) ? m[2] : 0, (n > 3) ? m[3] : 0,
            (unsigned long long)n_points,
            query_size[0], (n > 1) ? query_size[1] : 0,
            (n > 2) ? query_size[2] : 0, (n > 3) ? query_size[3] : 0,
            method, (unsigned long long)stats->num_queries,
            stats->mean_clusters, stats->p95_clusters,
            stats->max_clusters, stats->min_clusters);
}

/* ========================================================================== */
/* Main Driver                                                                */
/* ========================================================================== */

typedef struct {
    const char *name;
    int m[CLUSTER_MAX_DIMS];
    int n;
} domain_config_t;

/*
 * Domain configurations for 4D experiments.
 * Using (2^7, 2^7, 2^5, 2^5) = 128x128x32x32 = 16M points as the baseline.
 * All Hilbert curves are identical in 2D, so 4D is needed to see differences.
 */
static const domain_config_t domains[] = {
    /* 4D configurations - 16M points total */
    {"4D_7755_equal_pairs", {7, 7, 5, 5, 0, 0, 0, 0}, 4},   /* 128x128x32x32 = 16M */
    {"4D_7655_mixed",       {7, 6, 5, 5, 0, 0, 0, 0}, 4},   /* 128x64x32x32 = 8M */
    {"4D_6655_smaller",     {6, 6, 5, 5, 0, 0, 0, 0}, 4},   /* 64x64x32x32 = 4M */
    {"4D_8654_aniso",       {8, 6, 5, 4, 0, 0, 0, 0}, 4},   /* 256x64x32x16 = 8M */
};

#define N_DOMAINS (sizeof(domains) / sizeof(domains[0]))

typedef struct {
    int size[CLUSTER_MAX_DIMS];
    int n;  /* Number of dimensions */
} query_size_t;

/*
 * Query window sizes for 4D experiments.
 * Surface area S_q determines expected clusters: E[clusters] = S_q / (2d).
 * For 4D hypercube with side s: S_q = 8 * s^3, so E[clusters] = s^3.
 */
static const query_size_t query_sizes[] = {
    /* 4D queries */
    {{2, 2, 2, 2, 0, 0, 0, 0}, 4},   /* 16 points, S_q=32, expect ~4 clusters */
    {{4, 4, 4, 4, 0, 0, 0, 0}, 4},   /* 256 points, S_q=256, expect ~32 clusters */
    {{8, 8, 4, 4, 0, 0, 0, 0}, 4},   /* 4096 points, anisotropic */
    {{4, 4, 2, 2, 0, 0, 0, 0}, 4},   /* 64 points, anisotropic */
    {{8, 8, 8, 8, 0, 0, 0, 0}, 4},   /* 4096 points, S_q=2048, expect ~256 clusters */
};

#define N_QUERY_SIZES (sizeof(query_sizes) / sizeof(query_sizes[0]))

/* Thresholds for exhaustive vs sampled computation */
#define EXHAUSTIVE_THRESHOLD (512 * 512)  /* Max query positions for exhaustive */
#define SAMPLE_SIZE 10000                 /* Number of samples for sampled method */
#define SAMPLE_SEED 42                    /* Random seed for reproducibility */

static const char *HDF5_FILE = "hilbert_tables.h5";

static void run_query_size(FILE *csv_fp, const char *curve_name,
                           const index_grid_t *grid, const int *m, int ndims,
                           uint64_t n_points, const int *query_size)
{
    /* Check if query fits in grid in all dimensions */
    for (int d = 0; d < ndims; d++) {
        if (query_size[d] > grid->dims[d]) {
            fprintf(stderr, "  Skipping query (larger than grid in dim %d)\n", d);
            return;
        }
    }

    /* Determine method based on number of positions (product across all dims) */
    uint64_t n_positions = 1;
    for (int d = 0; d < ndims; d++) {
        n_positions *= (uint64_t)(grid->dims[d] - query_size[d] + 1);
    }

    const char *method;
    clustering_stats_t stats;

    if (n_positions <= EXHAUSTIVE_THRESHOLD) {
        method = "exhaustive";
        stats = compute_clustering_exhaustive_nd(grid, query_size);
    } else {
        method = "sampled";
        stats = compute_clustering_sampled_nd(grid, query_size, SAMPLE_SIZE, SAMPLE_SEED);
    }

    print_clustering_stats(&stats, query_size, ndims, method, curve_name);
    print_csv_row(csv_fp, curve_name, m, ndims, n_points, query_size, method, &stats);
}

static void run_curve_variant(FILE *csv_fp, const char *curve_name,
                              const index_grid_t *grid, const int *m, int ndims)
{
    /* Filter query sizes by matching dimensionality */
    for (size_t qs = 0; qs < N_QUERY_SIZES; qs++) {
        if (query_sizes[qs].n != ndims) {
            continue;  /* Skip query sizes with different dimensionality */
        }
        run_query_size(csv_fp, curve_name, grid, m, ndims,
                       grid->total_points, query_sizes[qs].size);
    }
}

static void run_domain(FILE *csv_fp, const domain_config_t *domain)
{
    int m_array[CLUSTER_MAX_DIMS] = {0};
    for (int i = 0; i < domain->n; i++) {
        m_array[i] = domain->m[i];
    }

    fprintf(stderr, "\n=== Domain: %s (dims=%d, m={", domain->name, domain->n);
    for (int i = 0; i < domain->n; i++) {
        fprintf(stderr, "%d%s", m_array[i], (i < domain->n - 1) ? "," : "");
    }
    fprintf(stderr, "}) ===\n");

    /* Hamilton-CHI */
    {
        fprintf(stderr, "Computing Hamilton-CHI...\n");
        index_grid_t grid = {0};
        if (index_grid_alloc(&grid, hamilton_encode_wrapper, m_array, domain->n) != 0) {
            fprintf(stderr, "  ERROR: Failed to allocate index grid\n");
            return;
        }

        run_curve_variant(csv_fp, "Hamilton-CHI", &grid, m_array, domain->n);
        index_grid_free(&grid);
    }

    /* LC-CHI-BRGC */
    {
        fprintf(stderr, "Computing LC-CHI-BRGC...\n");
        if (hilbert_tables_init(HDF5_FILE, "brgc", 0, 0, 8) != 0) {
            fprintf(stderr, "  ERROR: Failed to load BRGC tables from %s\n", HDF5_FILE);
        } else {
            index_grid_t grid = {0};
            if (index_grid_alloc(&grid, lc_chi_encode_wrapper, m_array, domain->n) != 0) {
                fprintf(stderr, "  ERROR: Failed to allocate index grid\n");
            } else {
                run_curve_variant(csv_fp, "LC-CHI-BRGC", &grid, m_array, domain->n);
                index_grid_free(&grid);
            }
            hilbert_tables_cleanup();
        }
    }

    /* LC-CHI-Balanced (if tables exist) */
    {
        fprintf(stderr, "Computing LC-CHI-Balanced...\n");
        if (hilbert_tables_init(HDF5_FILE, "balanced", 0, 0, 8) != 0) {
            fprintf(stderr, "  SKIPPED: No balanced tables in %s\n", HDF5_FILE);
        } else {
            index_grid_t grid = {0};
            if (index_grid_alloc(&grid, lc_chi_encode_wrapper, m_array, domain->n) != 0) {
                fprintf(stderr, "  ERROR: Failed to allocate index grid\n");
            } else {
                run_curve_variant(csv_fp, "LC-CHI-Balanced", &grid, m_array, domain->n);
                index_grid_free(&grid);
            }
            hilbert_tables_cleanup();
        }
    }

    /* LC-CHI-Random (if tables exist) */
    {
        fprintf(stderr, "Computing LC-CHI-Random...\n");
        if (hilbert_tables_init(HDF5_FILE, "random", 0, 0, 8) != 0) {
            fprintf(stderr, "  SKIPPED: No random tables in %s\n", HDF5_FILE);
        } else {
            index_grid_t grid = {0};
            if (index_grid_alloc(&grid, lc_chi_encode_wrapper, m_array, domain->n) != 0) {
                fprintf(stderr, "  ERROR: Failed to allocate index grid\n");
            } else {
                run_curve_variant(csv_fp, "LC-CHI-Random", &grid, m_array, domain->n);
                index_grid_free(&grid);
            }
            hilbert_tables_cleanup();
        }
    }
}

static void print_usage(const char *prog)
{
    fprintf(stderr, "Usage: %s [OPTIONS]\n", prog);
    fprintf(stderr, "\nComputes range-query clustering statistics for space-filling curves.\n");
    fprintf(stderr, "Measures how many disjoint index intervals a query window produces.\n");
    fprintf(stderr, "\nOptions:\n");
    fprintf(stderr, "  --output FILE    Write CSV to FILE (default: stdout)\n");
    fprintf(stderr, "  --hdf5 FILE      Use FILE for Hilbert tables (default: hilbert_tables.h5)\n");
    fprintf(stderr, "  --help           Show this help\n");
    fprintf(stderr, "\nQuery sizes tested:\n");
    for (size_t i = 0; i < N_QUERY_SIZES; i++) {
        const query_size_t *qs = &query_sizes[i];
        uint64_t volume = 1;
        fprintf(stderr, "  %dD: ", qs->n);
        for (int d = 0; d < qs->n; d++) {
            fprintf(stderr, "%d%s", qs->size[d], (d < qs->n - 1) ? "x" : "");
            volume *= (uint64_t)qs->size[d];
        }
        fprintf(stderr, " (%llu points)\n", (unsigned long long)volume);
    }
    fprintf(stderr, "\nDomain configurations:\n");
    for (size_t i = 0; i < N_DOMAINS; i++) {
        uint64_t total_bits = 0;
        fprintf(stderr, "  %s: %dD, m=(", domains[i].name, domains[i].n);
        for (int d = 0; d < domains[i].n; d++) {
            fprintf(stderr, "%d%s", domains[i].m[d], (d < domains[i].n - 1) ? "," : "");
            total_bits += (uint64_t)domains[i].m[d];
        }
        fprintf(stderr, ") -> %llu points\n", (unsigned long long)((uint64_t)1 << total_bits));
    }
    fprintf(stderr, "\nMethod selection:\n");
    fprintf(stderr, "  - Exhaustive: when positions <= %d\n", EXHAUSTIVE_THRESHOLD);
    fprintf(stderr, "  - Sampled (%d queries): when positions > %d\n",
            SAMPLE_SIZE, EXHAUSTIVE_THRESHOLD);
}

int main(int argc, char **argv)
{
    const char *output_file = NULL;
    const char *hdf5_file = HDF5_FILE;

    /* Parse arguments */
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--output") == 0 && i + 1 < argc) {
            output_file = argv[++i];
        } else if (strcmp(argv[i], "--hdf5") == 0 && i + 1 < argc) {
            hdf5_file = argv[++i];
        } else if (strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return 0;
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            print_usage(argv[0]);
            return 1;
        }
    }

    /* Note about HDF5 file */
    if (strcmp(hdf5_file, HDF5_FILE) != 0) {
        fprintf(stderr, "Note: HDF5 file override not yet implemented, using: %s\n", HDF5_FILE);
    }

    /* Open output file */
    FILE *csv_fp = stdout;
    if (output_file) {
        csv_fp = fopen(output_file, "w");
        if (!csv_fp) {
            fprintf(stderr, "ERROR: Cannot open output file: %s\n", output_file);
            return 1;
        }
    }

    /* Print header */
    print_csv_header(csv_fp);

    /* Run all domains */
    fprintf(stderr, "\n========================================\n");
    fprintf(stderr, "Range-Query Clustering Statistics\n");
    fprintf(stderr, "========================================\n");

    for (size_t i = 0; i < N_DOMAINS; i++) {
        run_domain(csv_fp, &domains[i]);
    }

    fprintf(stderr, "\nDone.\n");

    if (output_file) {
        fclose(csv_fp);
        fprintf(stderr, "Results written to: %s\n", output_file);
    }

    return 0;
}
