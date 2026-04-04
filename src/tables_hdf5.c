/*
 * tables_hdf5.c
 *
 * HDF5-based storage and retrieval for Hilbert curve tables.
 */

#define _POSIX_C_SOURCE 200809L  /* For strdup */

#include "tables_hdf5.h"
#include <hdf5.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define MAX_NAME_LEN 32
#define MAX_K 10
#define MIN_K 1

/* Context structure */
struct hilbert_tables_ctx {
    hid_t file_id;              /* HDF5 file handle, H5I_INVALID_HID if not open */
    char* filename;             /* For error messages */
    int writable;               /* 1 if opened for writing */

    /* Currently selected table */
    char current_name[MAX_NAME_LEN];
    int current_gray_index;
    int current_path_index;

    /* Multi-dimension cache: arrays indexed by k (1..max_dim), index 0 unused */
    int max_dim;                    /* Maximum preloaded dimension (0 = none) */
    uint16_t* gray[MAX_K + 1];       /* [k] -> 2^k array */
    uint16_t* gray_rank[MAX_K + 1];
    uint16_t* child_entry[MAX_K + 1];
    uint16_t* child_dir[MAX_K + 1];

    /* Actual loaded table (may differ from requested if fallback occurred) */
    char loaded_name[MAX_NAME_LEN];
    int loaded_gray_index;
    int loaded_path_index;
    int fallback_used;          /* 1 if we fell back to brgc/0/0 */
};

/* Check if file handle is valid */
static int file_is_valid(hid_t file_id)
{
    return file_id >= 0 && H5Iis_valid(file_id) > 0;
}

/* --------------------------------------------------------------------------
 * Internal helpers
 * -------------------------------------------------------------------------- */

static void free_cache(hilbert_tables_ctx_t* ctx)
{
    for (int k = 1; k <= MAX_K; k++) {
        if (ctx->gray[k]) { free(ctx->gray[k]); ctx->gray[k] = NULL; }
        if (ctx->gray_rank[k]) { free(ctx->gray_rank[k]); ctx->gray_rank[k] = NULL; }
        if (ctx->child_entry[k]) { free(ctx->child_entry[k]); ctx->child_entry[k] = NULL; }
        if (ctx->child_dir[k]) { free(ctx->child_dir[k]); ctx->child_dir[k] = NULL; }
    }
    ctx->max_dim = 0;
}

/* Build path like "/brgc/3" for (name, k) */
static void build_name_k_path(char* buf, size_t bufsize,
                              const char* name, int k)
{
    snprintf(buf, bufsize, "/%s/%d", name, k);
}

/* Build path like "/brgc/3/0" for (name, k, gray_index) */
static void build_gray_group_path(char* buf, size_t bufsize,
                                  const char* name, int k, int gray_index)
{
    snprintf(buf, bufsize, "/%s/%d/%d", name, k, gray_index);
}

/* Build path like "/brgc/3/0/gray" for Gray code data */
static void build_gray_dataset_path(char* buf, size_t bufsize,
                                    const char* name, int k, int gray_index,
                                    const char* dataset)
{
    snprintf(buf, bufsize, "/%s/%d/%d/%s", name, k, gray_index, dataset);
}

/* Build path like "/brgc/3/0/1" for (name, k, gray_index, path_index) */
static void build_path_group_path(char* buf, size_t bufsize,
                                  const char* name, int k,
                                  int gray_index, int path_index)
{
    snprintf(buf, bufsize, "/%s/%d/%d/%d", name, k, gray_index, path_index);
}

/* Build path like "/brgc/3/0/1/child_entry" for child path data */
static void build_path_dataset_path(char* buf, size_t bufsize,
                                    const char* name, int k,
                                    int gray_index, int path_index,
                                    const char* dataset)
{
    snprintf(buf, bufsize, "/%s/%d/%d/%d/%s", name, k, gray_index, path_index, dataset);
}

/* Check if a group exists */
static int group_exists(hid_t file_id, const char* path)
{
    htri_t exists = H5Lexists(file_id, path, H5P_DEFAULT);
    return exists > 0;
}

/* Create group and all parent groups if needed */
static int create_group_at_path(hid_t file_id, const char* path)
{
    hid_t gcpl = H5Pcreate(H5P_LINK_CREATE);
    H5Pset_create_intermediate_group(gcpl, 1);

    hid_t grp = H5Gcreate2(file_id, path, gcpl, H5P_DEFAULT, H5P_DEFAULT);
    H5Pclose(gcpl);

    if (grp < 0) {
        /* Group might already exist, try to open it */
        grp = H5Gopen2(file_id, path, H5P_DEFAULT);
        if (grp < 0) return -1;
    }
    H5Gclose(grp);
    return 0;
}

/* Create group for gray code: /<name>/<k>/<gray_index> */
static int create_gray_group(hid_t file_id, const char* name, int k, int gray_index)
{
    char path[128];
    build_gray_group_path(path, sizeof(path), name, k, gray_index);
    return create_group_at_path(file_id, path);
}

/* Create group for path: /<name>/<k>/<gray_index>/<path_index> */
static int create_path_group(hid_t file_id, const char* name, int k,
                             int gray_index, int path_index)
{
    char path[128];
    build_path_group_path(path, sizeof(path), name, k, gray_index, path_index);
    return create_group_at_path(file_id, path);
}

/* Write a uint16 array dataset, replacing if it exists */
static int write_dataset(hid_t file_id, const char* path,
                         const uint16_t* data, hsize_t size)
{
    /* Delete existing dataset if present */
    if (H5Lexists(file_id, path, H5P_DEFAULT) > 0) {
        H5Ldelete(file_id, path, H5P_DEFAULT);
    }

    hid_t space = H5Screate_simple(1, &size, NULL);
    if (space < 0) return -1;

    hid_t dset = H5Dcreate2(file_id, path, H5T_NATIVE_UINT16, space,
                            H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dset < 0) {
        H5Sclose(space);
        return -1;
    }

    herr_t status = H5Dwrite(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL,
                             H5P_DEFAULT, data);

    H5Dclose(dset);
    H5Sclose(space);

    return (status < 0) ? -1 : 0;
}

/* Read a uint16 array dataset */
static uint16_t* read_dataset(hid_t file_id, const char* path, hsize_t expected_size)
{
    if (H5Lexists(file_id, path, H5P_DEFAULT) <= 0) {
        return NULL;
    }

    hid_t dset = H5Dopen2(file_id, path, H5P_DEFAULT);
    if (dset < 0) return NULL;

    hid_t space = H5Dget_space(dset);
    if (space < 0) {
        H5Dclose(dset);
        return NULL;
    }

    hsize_t dims[1];
    int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
    H5Sclose(space);

    if (ndims != 1 || dims[0] != expected_size) {
        H5Dclose(dset);
        return NULL;
    }

    uint16_t* data = (uint16_t*)malloc(expected_size * sizeof(uint16_t));
    if (!data) {
        H5Dclose(dset);
        return NULL;
    }

    herr_t status = H5Dread(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL,
                            H5P_DEFAULT, data);
    H5Dclose(dset);

    if (status < 0) {
        free(data);
        return NULL;
    }

    return data;
}

/* Try to load tables for given (name, k, gray_index, path_index) into cache slot k.
 * Returns 0 on success, -1 on failure. Does NOT do fallback - just loads.
 * Does NOT free existing cache - caller should do that if needed. */
static int try_load_tables_for_k(hilbert_tables_ctx_t* ctx, int k,
                                 const char* name, int gray_index, int path_index)
{
    if (k < MIN_K || k > MAX_K) return -1;
    if (!name || name[0] == '\0') return -1;
    if (gray_index < 0 || path_index < 0) return -1;

    hsize_t size = (hsize_t)(1u << k);
    char path[128];

    /* Gray code data is at /<name>/<k>/<gray_index>/gray */
    build_gray_dataset_path(path, sizeof(path), name, k, gray_index, "gray");
    ctx->gray[k] = read_dataset(ctx->file_id, path, size);
    if (!ctx->gray[k]) goto fail;

    build_gray_dataset_path(path, sizeof(path), name, k, gray_index, "gray_rank");
    ctx->gray_rank[k] = read_dataset(ctx->file_id, path, size);
    if (!ctx->gray_rank[k]) goto fail;

    /* Child path data is at /<name>/<k>/<gray_index>/<path_index>/child_entry */
    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_entry");
    ctx->child_entry[k] = read_dataset(ctx->file_id, path, size);
    if (!ctx->child_entry[k]) goto fail;

    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_dir");
    ctx->child_dir[k] = read_dataset(ctx->file_id, path, size);
    if (!ctx->child_dir[k]) goto fail;

    return 0;

fail:
    /* Free just this dimension's data on failure */
    if (ctx->gray[k]) { free(ctx->gray[k]); ctx->gray[k] = NULL; }
    if (ctx->gray_rank[k]) { free(ctx->gray_rank[k]); ctx->gray_rank[k] = NULL; }
    if (ctx->child_entry[k]) { free(ctx->child_entry[k]); ctx->child_entry[k] = NULL; }
    if (ctx->child_dir[k]) { free(ctx->child_dir[k]); ctx->child_dir[k] = NULL; }
    return -1;
}

/* Load tables for given (name, k, gray_index, path_index) into cache slot k.
 * Falls back to brgc/0/0 if requested table doesn't exist. */
static int load_tables_for_k(hilbert_tables_ctx_t* ctx, int k,
                             int* fallback_used)
{
    if (k < MIN_K || k > MAX_K) return -1;
    if (ctx->current_name[0] == '\0') return -1;
    if (ctx->current_gray_index < 0 || ctx->current_path_index < 0) return -1;

    *fallback_used = 0;

    /* First try to load the requested table */
    if (try_load_tables_for_k(ctx, k, ctx->current_name,
                              ctx->current_gray_index, ctx->current_path_index) == 0) {
        return 0;  /* Success */
    }

    /* If that failed and we weren't already requesting brgc/0/0, try fallback */
    if (strcmp(ctx->current_name, "brgc") != 0 ||
        ctx->current_gray_index != 0 ||
        ctx->current_path_index != 0) {

        if (try_load_tables_for_k(ctx, k, "brgc", 0, 0) == 0) {
            *fallback_used = 1;
            return 0;  /* Fallback success */
        }
    }

    /* Both failed */
    return -1;
}

/* Preload tables for all dimensions from 1 to max_dim.
 * Falls back to brgc/0/0 if requested table doesn't exist for any k. */
static int preload_all_dimensions(hilbert_tables_ctx_t* ctx, int max_dim)
{
    if (!ctx) return -1;
    if (max_dim < MIN_K) max_dim = MIN_K;
    if (max_dim > MAX_K) max_dim = MAX_K;
    if (ctx->current_name[0] == '\0') return -1;
    if (ctx->current_gray_index < 0 || ctx->current_path_index < 0) return -1;

    /* Free any existing cache */
    free_cache(ctx);

    ctx->fallback_used = 0;

    for (int k = 1; k <= max_dim; k++) {
        int fallback = 0;
        if (load_tables_for_k(ctx, k, &fallback) < 0) {
            free_cache(ctx);
            return -1;
        }
        if (fallback) {
            ctx->fallback_used = 1;
        }
    }

    /* Record what was loaded */
    strncpy(ctx->loaded_name, ctx->current_name, MAX_NAME_LEN - 1);
    ctx->loaded_name[MAX_NAME_LEN - 1] = '\0';
    ctx->loaded_gray_index = ctx->current_gray_index;
    ctx->loaded_path_index = ctx->current_path_index;
    ctx->max_dim = max_dim;

    return 0;
}

/* --------------------------------------------------------------------------
 * Context Management
 * -------------------------------------------------------------------------- */

hilbert_tables_ctx_t* hilbert_tables_open(const char* filename)
{
    if (!filename) return NULL;

    hilbert_tables_ctx_t* ctx = (hilbert_tables_ctx_t*)calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;

    ctx->file_id = -1;  /* Initialize to invalid */

    /* Suppress HDF5 error output for cleaner error handling */
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    ctx->file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (ctx->file_id < 0) {
        free(ctx);
        return NULL;
    }

    ctx->filename = strdup(filename);
    ctx->writable = 0;
    ctx->current_gray_index = -1;
    ctx->current_path_index = -1;

    return ctx;
}

hilbert_tables_ctx_t* hilbert_tables_create(const char* filename)
{
    if (!filename) return NULL;

    hilbert_tables_ctx_t* ctx = (hilbert_tables_ctx_t*)calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;

    ctx->file_id = -1;  /* Initialize to invalid */

    /* Suppress HDF5 error output for cleaner error handling */
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    ctx->file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (ctx->file_id < 0) {
        free(ctx);
        return NULL;
    }

    ctx->filename = strdup(filename);
    ctx->writable = 1;
    ctx->current_gray_index = -1;
    ctx->current_path_index = -1;

    return ctx;
}

hilbert_tables_ctx_t* hilbert_tables_open_rw(const char* filename)
{
    if (!filename) return NULL;

    hilbert_tables_ctx_t* ctx = (hilbert_tables_ctx_t*)calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;

    ctx->file_id = -1;  /* Initialize to invalid */

    /* Suppress HDF5 error output for cleaner error handling */
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    /* Try to open existing file for read/write */
    ctx->file_id = H5Fopen(filename, H5F_ACC_RDWR, H5P_DEFAULT);
    if (ctx->file_id < 0) {
        /* File doesn't exist, create new one */
        ctx->file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (ctx->file_id < 0) {
            free(ctx);
            return NULL;
        }
    }

    ctx->filename = strdup(filename);
    ctx->writable = 1;
    ctx->current_gray_index = -1;
    ctx->current_path_index = -1;

    return ctx;
}

void hilbert_tables_close(hilbert_tables_ctx_t* ctx)
{
    if (!ctx) return;

    free_cache(ctx);

    if (file_is_valid(ctx->file_id)) {
        H5Fclose(ctx->file_id);
    }
    if (ctx->filename) {
        free(ctx->filename);
    }
    free(ctx);
}

/* --------------------------------------------------------------------------
 * Select Current Table
 * -------------------------------------------------------------------------- */

int hilbert_tables_select(hilbert_tables_ctx_t* ctx, const char* name,
                          int gray_index, int path_index)
{
    if (!ctx || !name || gray_index < 0 || path_index < 0) return -1;

    /* Update selection - we defer validation to load time since we need k */
    strncpy(ctx->current_name, name, MAX_NAME_LEN - 1);
    ctx->current_name[MAX_NAME_LEN - 1] = '\0';
    ctx->current_gray_index = gray_index;
    ctx->current_path_index = path_index;

    /* Invalidate cache (will reload on next access) */
    free_cache(ctx);

    return 0;
}

int hilbert_tables_preload(hilbert_tables_ctx_t* ctx, int max_dim)
{
    return preload_all_dimensions(ctx, max_dim);
}

/* --------------------------------------------------------------------------
 * Table Lookup (uses preloaded cache)
 * -------------------------------------------------------------------------- */

static int ensure_loaded(hilbert_tables_ctx_t* ctx, uint32_t k)
{
    if (!ctx) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if ((int)k > ctx->max_dim) return -1;
    if (!ctx->gray[k]) return -1;
    return 0;
}

uint16_t hilbert_gray_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w)
{
    if (ensure_loaded(ctx, k) < 0) return 0;
    if (w >= (1u << k)) return 0;
    return ctx->gray[k][w];
}

uint16_t hilbert_gray_rank_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t g)
{
    if (ensure_loaded(ctx, k) < 0) return 0;
    if (g >= (1u << k)) return 0;
    return ctx->gray_rank[k][g];
}

uint16_t hilbert_child_entry_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w)
{
    if (ensure_loaded(ctx, k) < 0) return 0;
    if (w >= (1u << k)) return 0;
    return ctx->child_entry[k][w];
}

uint16_t hilbert_child_dir_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w)
{
    if (ensure_loaded(ctx, k) < 0) return 0;
    if (w >= (1u << k)) return 0;
    return ctx->child_dir[k][w];
}

int hilbert_tables_fallback_used(hilbert_tables_ctx_t* ctx)
{
    if (!ctx) return 0;
    return ctx->fallback_used;
}

/* --------------------------------------------------------------------------
 * Storage API
 * -------------------------------------------------------------------------- */

int hilbert_tables_add_gray(hilbert_tables_ctx_t* ctx,
                            const char* name, int k, int gray_index,
                            const uint16_t* gray,
                            const uint16_t* gray_rank)
{
    if (!ctx || !ctx->writable) return -1;
    if (!name || gray_index < 0) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (!gray || !gray_rank) return -1;

    /* Create group structure: /<name>/<k>/<gray_index> */
    if (create_gray_group(ctx->file_id, name, k, gray_index) < 0) {
        return -1;
    }

    hsize_t size = (hsize_t)(1u << k);
    char path[128];

    build_gray_dataset_path(path, sizeof(path), name, k, gray_index, "gray");
    if (write_dataset(ctx->file_id, path, gray, size) < 0) return -1;

    build_gray_dataset_path(path, sizeof(path), name, k, gray_index, "gray_rank");
    if (write_dataset(ctx->file_id, path, gray_rank, size) < 0) return -1;

    /* Flush to ensure data is written */
    H5Fflush(ctx->file_id, H5F_SCOPE_GLOBAL);

    return 0;
}

int hilbert_tables_add_path(hilbert_tables_ctx_t* ctx,
                            const char* name, int k,
                            int gray_index, int path_index,
                            const uint16_t* child_entry,
                            const uint16_t* child_dir)
{
    if (!ctx || !ctx->writable) return -1;
    if (!name || gray_index < 0 || path_index < 0) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (!child_entry || !child_dir) return -1;

    /* Create group structure: /<name>/<k>/<gray_index>/<path_index> */
    if (create_path_group(ctx->file_id, name, k, gray_index, path_index) < 0) {
        return -1;
    }

    hsize_t size = (hsize_t)(1u << k);
    char path[128];

    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_entry");
    if (write_dataset(ctx->file_id, path, child_entry, size) < 0) return -1;

    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_dir");
    if (write_dataset(ctx->file_id, path, child_dir, size) < 0) return -1;

    /* Flush to ensure data is written */
    H5Fflush(ctx->file_id, H5F_SCOPE_GLOBAL);

    return 0;
}

/* --------------------------------------------------------------------------
 * Uniqueness Checking API
 * -------------------------------------------------------------------------- */

/* List of all family names for uniqueness checking */
static const char* ALL_FAMILY_NAMES[] = {
    "brgc", "theoremd", "balanced", "corollaryb", "random", NULL
};

int hilbert_tables_gray_exists(hilbert_tables_ctx_t* ctx, int k,
                               const uint16_t* gray)
{
    if (!ctx || !gray) return -1;
    if (k < MIN_K || k > MAX_K) return -1;

    hsize_t size = (hsize_t)(1u << k);
    char path[128];

    /* Check all families */
    for (const char** family = ALL_FAMILY_NAMES; *family != NULL; family++) {
        /* Check all gray indices for this family */
        for (int gi = 0; gi < 1000; gi++) {  /* Reasonable upper bound */
            build_gray_dataset_path(path, sizeof(path), *family, k, gi, "gray");

            if (H5Lexists(ctx->file_id, path, H5P_DEFAULT) <= 0) {
                break;  /* No more gray codes in this family for this k */
            }

            /* Read and compare */
            uint16_t* existing = read_dataset(ctx->file_id, path, size);
            if (!existing) continue;

            int match = (memcmp(existing, gray, size * sizeof(uint16_t)) == 0);
            free(existing);

            if (match) {
                return 1;  /* Found duplicate */
            }
        }
    }

    return 0;  /* Unique */
}

int hilbert_tables_path_exists(hilbert_tables_ctx_t* ctx,
                               const char* name, int k, int gray_index,
                               const uint16_t* child_entry)
{
    if (!ctx || !name || !child_entry) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (gray_index < 0) return -1;

    hsize_t size = (hsize_t)(1u << k);
    char path[128];

    /* Check all path indices for this gray code */
    for (int pi = 0; pi < 1000; pi++) {  /* Reasonable upper bound */
        build_path_dataset_path(path, sizeof(path), name, k, gray_index, pi, "child_entry");

        if (H5Lexists(ctx->file_id, path, H5P_DEFAULT) <= 0) {
            break;  /* No more paths */
        }

        /* Read and compare */
        uint16_t* existing = read_dataset(ctx->file_id, path, size);
        if (!existing) continue;

        int match = (memcmp(existing, child_entry, size * sizeof(uint16_t)) == 0);
        free(existing);

        if (match) {
            return 1;  /* Found duplicate */
        }
    }

    return 0;  /* Unique */
}

int hilbert_tables_gray_count(hilbert_tables_ctx_t* ctx, const char* name, int k)
{
    if (!ctx || !name) return -1;
    if (k < MIN_K || k > MAX_K) return -1;

    char path[128];
    int count = 0;

    for (int gi = 0; gi < 1000; gi++) {
        build_gray_group_path(path, sizeof(path), name, k, gi);
        if (group_exists(ctx->file_id, path)) {
            count++;
        } else {
            break;
        }
    }

    return count;
}

int hilbert_tables_path_count(hilbert_tables_ctx_t* ctx, const char* name,
                              int k, int gray_index)
{
    if (!ctx || !name) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (gray_index < 0) return -1;

    char path[128];
    int count = 0;

    for (int pi = 0; pi < 1000; pi++) {
        build_path_group_path(path, sizeof(path), name, k, gray_index, pi);
        if (group_exists(ctx->file_id, path)) {
            count++;
        } else {
            break;
        }
    }

    return count;
}

int hilbert_tables_read_gray(hilbert_tables_ctx_t* ctx,
                             const char* name, int k, int gray_index,
                             uint16_t* gray_out)
{
    if (!ctx || !name || !gray_out) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (gray_index < 0) return -1;
    if (!file_is_valid(ctx->file_id)) return -1;

    char path[128];
    build_gray_dataset_path(path, sizeof(path), name, k, gray_index, "gray");

    hid_t dset = H5Dopen2(ctx->file_id, path, H5P_DEFAULT);
    if (dset < 0) return -1;

    herr_t status = H5Dread(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL,
                            H5P_DEFAULT, gray_out);
    H5Dclose(dset);

    return (status >= 0) ? 0 : -1;
}

/* --------------------------------------------------------------------------
 * Method Attribute API
 * -------------------------------------------------------------------------- */

/* Write a string attribute to a dataset */
static int write_string_attribute(hid_t dset_id, const char* attr_name,
                                  const char* value)
{
    if (dset_id < 0 || !attr_name || !value) return -1;

    /* Create fixed-length string type */
    size_t len = strlen(value) + 1;
    hid_t atype = H5Tcopy(H5T_C_S1);
    if (atype < 0) return -1;

    H5Tset_size(atype, len);
    H5Tset_strpad(atype, H5T_STR_NULLTERM);

    /* Create scalar dataspace for attribute */
    hid_t aspace = H5Screate(H5S_SCALAR);
    if (aspace < 0) {
        H5Tclose(atype);
        return -1;
    }

    /* Delete existing attribute if present */
    if (H5Aexists(dset_id, attr_name) > 0) {
        H5Adelete(dset_id, attr_name);
    }

    /* Create and write attribute */
    hid_t attr = H5Acreate2(dset_id, attr_name, atype, aspace,
                            H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0) {
        H5Sclose(aspace);
        H5Tclose(atype);
        return -1;
    }

    herr_t status = H5Awrite(attr, atype, value);

    H5Aclose(attr);
    H5Sclose(aspace);
    H5Tclose(atype);

    return (status < 0) ? -1 : 0;
}

/* Read a string attribute from a dataset */
static int read_string_attribute(hid_t dset_id, const char* attr_name,
                                 char* buf, size_t buf_size)
{
    if (dset_id < 0 || !attr_name || !buf || buf_size == 0) return -1;

    /* Check if attribute exists */
    if (H5Aexists(dset_id, attr_name) <= 0) {
        return -1;
    }

    hid_t attr = H5Aopen(dset_id, attr_name, H5P_DEFAULT);
    if (attr < 0) return -1;

    /* Get attribute type and size */
    hid_t atype = H5Aget_type(attr);
    if (atype < 0) {
        H5Aclose(attr);
        return -1;
    }

    size_t attr_size = H5Tget_size(atype);
    if (attr_size == 0 || attr_size > buf_size) {
        H5Tclose(atype);
        H5Aclose(attr);
        return -1;
    }

    /* Read attribute value */
    herr_t status = H5Aread(attr, atype, buf);

    H5Tclose(atype);
    H5Aclose(attr);

    if (status < 0) return -1;

    /* Ensure null termination */
    buf[buf_size - 1] = '\0';

    return 0;
}

int hilbert_tables_set_method(hilbert_tables_ctx_t* ctx,
                              const char* name, int k,
                              int gray_index, int path_index,
                              const char* method)
{
    if (!ctx || !ctx->writable) return -1;
    if (!name || !method) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (gray_index < 0 || path_index < 0) return -1;

    char path[128];
    int result = 0;

    /* Set attribute on child_entry dataset */
    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_entry");
    hid_t dset = H5Dopen2(ctx->file_id, path, H5P_DEFAULT);
    if (dset < 0) return -1;

    if (write_string_attribute(dset, "method", method) < 0) {
        result = -1;
    }
    H5Dclose(dset);

    if (result < 0) return result;

    /* Set attribute on child_dir dataset */
    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_dir");
    dset = H5Dopen2(ctx->file_id, path, H5P_DEFAULT);
    if (dset < 0) return -1;

    if (write_string_attribute(dset, "method", method) < 0) {
        result = -1;
    }
    H5Dclose(dset);

    /* Flush to ensure data is written */
    if (result == 0) {
        H5Fflush(ctx->file_id, H5F_SCOPE_GLOBAL);
    }

    return result;
}

int hilbert_tables_get_method(hilbert_tables_ctx_t* ctx,
                              const char* name, int k,
                              int gray_index, int path_index,
                              char* buf, size_t buf_size)
{
    if (!ctx || !name || !buf || buf_size == 0) return -1;
    if (k < MIN_K || k > MAX_K) return -1;
    if (gray_index < 0 || path_index < 0) return -1;

    char path[128];

    /* Read attribute from child_entry dataset */
    build_path_dataset_path(path, sizeof(path), name, k, gray_index, path_index, "child_entry");
    hid_t dset = H5Dopen2(ctx->file_id, path, H5P_DEFAULT);
    if (dset < 0) return -1;

    int result = read_string_attribute(dset, "method", buf, buf_size);
    H5Dclose(dset);

    return result;
}
