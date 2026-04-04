/*
 * tables_hdf5.h
 *
 * HDF5-based storage and retrieval for Hilbert curve tables.
 *
 * This module provides a context-based API for storing and loading
 * Hilbert curve lookup tables (Gray code, Gray rank, child entry,
 * child direction) from HDF5 files.
 *
 * Tables are organized by:
 *   - name: "random", "brgc", "balanced", "monotone", etc.
 *   - k: dimension (1..10)
 *   - gray_index: index of the Gray code within that (name, k)
 *   - path_index: index of the child path within that Gray code
 *
 * HDF5 structure:
 *   /<name>/<k>/<gray_index>/gray            [2^k x uint16]
 *   /<name>/<k>/<gray_index>/gray_rank       [2^k x uint16]
 *   /<name>/<k>/<gray_index>/<path_index>/child_entry [2^k x uint16]
 *   /<name>/<k>/<gray_index>/<path_index>/child_dir   [2^k x uint16]
 */

#ifndef TABLES_HDF5_H
#define TABLES_HDF5_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Opaque context type */
typedef struct hilbert_tables_ctx hilbert_tables_ctx_t;

/* --------------------------------------------------------------------------
 * Context Management
 * -------------------------------------------------------------------------- */

/*
 * Open an existing HDF5 file for reading tables.
 * Returns NULL on error.
 */
hilbert_tables_ctx_t* hilbert_tables_open(const char* filename);

/*
 * Create a new HDF5 file (or truncate existing) for writing tables.
 * The file is opened in read/write mode.
 * Returns NULL on error.
 */
hilbert_tables_ctx_t* hilbert_tables_create(const char* filename);

/*
 * Open an existing HDF5 file for writing (appending) tables.
 * If the file doesn't exist, creates a new one.
 * Returns NULL on error.
 */
hilbert_tables_ctx_t* hilbert_tables_open_rw(const char* filename);

/*
 * Close the context and free resources.
 * Safe to call with NULL.
 */
void hilbert_tables_close(hilbert_tables_ctx_t* ctx);

/* --------------------------------------------------------------------------
 * Select Current Table
 * -------------------------------------------------------------------------- */

/*
 * Set the active table by name, gray_index, and path_index.
 * Subsequent lookup calls will use this table.
 * Note: Call hilbert_tables_preload() after this to load tables into memory.
 *
 * name:       Table family name ("brgc", "random", etc.)
 * gray_index: Index of the Gray code within (name, k)
 * path_index: Index of the child path within that Gray code
 *
 * Returns 0 on success, -1 on error (e.g., doesn't exist).
 */
int hilbert_tables_select(hilbert_tables_ctx_t* ctx, const char* name,
                          int gray_index, int path_index);

/*
 * Preload tables for all dimensions from 1 to max_dim.
 * Call after hilbert_tables_select() to load tables into memory.
 * Subsequent lookups will not access HDF5.
 *
 * max_dim: Maximum dimension to preload (1..10)
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_preload(hilbert_tables_ctx_t* ctx, int max_dim);

/* --------------------------------------------------------------------------
 * Table Lookup (auto-loads k on demand)
 * -------------------------------------------------------------------------- */

/*
 * Look up values in the currently selected table.
 * These functions auto-load the table for the given k if not already cached.
 * If the requested table doesn't exist, falls back to brgc/0/0.
 *
 * k: dimension (1..10)
 * w: position index (0..2^k-1)
 * g: Gray code value (0..2^k-1)
 *
 * Returns 0 on error (no table selected, k out of range, etc.)
 */
uint16_t hilbert_gray_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w);
uint16_t hilbert_gray_rank_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t g);
uint16_t hilbert_child_entry_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w);
uint16_t hilbert_child_dir_ctx(hilbert_tables_ctx_t* ctx, uint32_t k, uint32_t w);

/*
 * Check if the last load operation used the fallback to brgc/0/0.
 * Useful for knowing if the requested table was actually available.
 *
 * Returns 1 if fallback was used, 0 if the requested table was loaded.
 */
int hilbert_tables_fallback_used(hilbert_tables_ctx_t* ctx);

/* --------------------------------------------------------------------------
 * Storage API (for table generation)
 * -------------------------------------------------------------------------- */

/*
 * Add a Gray code to the HDF5 file.
 *
 * name:       Table family name ("brgc", "random", etc.)
 * k:          Dimension (1..10)
 * gray_index: Index for this Gray code within (name, k)
 * gray, gray_rank: Arrays of size 2^k
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_add_gray(hilbert_tables_ctx_t* ctx,
                            const char* name, int k, int gray_index,
                            const uint16_t* gray,
                            const uint16_t* gray_rank);

/*
 * Add a child path to an existing Gray code in the HDF5 file.
 *
 * name:       Table family name ("brgc", "random", etc.)
 * k:          Dimension (1..10)
 * gray_index: Index of the Gray code
 * path_index: Index for this path within that Gray code
 * child_entry, child_dir: Arrays of size 2^k
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_add_path(hilbert_tables_ctx_t* ctx,
                            const char* name, int k,
                            int gray_index, int path_index,
                            const uint16_t* child_entry,
                            const uint16_t* child_dir);

/* --------------------------------------------------------------------------
 * Uniqueness Checking API
 * -------------------------------------------------------------------------- */

/*
 * Check if a Gray code already exists in any family.
 * Compares the gray[] array directly.
 *
 * k:    Dimension (1..10)
 * gray: Array of size 2^k to check
 *
 * Returns 1 if exists, 0 if unique, -1 on error.
 */
int hilbert_tables_gray_exists(hilbert_tables_ctx_t* ctx, int k,
                               const uint16_t* gray);

/*
 * Check if a child_entry path already exists for a given Gray code.
 * Compares the child_entry[] array directly.
 *
 * name:        Table family name
 * k:           Dimension (1..10)
 * gray_index:  Index of the Gray code to check within
 * child_entry: Array of size 2^k to check
 *
 * Returns 1 if exists, 0 if unique, -1 on error.
 */
int hilbert_tables_path_exists(hilbert_tables_ctx_t* ctx,
                               const char* name, int k, int gray_index,
                               const uint16_t* child_entry);

/*
 * Count Gray codes for a given (name, k).
 * Returns count >= 0 on success, -1 on error.
 */
int hilbert_tables_gray_count(hilbert_tables_ctx_t* ctx, const char* name, int k);

/*
 * Count paths for a given (name, k, gray_index).
 * Returns count >= 0 on success, -1 on error.
 */
int hilbert_tables_path_count(hilbert_tables_ctx_t* ctx, const char* name,
                              int k, int gray_index);

/*
 * Read the Gray code array for a given (name, k, gray_index).
 *
 * gray_out: Output array of size 2^k, will be filled with gray[w] values.
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_read_gray(hilbert_tables_ctx_t* ctx,
                             const char* name, int k, int gray_index,
                             uint16_t* gray_out);

/* --------------------------------------------------------------------------
 * Method Attribute API
 * -------------------------------------------------------------------------- */

/*
 * Set the "method" attribute on child_entry and child_dir datasets.
 * The method describes how the child geometry was generated.
 *
 * method should be one of:
 *   - "hamilton": Hamilton's closed-form for BRGC
 *   - "alt-a": Alt A closed-form for BRGC
 *   - "alt-b": Alt B closed-form for BRGC
 *   - "all-ones": Hub state technique
 *   - "random": DP/search-generated
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_set_method(hilbert_tables_ctx_t* ctx,
                              const char* name, int k,
                              int gray_index, int path_index,
                              const char* method);

/*
 * Get the "method" attribute from a child_entry dataset.
 * Copies at most buf_size-1 chars to buf, null-terminates.
 *
 * Returns 0 on success, -1 on error or attribute not found.
 */
int hilbert_tables_get_method(hilbert_tables_ctx_t* ctx,
                              const char* name, int k,
                              int gray_index, int path_index,
                              char* buf, size_t buf_size);

#ifdef __cplusplus
}
#endif

#endif /* TABLES_HDF5_H */
