/*
 * setup_hilbert.h
 *
 * Global context for HDF5-based Hilbert curve table lookups.
 * Provides the same function signatures as random_tables.h but loads
 * tables from HDF5 files at runtime.
 *
 * Usage:
 *   1. Call hilbert_tables_init() once at program start
 *   2. Use hilbert_gray(), hilbert_gray_rank(), etc. as before
 *   3. Call hilbert_tables_switch() to change table sets
 *   4. Call hilbert_tables_cleanup() at program end
 */

#ifndef SETUP_HILBERT_H
#define SETUP_HILBERT_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Initialize global Hilbert tables from HDF5 file.
 * Preloads tables for all dimensions from 1 to max_dim.
 * Must be called before any hilbert_gray/etc functions.
 *
 * filename:   Path to HDF5 file containing Hilbert tables
 * name:       Table family name ("brgc", "balanced", "random", etc.)
 * gray_index: Index of the Gray code within (name, k)
 * path_index: Index of the child path within that Gray code
 * max_dim:    Maximum dimension to preload (1..10, or 0 for default=10)
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_init(const char* filename, const char* name,
                        int gray_index, int path_index, int max_dim);

/*
 * Cleanup global Hilbert tables context.
 * Safe to call multiple times or with no prior init.
 */
void hilbert_tables_cleanup(void);

/*
 * Change to a different table set (same file).
 * Requires hilbert_tables_init() to have been called first.
 *
 * name:       Table family name ("brgc", "balanced", "random", etc.)
 * gray_index: Index of the Gray code within (name, k)
 * path_index: Index of the child path within that Gray code
 *
 * Returns 0 on success, -1 on error.
 */
int hilbert_tables_switch(const char* name, int gray_index, int path_index);

/*
 * Table lookup functions - same signatures as random_tables.h
 *
 * k: dimension (1..10)
 * w: position index (0..2^k-1)
 * g: Gray code value (0..2^k-1)
 *
 * Returns 0 on error (no tables loaded, k out of range, etc.)
 * If requested table doesn't exist, falls back to brgc/0/0 automatically.
 */
uint16_t hilbert_gray(uint32_t k, uint32_t w);
uint16_t hilbert_gray_rank(uint32_t k, uint32_t g);
uint16_t hilbert_child_entry(uint32_t k, uint32_t w);
uint16_t hilbert_child_dir(uint32_t k, uint32_t w);

/*
 * Check if the last lookup used fallback to brgc/0/0.
 * Returns 1 if fallback was used, 0 if the requested table was available.
 */
int hilbert_tables_fallback_used_global(void);

#ifdef __cplusplus
}
#endif

#endif /* SETUP_HILBERT_H */
