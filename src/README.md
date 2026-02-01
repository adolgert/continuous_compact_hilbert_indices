# Source Code Directory Overview

This directory contains C/C++ implementations and tools for anisotropic (unequal side lengths) Hilbert space-filling curves. The code supports both the paper and provides practical implementations.

## Core Hilbert Curve Implementations

### Production Implementations (Keep - Essential for Paper)

- **`anisotropic_hilbert.c`** - Main implementation used by the Python library (`libanisotropic_hilbert.so`). Follows Hamilton's geometric framework but with corrected activation embedding. Supports up to 32 dimensions with 128-bit indices.

- **`hamilton.c` + `hamilton.h`** - Faithful C translation of Hamilton & Rau-Chaplin's Algorithm 4 from the 2008 paper. **Contains the original bug** where the direction parameter `d` is not reindexed when the active axis set changes. Essential for demonstrating the bug and comparing against corrected versions.

- **`hilbert_affine.c`** - Corrected implementation using affine-map formulation. Supports three variants via `HILBERT_AFFINE_VARIANT` compile-time flag:
  - Variant 0: Hamilton's original closed form
  - Variant 1: Alternative mismatch walk (odd w uses 2-neighbor state)
  - Variant 2: Alternative mismatch walk (odd w alternates by w mod 4) [**Default**]

- **`hilbert_general.c`** - Table-based implementation using HDF5 lookup tables for Gray codes and child paths. Allows testing different Gray code families (BRGC, balanced, monotone, random).

### Supporting Infrastructure Files (Keep - Essential for Paper)

- **`setup_hilbert.c` + `setup_hilbert.h`** - Global context wrapper for HDF5-based Hilbert table lookups. Provides context-free function signatures compatible with the table-based implementation.

- **`tables_hdf5.c` + `tables_hdf5.h`** - HDF5 storage and retrieval system for Hilbert curve tables. Organizes tables as `/<family>/<k>/<gray_index>/<path_index>/{gray,gray_rank,child_entry,child_dir}`.

## Table and Gray Code Generation

### Generation Tools (Keep - Essential for Paper Tables)

- **`generate_fast_tables.cpp`** - Primary table generator using GF(2)^k mismatch-state dynamic programming. Two-step generation:
  1. Generate unique Gray codes for all families (brgc, theoremd, balanced, corollaryb, random)
  2. Generate unique child paths for each Gray code
  Outputs to HDF5 format.

- **`generate_gray.cpp` + `generate_gray.h`** - Gray code generation algorithms including:
  - BRGC (Binary Reflected Gray Code)
  - Theorem D construction (balanced transitions)
  - Balanced Gray codes (balanced edge distribution)
  - Corollary B construction (monotone with specific properties)
  - Random search with backtracking

- **`closed_form_brgc.cpp` + `closed_form_brgc.h`** - Closed-form formulas for BRGC and hub state techniques. Implements Hamilton's mismatch sequence and alternative variants.

## Paper Figure and Table Generation

### LaTeX Output Tools (Keep - Creates Paper Content)

- **`mismatch_example.cpp`** - Generates mismatch walk tables for 3D two-level Hilbert curves using non-BRGC Gray codes (balanced or theoremd). Outputs LaTeX tabular format for direct inclusion in `article.tex`.

## Metrics and Analysis Programs

### Paper Metrics (Keep - Generates Paper Data)

- **`hamilton_metrics.c`** - Measures discontinuities in Hamilton's implementation. Counts steps where consecutive points have Manhattan distance > 1, and computes max distance and geometric mean. Outputs CSV for paper tables.

- **`haverkort_metrics.c`** - Computes Haverkort's worst-case locality metrics (WL_inf, WL_2, WL_1) and bounding-box quality metrics (WBA, WBP) for space-filling curves. Reference: Haverkort & van Walderveen (2010).

- **`haverkort_metrics.h`** - Header for Haverkort metrics definitions.

- **`bounding_box_stats.c`** - Computes practical block bounding-box statistics for R-tree indexing. Simulates packing consecutive curve points into blocks and measures mean/p95/max area ratios.

- **`range_query_clustering.c`** - Computes range-query clustering statistics. Measures how many disjoint index intervals a rectangular query window produces. Reference: Moon et al. "Analysis of the Clustering Properties of the Hilbert Space-Filling Curve".

- **`range_query_clustering.sh`** - Complete run script for range-query clustering analysis comparing Hamilton-CHI vs LC-CHI curves.

## Test Files

### Unit Tests (Keep - Ensure Correctness)

- **`test_hilbert_affine.cpp`** - Test harness for `hilbert_affine.c`. Validates encode/decode roundtrips and bijection properties.

- **`test_hilbert_affine_alt.cpp`** - Test harness for `hilbert_affine_alt.c` (alternative implementation variants).

- **`test_hamilton.cpp`** - Test harness for Hamilton's implementation. Validates roundtrips even with the bug.

- **`test_hilbert_general.c`** - Test harness for table-based implementation using HDF5 tables.

- **`test_closed_form_brgc.cpp`** - Tests for closed-form BRGC functions and mismatch sequences.

- **`test_fast_tables_verify.c`** - Verifies correctness of tables generated by `generate_fast_tables`.

- **`test_fast_tables_methods.cpp`** - Integration test validating method attributes and exact values in generated tables.

- **`generate_gray_test.cpp`** - Test suite for Gray code generation algorithms.

- **`test_against_lean.c`** - Compares handwritten C implementation against Lean's verified implementation (requires Lean toolchain).

- **`test_header.h`** - Common test utilities and macros.

## Experimental/Investigation Files

These files were useful during development and investigation but are **not essential for the paper**:
 have the same extent. Not needed since `anisotropic_hilbert.c` handles this case.

- **`hilbert_affine_step.c`** - Appears to be exploration/development code for step-by-step Hilbert enumeration. Functionality is available in `hilbert_affine.c` via `hilbert_affine_decode_domain_stack()`.

- **`hilbert_neighbor.c`** - Efficient computation of Hilbert indices for coordinate neighbors. Optimization for spatial queries, not needed for the paper's core argument.

- **`hilbert_skip2.c`** - Skip-2 Hilbert iteration (compute p₂ = H(h+2) from p₀ = H(h) without intermediate point). Performance optimization, not essential for paper.

## Build System

- **`Makefile`** - Build system for all components. Key targets:
  - `all`: Build main library (`libanisotropic_hilbert.so`)
  - `test`: Run Python tests
  - `test_affine`, `test_affine_alt`: Run C++ tests
  - `test_general`: Run table-based tests
  - `generate_fast_tables`: Build table generator
  - `hamilton_metrics`, `haverkort_metrics`, `bounding_box_stats`, `range_query_clustering`: Build metrics programs
  - `clean`: Remove all build artifacts

## Recommendation Summary

### **KEEP** (Essential for Paper - 30 files):
- **Implementations:** anisotropic_hilbert.c, hamilton.{c,h}, hilbert_affine.c, hilbert_general.c
- **Infrastructure:** setup_hilbert.{c,h}, tables_hdf5.{c,h}
- **Table Headers:** balanced_tables.h, brgc_tables.h, monotone_tables.h, random_tables.h, hilbert_generated_tables.h
- **Generators:** generate_fast_tables.cpp, generate_gray.{cpp,h}, closed_form_brgc.{cpp,h}, generate_hilbert_tables.cpp, generate_hilbert_curves.sh
- **Paper Tools:** mismatch_example.cpp
- **Metrics:** hamilton_metrics.c, haverkort_metrics.{c,h}, bounding_box_stats.c, range_query_clustering.{c,sh}
- **Tests:** test_hilbert_affine.cpp, test_hilbert_affine_alt.cpp, test_hamilton.cpp, test_hilbert_general.c, test_closed_form_brgc.cpp, test_fast_tables_verify.c, test_fast_tables_methods.cpp, generate_gray_test.cpp, test_header.h
- **Build:** Makefile
