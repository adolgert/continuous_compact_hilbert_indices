# Root Makefile for Continuous Compact Hilbert Indices
# Delegates all build commands to src/Makefile with BUILD_DIR set

# Export BUILD_DIR for use by src/Makefile
export BUILD_DIR := $(CURDIR)/build

.PHONY: all clean test quicktest test_affine test_affine_verbose test_affine_lean
.PHONY: test_general test_general_verbose test_gray test_gray_verbose
.PHONY: test_compare test_compare_verbose test_closed_form test_closed_form_verbose
.PHONY: test_fast_tables test_fast_tables_methods test_hamilton
.PHONY: generate_fast_tables hamilton_metrics haverkort_metrics
.PHONY: bounding_box_stats range_query_clustering mismatch_example
.PHONY: build_dir info debug snippets plots venv

# Default target
all: build_dir
	$(MAKE) -C src

# Ensure build directory exists
build_dir:
	@mkdir -p $(BUILD_DIR)

# Debug build
debug: build_dir
	$(MAKE) -C src debug

# Python tests
test: all
	$(MAKE) -C src test

quicktest: all
	$(MAKE) -C src quicktest

# C/C++ test targets
test_affine: all
	$(MAKE) -C src test_affine

test_affine_verbose: all
	$(MAKE) -C src test_affine_verbose

test_affine_lean: all
	$(MAKE) -C src test_affine_lean

test_general: all
	$(MAKE) -C src test_general

test_general_verbose: all
	$(MAKE) -C src test_general_verbose

test_gray: all
	$(MAKE) -C src test_gray

test_gray_verbose: all
	$(MAKE) -C src test_gray_verbose

test_compare: all
	$(MAKE) -C src test_compare

test_compare_verbose: all
	$(MAKE) -C src test_compare_verbose

test_closed_form: all
	$(MAKE) -C src test_closed_form

test_closed_form_verbose: all
	$(MAKE) -C src test_closed_form_verbose

test_fast_tables: all
	$(MAKE) -C src test_fast_tables

test_fast_tables_methods: all
	$(MAKE) -C src test_fast_tables_methods

test_hamilton: all
	$(MAKE) -C src test_hamilton

# Utility targets
generate_fast_tables: build_dir
	$(MAKE) -C src generate_fast_tables

hamilton_metrics: build_dir
	$(MAKE) -C src hamilton_metrics

haverkort_metrics: build_dir
	$(MAKE) -C src haverkort_metrics

bounding_box_stats: build_dir
	$(MAKE) -C src bounding_box_stats

range_query_clustering: build_dir
	$(MAKE) -C src range_query_clustering

mismatch_example: build_dir
	$(MAKE) -C src mismatch_example

# Show compiler info
info:
	$(MAKE) -C src info

# Create Python virtual environment
venv: build_dir
	$(MAKE) -C src venv

# Paper snippet generation
snippets: all
	$(MAKE) -C src snippets

# Generate plots from discontinuities data
plots: all
	$(MAKE) -C src plots

# Clean all build artifacts
clean:
	$(MAKE) -C src clean
	rm -rf $(BUILD_DIR)
