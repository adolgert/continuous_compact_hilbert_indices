# Makefile for anisotropic_hilbert C library

CC = gcc
CXX = g++
CFLAGS = -O3 -march=native -fPIC -Wall -Wextra -std=c11
CFLAGS += -fstrict-aliasing -Wstrict-aliasing=2
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra
LDFLAGS = -shared

# Default build directory when invoked directly
BUILD_DIR ?= ../build

# Platform-specific shared library extension
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
    LIBEXT = .dylib
    LDFLAGS += -dynamiclib
else
    LIBEXT = .so
endif

# Lean toolchain paths (for Lean-enabled builds)
LEAN_HOME ?= $(HOME)/.elan/toolchains/leanprover--lean4---v4.26.0
LEAN_DIR = ../lean
LEAN_LIB = $(LEAN_HOME)/lib/lean
PROJECT_LIB = $(LEAN_DIR)/.lake/build/lib/lean

TARGET = $(BUILD_DIR)/libanisotropic_hilbert$(LIBEXT)
SRC = anisotropic_hilbert.c
OBJ = $(BUILD_DIR)/anisotropic_hilbert.o

.PHONY: all clean debug test quicktest snippets venv plots info haverkort_distribution count_hilbert_paths count-paths-csv

all: $(TARGET) \
	$(BUILD_DIR)/test_hilbert_affine \
	$(BUILD_DIR)/test_hilbert_general \
	$(BUILD_DIR)/generate_gray_test \
	$(BUILD_DIR)/test_closed_form_brgc \
	$(BUILD_DIR)/test_fast_tables_verify \
	$(BUILD_DIR)/test_fast_tables_methods_exec \
	$(BUILD_DIR)/test_hamilton \
	$(BUILD_DIR)/generate_fast_tables \
	$(BUILD_DIR)/hamilton_metrics \
	$(BUILD_DIR)/haverkort_metrics \
	$(BUILD_DIR)/haverkort_distribution \
	$(BUILD_DIR)/bounding_box_stats \
	$(BUILD_DIR)/range_query_clustering \
	$(BUILD_DIR)/mismatch_example \
	$(BUILD_DIR)/count_hilbert_paths \
	$(BUILD_DIR)/hilbert_tables.h5

$(TARGET): $(SRC)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $<

# Debug build
debug: CFLAGS = -g -O0 -fPIC -Wall -Wextra -std=c11 -fsanitize=address,undefined
debug: LDFLAGS += -fsanitize=address,undefined
debug: $(TARGET)

TEST_STAMP = $(BUILD_DIR)/.tests_passed

# Run C/C++ tests and write a stamp file on success
test: $(TEST_STAMP)

$(TEST_STAMP): $(BUILD_DIR)/test_hilbert_affine \
	$(BUILD_DIR)/test_hilbert_general \
	$(BUILD_DIR)/test_neighbor \
	$(BUILD_DIR)/generate_gray_test \
	$(BUILD_DIR)/test_closed_form_brgc \
	$(BUILD_DIR)/test_fast_tables_verify \
	$(BUILD_DIR)/test_fast_tables_methods_exec \
	$(BUILD_DIR)/test_hamilton \
	$(BUILD_DIR)/hilbert_tables.h5
	@set -e; \
	$(BUILD_DIR)/test_hilbert_affine; \
	$(BUILD_DIR)/test_neighbor; \
	cd $(BUILD_DIR) && ./test_hilbert_general; \
	$(BUILD_DIR)/generate_gray_test; \
	$(BUILD_DIR)/test_closed_form_brgc; \
	$(BUILD_DIR)/generate_fast_tables --output $(BUILD_DIR)/test_fast.h5; \
	$(BUILD_DIR)/test_fast_tables_verify $(BUILD_DIR)/test_fast.h5 brgc 0; \
	$(BUILD_DIR)/test_fast_tables_methods_exec $(BUILD_DIR)/test_fast.h5; \
	rm -f $(BUILD_DIR)/test_fast.h5; \
	$(BUILD_DIR)/test_hamilton; \
	touch $@

# Quick sanity test
quicktest: $(BUILD_DIR)/test_hilbert_affine
	$(BUILD_DIR)/test_hilbert_affine

clean:
	rm -rf $(BUILD_DIR)

# Build and run the hilbert_affine C++ test harness.
# Compile C file separately to preserve C linkage, then link with C++.
$(BUILD_DIR)/hilbert_affine.o: hilbert_affine.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD_DIR)/test_hilbert_affine: test_hilbert_affine.cpp $(BUILD_DIR)/hilbert_affine.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_affine: $(BUILD_DIR)/test_hilbert_affine
	$(BUILD_DIR)/test_hilbert_affine

test_affine_verbose: $(BUILD_DIR)/test_hilbert_affine
	$(BUILD_DIR)/test_hilbert_affine -v

# Build and run the neighbor index test
$(BUILD_DIR)/test_neighbor: test_neighbor.c $(BUILD_DIR)/hilbert_affine.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -o $@ $^

test_neighbor: $(BUILD_DIR)/test_neighbor
	$(BUILD_DIR)/test_neighbor

# Build and run the hilbert_general test harness.
# This tests the table-based implementation using HDF5 tables.
$(BUILD_DIR)/setup_hilbert.o: setup_hilbert.c setup_hilbert.h tables_hdf5.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -c -o $@ $<

$(BUILD_DIR)/test_hilbert_general: test_hilbert_general.c hilbert_general.c setup_hilbert.h $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ test_hilbert_general.c $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS)

# Generate HDF5 tables file (default settings)
$(BUILD_DIR)/hilbert_tables.h5: $(BUILD_DIR)/generate_fast_tables
	$(BUILD_DIR)/generate_fast_tables --output $(BUILD_DIR)/hilbert_tables.h5 --seed 12345

test_general: $(BUILD_DIR)/test_hilbert_general $(BUILD_DIR)/hilbert_tables.h5
	cd $(BUILD_DIR) && ./test_hilbert_general

test_general_verbose: $(BUILD_DIR)/test_hilbert_general $(BUILD_DIR)/hilbert_tables.h5
	cd $(BUILD_DIR) && ./test_hilbert_general -v

# Build the mismatch walk example for LaTeX table generation
$(BUILD_DIR)/mismatch_example: mismatch_example.cpp $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(HDF5_CFLAGS) -o $@ mismatch_example.cpp $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS)

mismatch_example: $(BUILD_DIR)/mismatch_example

# Build and run the Gray code generator tests
$(BUILD_DIR)/generate_gray.o: generate_gray.cpp generate_gray.h
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c -o $@ generate_gray.cpp

$(BUILD_DIR)/generate_gray_test: generate_gray_test.cpp $(BUILD_DIR)/generate_gray.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_gray: $(BUILD_DIR)/generate_gray_test
	$(BUILD_DIR)/generate_gray_test

test_gray_verbose: $(BUILD_DIR)/generate_gray_test
	$(BUILD_DIR)/generate_gray_test -v

# Benchmark Gray code generation algorithms
$(BUILD_DIR)/benchmark_gray: benchmark_gray.cpp $(BUILD_DIR)/generate_gray.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -O3 -o $@ $^

benchmark_gray: $(BUILD_DIR)/benchmark_gray

# ---------------------------------------------------------------------------
# HDF5 table storage
# ---------------------------------------------------------------------------

# HDF5 flags - try pkg-config first, fall back to common paths
HDF5_CFLAGS := $(shell pkg-config --cflags hdf5 2>/dev/null || echo "-I/usr/include/hdf5/serial")
HDF5_LIBS := $(shell pkg-config --libs hdf5 2>/dev/null || echo "-lhdf5")

$(BUILD_DIR)/tables_hdf5.o: tables_hdf5.c tables_hdf5.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -c -o $@ $<

# Closed-form BRGC module
$(BUILD_DIR)/closed_form_brgc.o: closed_form_brgc.cpp closed_form_brgc.h
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c -o $@ closed_form_brgc.cpp

# Fast table generator (GF(2)^k DP algorithm, HDF5 output)
$(BUILD_DIR)/generate_fast_tables: generate_fast_tables.cpp $(BUILD_DIR)/generate_gray.o $(BUILD_DIR)/tables_hdf5.o $(BUILD_DIR)/closed_form_brgc.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(HDF5_CFLAGS) -o $@ $^ $(HDF5_LIBS)

generate_fast_tables: $(BUILD_DIR)/generate_fast_tables

# Test closed-form BRGC functions
$(BUILD_DIR)/test_closed_form_brgc: test_closed_form_brgc.cpp $(BUILD_DIR)/closed_form_brgc.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_closed_form: $(BUILD_DIR)/test_closed_form_brgc
	$(BUILD_DIR)/test_closed_form_brgc

test_closed_form_verbose: $(BUILD_DIR)/test_closed_form_brgc
	$(BUILD_DIR)/test_closed_form_brgc -v

# Test target for generate_fast_tables
test_fast_tables: $(BUILD_DIR)/generate_fast_tables $(BUILD_DIR)/test_fast_tables_verify
	$(BUILD_DIR)/generate_fast_tables --output $(BUILD_DIR)/test_fast.h5
	$(BUILD_DIR)/test_fast_tables_verify $(BUILD_DIR)/test_fast.h5 brgc 0
	rm -f $(BUILD_DIR)/test_fast.h5
	@echo "All generate_fast_tables tests passed."

$(BUILD_DIR)/test_fast_tables_verify: test_fast_tables_verify.c $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ $^ $(HDF5_LIBS)

# Integration test: validate method attributes and exact values
test_fast_tables_methods: $(BUILD_DIR)/generate_fast_tables $(BUILD_DIR)/test_fast_tables_methods_exec
	$(BUILD_DIR)/generate_fast_tables --output $(BUILD_DIR)/test_fast.h5
	$(BUILD_DIR)/test_fast_tables_methods_exec $(BUILD_DIR)/test_fast.h5
	rm -f $(BUILD_DIR)/test_fast.h5
	@echo "All generate_fast_tables method/value checks passed."

$(BUILD_DIR)/test_fast_tables_methods_exec: test_fast_tables_methods.cpp $(BUILD_DIR)/tables_hdf5.o $(BUILD_DIR)/closed_form_brgc.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(HDF5_CFLAGS) -o $@ $^ $(HDF5_LIBS)

# ---------------------------------------------------------------------------
# Hamilton's Compact Hilbert Index (with bug) - for metrics comparison
# ---------------------------------------------------------------------------

$(BUILD_DIR)/hamilton.o: hamilton.c hamilton.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD_DIR)/test_hamilton: test_hamilton.cpp hamilton.c hamilton.h
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -o $@ test_hamilton.cpp

test_hamilton: $(BUILD_DIR)/test_hamilton

$(BUILD_DIR)/hamilton_metrics: hamilton_metrics.c hamilton.c hamilton.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -o $@ hamilton_metrics.c -lm

hamilton_metrics: $(BUILD_DIR)/hamilton_metrics

$(BUILD_DIR)/hilbert_general.o: hilbert_general.c setup_hilbert.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -c -o $@ $<

$(BUILD_DIR)/haverkort_metrics: haverkort_metrics.c haverkort_metrics.h $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ haverkort_metrics.c $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS) -lm

haverkort_metrics: $(BUILD_DIR)/haverkort_metrics

$(BUILD_DIR)/haverkort_distribution: haverkort_distribution.c $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ haverkort_distribution.c $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS) -lm

haverkort_distribution: $(BUILD_DIR)/haverkort_distribution

$(BUILD_DIR)/locality_distribution.csv: $(BUILD_DIR)/haverkort_distribution $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating locality distribution CSV..."
	cd $(BUILD_DIR) && ./haverkort_distribution --output locality_distribution.csv --hdf5 hilbert_tables.h5

locality-distribution-csv: $(BUILD_DIR)/locality_distribution.csv

$(BUILD_DIR)/bounding_box_stats: bounding_box_stats.c $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ bounding_box_stats.c $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS) -lm

bounding_box_stats: $(BUILD_DIR)/bounding_box_stats

$(BUILD_DIR)/range_query_clustering: range_query_clustering.c $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(HDF5_CFLAGS) -o $@ range_query_clustering.c $(BUILD_DIR)/hamilton.o $(BUILD_DIR)/hilbert_general.o $(BUILD_DIR)/setup_hilbert.o $(BUILD_DIR)/tables_hdf5.o $(HDF5_LIBS) -lm

range_query_clustering: $(BUILD_DIR)/range_query_clustering

$(BUILD_DIR)/count_hilbert_paths: count_hilbert_paths.cpp $(BUILD_DIR)/tables_hdf5.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(HDF5_CFLAGS) -o $@ $^ $(HDF5_LIBS)

count_hilbert_paths: $(BUILD_DIR)/count_hilbert_paths

$(BUILD_DIR)/count_paths.csv: $(BUILD_DIR)/count_hilbert_paths $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating path counts CSV..."
	cd $(BUILD_DIR) && ./count_hilbert_paths --output count_paths.csv --hdf5 hilbert_tables.h5

count-paths-csv: $(BUILD_DIR)/count_paths.csv

# Show compiler info
info:
	@echo "CC: $(CC)"
	@echo "CXX: $(CXX)"
	@echo "CFLAGS: $(CFLAGS)"
	@echo "CXXFLAGS: $(CXXFLAGS)"
	@echo "Target: $(TARGET)"
	@$(CC) --version | head -1

# ---------------------------------------------------------------------------
# Lean-enabled builds
# ---------------------------------------------------------------------------

# Find AnisoHilbert dylibs (macOS) or .so files (Linux)
ifeq ($(UNAME_S),Darwin)
    ANISO_DYLIBS = $(wildcard $(PROJECT_LIB)/AnisoHilbert*.dylib)
    RPATH_FLAGS = -Wl,-rpath,$(LEAN_LIB) -Wl,-rpath,$(PROJECT_LIB)
else
    ANISO_DYLIBS = $(wildcard $(PROJECT_LIB)/AnisoHilbert*.so)
    RPATH_FLAGS = -Wl,-rpath,$(LEAN_LIB) -Wl,-rpath,$(PROJECT_LIB)
endif

# Compile FFI wrapper
$(BUILD_DIR)/hilbert_ffi.o: $(LEAN_DIR)/ffi/hilbert_ffi.c
	@mkdir -p $(dir $@)
	$(CC) -c -I$(LEAN_HOME)/include -I$(LEAN_DIR)/ffi -fPIC -O2 -o $@ $<

# Build test harness with Lean support
$(BUILD_DIR)/test_hilbert_affine_lean: test_hilbert_affine.cpp $(BUILD_DIR)/hilbert_affine.o $(BUILD_DIR)/hilbert_ffi.o
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -DWITH_LEAN -I$(LEAN_DIR)/ffi \
	    -o $@ $^ \
	    -L$(LEAN_LIB) -L$(PROJECT_LIB) \
	    -lleanshared $(ANISO_DYLIBS) \
	    $(RPATH_FLAGS)

# Run Lean implementation tests
test_affine_lean: $(BUILD_DIR)/test_hilbert_affine_lean
	$(BUILD_DIR)/test_hilbert_affine_lean --lean

# Run comparison between C and Lean implementations
test_compare: $(BUILD_DIR)/test_hilbert_affine_lean
	$(BUILD_DIR)/test_hilbert_affine_lean --compare

# Verbose comparison
test_compare_verbose: $(BUILD_DIR)/test_hilbert_affine_lean
	$(BUILD_DIR)/test_hilbert_affine_lean -v --compare

# ---------------------------------------------------------------------------
# Paper Snippet Generation
# ---------------------------------------------------------------------------

# Paths (absolute paths to avoid confusion)
SNIPPETS_DIR = $(CURDIR)/../paper/snippets
PAPER_FIGURES_DIR = $(CURDIR)/../paper/figures
RESULTS_ACTUAL_DIR = $(CURDIR)/../results/actual
RESULTS_EXPECTED_DIR = $(CURDIR)/../results/expected
VENV = $(BUILD_DIR)/.venv
UV = uv

# When USE_SYSTEM_PYTHON is set (e.g. inside the Docker container, where
# requirements.txt has already been installed system-wide), skip the uv-managed
# venv and run the snippet/plot scripts with the system python3 directly.
# Otherwise create and use a uv venv under $(VENV) for hermetic dev builds.
ifdef USE_SYSTEM_PYTHON
PYTHON = python3
PYTHON_DEP =
else
PYTHON = $(VENV)/bin/python3
PYTHON_DEP = $(VENV)/bin/python3
endif

# Python scripts
PYTHON_SCRIPTS = bounding_box_stats_format.py range_query_format.py discontinuities.py haverkort_format.py count_hilbert_paths.py haverkort_distribution.py compare_results.py
PYTHON_BUILD_SCRIPTS = $(addprefix $(BUILD_DIR)/,$(PYTHON_SCRIPTS))

# CSV output files
HAMILTON_CSV = $(BUILD_DIR)/hamilton_discontinuities.csv
BBOX_CSV = $(BUILD_DIR)/bounding_box_stats_results.csv
RANGE_QUERY_CSV = $(BUILD_DIR)/range_query_clustering_results.csv
HAVERKORT_CSV = $(BUILD_DIR)/haverkort_metrics_results.csv
COUNT_PATHS_CSV = $(BUILD_DIR)/count_paths.csv
HAVERKORT_DIST_CSV = $(BUILD_DIR)/haverkort_distribution_larger.csv
HAVERKORT_DIST_PLOT = $(PAPER_FIGURES_DIR)/haverkort_distribution.pdf

# LaTeX snippet files
MISMATCH_SNIPPET = $(SNIPPETS_DIR)/mismatch_table.tex
BBOX_SNIPPET = $(SNIPPETS_DIR)/table4_bbox_stats.tex
RANGE_QUERY_SNIPPET = $(SNIPPETS_DIR)/table5_range_query.tex
HAVERKORT_SNIPPET = $(SNIPPETS_DIR)/haverkort.tex
PLOTS_STAMP = $(PAPER_FIGURES_DIR)/.plots_done
PATH_COUNTS_PLOT = $(PAPER_FIGURES_DIR)/path_counts.pdf

.PHONY: snippets venv copy-python-scripts hamilton-csv bbox-csv range-query-csv haverkort-csv verify update-expected

# Create virtual environment with uv
$(VENV)/bin/python3: ../requirements.txt
	@echo "Creating Python virtual environment with uv..."
	@mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && $(UV) venv .venv
	@echo "Installing Python dependencies..."
	cd $(BUILD_DIR) && $(UV) pip install -r ../requirements.txt
	@touch $(VENV)/bin/python3

venv: $(VENV)/bin/python3

# Copy Python scripts to build directory (from local src/)
$(BUILD_DIR)/%.py: %.py
	@mkdir -p $(BUILD_DIR)
	cp $< $@

copy-python-scripts: $(PYTHON_BUILD_SCRIPTS)

# Generate CSV files from C programs
$(HAMILTON_CSV): $(BUILD_DIR)/hamilton_metrics
	@echo "Generating Hamilton discontinuities CSV..."
	@mkdir -p $(dir $@)
	$(BUILD_DIR)/hamilton_metrics > $@

hamilton-csv: $(HAMILTON_CSV)

$(BBOX_CSV): $(BUILD_DIR)/bounding_box_stats $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating bounding box statistics CSV..."
	@mkdir -p $(dir $@)
	cd $(BUILD_DIR) && ./bounding_box_stats --output bounding_box_stats_results.csv --hdf5 hilbert_tables.h5

bbox-csv: $(BBOX_CSV)

$(RANGE_QUERY_CSV): $(BUILD_DIR)/range_query_clustering $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating range query clustering CSV..."
	@mkdir -p $(dir $@)
	cd $(BUILD_DIR) && ./range_query_clustering --output range_query_clustering_results.csv --hdf5 hilbert_tables.h5

range-query-csv: $(RANGE_QUERY_CSV)

$(HAVERKORT_CSV): $(BUILD_DIR)/haverkort_metrics $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating Haverkort metrics CSV..."
	@mkdir -p $(dir $@)
	cd $(BUILD_DIR) && ./haverkort_metrics --output haverkort_metrics_results.csv --hdf5 hilbert_tables.h5

haverkort-csv: $(HAVERKORT_CSV)

# Generate LaTeX snippets from CSV files (also writes JSON to results/actual/)
$(MISMATCH_SNIPPET): $(BUILD_DIR)/mismatch_example $(BUILD_DIR)/hilbert_tables.h5 $(TEST_STAMP)
	@echo "Generating mismatch table snippet..."
	@mkdir -p $(SNIPPETS_DIR) $(RESULTS_ACTUAL_DIR)
	cd $(BUILD_DIR) && ./mismatch_example \
		--json $(RESULTS_ACTUAL_DIR)/mismatch_table.json \
		> $@

$(BBOX_SNIPPET): $(BBOX_CSV) $(BUILD_DIR)/bounding_box_stats_format.py $(PYTHON_DEP) $(TEST_STAMP)
	@echo "Generating bounding box stats table snippet..."
	@mkdir -p $(SNIPPETS_DIR) $(RESULTS_ACTUAL_DIR)
	cd $(BUILD_DIR) && $(PYTHON) bounding_box_stats_format.py bounding_box_stats_results.csv \
		--json-output $(RESULTS_ACTUAL_DIR)/bbox_stats.json \
		> $@

$(RANGE_QUERY_SNIPPET): $(RANGE_QUERY_CSV) $(BUILD_DIR)/range_query_format.py $(PYTHON_DEP) $(TEST_STAMP)
	@echo "Generating range query clustering table snippet..."
	@mkdir -p $(SNIPPETS_DIR) $(RESULTS_ACTUAL_DIR)
	cd $(BUILD_DIR) && $(PYTHON) range_query_format.py range_query_clustering_results.csv \
		--json-output $(RESULTS_ACTUAL_DIR)/range_query.json \
		> $@

$(HAVERKORT_SNIPPET): $(HAVERKORT_CSV) $(BUILD_DIR)/haverkort_format.py $(PYTHON_DEP) $(TEST_STAMP)
	@echo "Generating Haverkort metrics table snippet..."
	@mkdir -p $(SNIPPETS_DIR) $(RESULTS_ACTUAL_DIR)
	cd $(BUILD_DIR) && $(PYTHON) haverkort_format.py haverkort_metrics_results.csv \
		--json-output $(RESULTS_ACTUAL_DIR)/haverkort_metrics.json \
		> $@

# Generate all snippets (also produces results/actual/*.json)
snippets: $(TEST_STAMP) $(MISMATCH_SNIPPET) $(BBOX_SNIPPET) $(RANGE_QUERY_SNIPPET) $(HAVERKORT_SNIPPET)
	@echo "All paper snippets generated successfully!"

# Compare results/actual/ against results/expected/ with tolerance
verify: snippets $(BUILD_DIR)/compare_results.py $(PYTHON_DEP)
	@echo "Verifying results against expected reference..."
	cd $(BUILD_DIR) && $(PYTHON) compare_results.py \
		$(RESULTS_EXPECTED_DIR) $(RESULTS_ACTUAL_DIR)

# Copy results/actual/ → results/expected/ to establish a new baseline
update-expected: snippets
	@echo "Updating expected results from actual..."
	@mkdir -p $(RESULTS_EXPECTED_DIR)
	cp $(RESULTS_ACTUAL_DIR)/*.json $(RESULTS_EXPECTED_DIR)/
	@echo "Expected results updated. Remember to commit results/expected/."

# Generate plots from Hamilton discontinuities
$(PLOTS_STAMP): $(HAMILTON_CSV) $(BUILD_DIR)/discontinuities.py $(PYTHON_DEP) $(TEST_STAMP)
	@echo "Generating discontinuity plots..."
	cd $(BUILD_DIR) && $(PYTHON) discontinuities.py --all-plots
	@echo "Moving plots to paper/figures..."
	@mkdir -p $(PAPER_FIGURES_DIR)
	mv $(BUILD_DIR)/*.pdf $(BUILD_DIR)/*.png $(PAPER_FIGURES_DIR)/ 2>/dev/null || true
	@touch $@

# Generate path counts plot
$(PATH_COUNTS_PLOT): $(COUNT_PATHS_CSV) $(BUILD_DIR)/count_hilbert_paths.py $(PYTHON_DEP)
	@echo "Generating path counts plot..."
	@mkdir -p $(PAPER_FIGURES_DIR)
	cd $(BUILD_DIR) && $(PYTHON) count_hilbert_paths.py --input count_paths.csv --output $(PAPER_FIGURES_DIR)/path_counts

# Generate haverkort distribution CSV (takes a long time to run)
$(HAVERKORT_DIST_CSV): $(BUILD_DIR)/haverkort_distribution $(BUILD_DIR)/hilbert_tables.h5
	@echo "Generating haverkort distribution CSV (this takes a long time)..."
	cd $(BUILD_DIR) && ./haverkort_distribution --hdf5 hilbert_tables.h5 --samples 1000 > haverkort_distribution_larger.csv

haverkort-distribution-csv: $(HAVERKORT_DIST_CSV)

# Generate haverkort distribution plot
$(HAVERKORT_DIST_PLOT): $(HAVERKORT_DIST_CSV) $(BUILD_DIR)/haverkort_distribution.py $(PYTHON_DEP)
	@echo "Generating haverkort distribution plot..."
	@mkdir -p $(PAPER_FIGURES_DIR)
	cd $(BUILD_DIR) && $(PYTHON) haverkort_distribution.py --input haverkort_distribution_larger.csv --output $(PAPER_FIGURES_DIR)/haverkort_distribution

plots: $(PLOTS_STAMP) $(PATH_COUNTS_PLOT) $(HAVERKORT_DIST_PLOT)
