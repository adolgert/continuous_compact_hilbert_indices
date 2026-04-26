# Root Makefile for Continuous Compact Hilbert Indices
# Delegates build commands to src/Makefile with BUILD_DIR set

# Export BUILD_DIR for use by src/Makefile
export BUILD_DIR := $(CURDIR)/build
BUILD_DIR_STAMP := $(BUILD_DIR)/.dir

.PHONY: all clean test quicktest debug snippets plots venv verify update-expected

# Ensure build directory exists
$(BUILD_DIR_STAMP):
	@mkdir -p $(BUILD_DIR)
	@touch $@

# Default target
all: $(BUILD_DIR_STAMP)
	$(MAKE) -C src all

# Debug build
debug: $(BUILD_DIR_STAMP)
	$(MAKE) -C src debug

# Run test suite (writes a stamp file in build/)
test: $(BUILD_DIR_STAMP)
	$(MAKE) -C src test

quicktest: $(BUILD_DIR_STAMP)
	$(MAKE) -C src quicktest

# Paper snippet generation
snippets: $(BUILD_DIR_STAMP)
	$(MAKE) -C src snippets

# Generate plots from discontinuities data
plots: $(BUILD_DIR_STAMP)
	$(MAKE) -C src plots

# Create Python virtual environment
venv: $(BUILD_DIR_STAMP)
	$(MAKE) -C src venv

# Verify results match expected reference values (for ACM reproducibility)
verify: $(BUILD_DIR_STAMP)
	$(MAKE) -C src verify

# Copy actual results to expected/ to establish a new baseline
update-expected: $(BUILD_DIR_STAMP)
	$(MAKE) -C src update-expected

# Clean all build artifacts
clean:
	$(MAKE) -C src clean
	rm -rf $(BUILD_DIR)

# Forward any other target to src/Makefile
%: $(BUILD_DIR_STAMP)
	$(MAKE) -C src $@
