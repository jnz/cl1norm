# ---------------------------------------------------------------------------
# cl1norm test suite
#
#   make            build and run the unit tests
#   make coverage   build with gcov instrumentation, run the tests and
#                   generate a code coverage report in coverage/
#   make update-eigen  refresh the vendored Eigen subset from upstream
#   make clean      remove all build and coverage artifacts
#
# A trimmed Eigen header subset is vendored in third_party/eigen, so the build
# works offline and needs no downloads. Point it somewhere else with
#   make EIGEN_DIR=/usr/include/eigen3
#
# Useful overrides: CXX, CXXFLAGS, EIGEN_DIR, GCOVR_EXTRA (coverage thresholds)
#
# The Makefile needs a POSIX shell (on Windows: Git Bash / MSYS2), g++ and,
# for the coverage report, gcov and gcovr (pip install gcovr).
# ---------------------------------------------------------------------------

SHELL := /bin/sh

SRC_DIR   := ../src
BUILD_DIR := build
COV_DIR   := coverage

EIGEN_VERSION := 3.4.0
EIGEN_DIR     ?= third_party/eigen
EIGEN_URL     := https://gitlab.com/libeigen/eigen/-/archive/$(EIGEN_VERSION)/eigen-$(EIGEN_VERSION).tar.gz

CXX   ?= g++
GCOV  ?= gcov
# gcovr is a python tool and is not always on PATH (pip --user installs),
# so fall back to running it as a module
GCOVR ?= $(shell command -v gcovr >/dev/null 2>&1 && echo gcovr || echo python -m gcovr)

ifeq ($(OS),Windows_NT)
EXE := .exe
else
EXE :=
endif

TEST_SRC := test_main.cpp test_c_interface.cpp test_eigen_interface.cpp test_differential.cpp reference/cl1_reference_impl.cpp
LIB_SRC  := $(SRC_DIR)/cl1norm.cpp
ALL_SRC  := $(TEST_SRC) $(LIB_SRC)

# -isystem keeps the (very noisy) Eigen headers out of the warning output.
# EIGEN_MPL2_ONLY makes the build fail if anything ever pulls in one of the
# few LGPL licensed Eigen headers (none are part of the vendored subset).
CPPFLAGS := -I. -I$(SRC_DIR) -isystem $(EIGEN_DIR) -DEIGEN_MPL2_ONLY
CXXFLAGS ?= -std=c++11 -O0 -g -Wall -Wextra

COV_CXXFLAGS := --coverage -fprofile-update=single
COV_LDFLAGS  := --coverage

TEST_BIN     := $(BUILD_DIR)/cl1norm_test$(EXE)
COV_BIN      := $(BUILD_DIR)/cov/cl1norm_test_cov$(EXE)

EIGEN_STAMP := $(EIGEN_DIR)/Eigen/Core

# modules kept in the vendored subset (see third_party/README.md)
EIGEN_MODULES := Cholesky Core Householder Jacobi LU QR
EIGEN_SRCDIRS := Cholesky Core Householder Jacobi LU QR misc plugins

# only the module under test is reported, not the test code or Eigen
GCOVR_FLAGS := --root .. --filter '.*src/cl1norm\.cpp$$' \
               --gcov-executable "$(GCOV)" $(BUILD_DIR)/cov

.PHONY: all test mexcheck coverage coverage-gcov sanitize update-eigen clean help

all: test

help:
	@echo "targets: test, mexcheck, coverage, coverage-gcov, sanitize, update-eigen, clean"

# ---------------------------------------------------------------------------
# Eigen
#
# The headers are vendored, so a normal build never touches the network. This
# only checks that they are actually there (it also catches a wrong EIGEN_DIR).
# ---------------------------------------------------------------------------

$(EIGEN_STAMP):
	@echo "Eigen headers not found: $(EIGEN_STAMP)" >&2
	@echo "The subset is vendored in third_party/eigen; if you moved it, build" >&2
	@echo "against your own copy with: make EIGEN_DIR=/usr/include/eigen3" >&2
	@false

# Refresh the vendored subset from upstream. Only this target needs the
# network, curl and tar; it is never run as part of a normal build.
update-eigen:
	@echo "--- downloading Eigen $(EIGEN_VERSION) ---"
	@mkdir -p third_party
	@curl -fsSL -o third_party/eigen.tar.gz "$(EIGEN_URL)"
	@rm -rf third_party/eigen-$(EIGEN_VERSION) third_party/eigen.new
	@tar xzf third_party/eigen.tar.gz -C third_party
	@rm -f third_party/eigen.tar.gz
	@echo "--- trimming to the modules cl1norm and the tests need ---"
	@mkdir -p third_party/eigen.new/Eigen/src
	@for m in $(EIGEN_MODULES); do 	    cp third_party/eigen-$(EIGEN_VERSION)/Eigen/$$m third_party/eigen.new/Eigen/$$m; 	 done
	@for d in $(EIGEN_SRCDIRS); do 	    cp -r third_party/eigen-$(EIGEN_VERSION)/Eigen/src/$$d third_party/eigen.new/Eigen/src/$$d; 	 done
	@cp third_party/eigen-$(EIGEN_VERSION)/COPYING.MPL2 	    third_party/eigen-$(EIGEN_VERSION)/COPYING.BSD 	    third_party/eigen-$(EIGEN_VERSION)/COPYING.README 	    third_party/eigen-$(EIGEN_VERSION)/signature_of_eigen3_matrix_library 	    third_party/eigen.new/
	@rm -rf third_party/eigen-$(EIGEN_VERSION) third_party/eigen
	@mv third_party/eigen.new third_party/eigen
	@echo "--- Eigen $(EIGEN_VERSION) subset installed in $(EIGEN_DIR) ---"
	@echo "run 'make' to verify that the subset is still complete"

# ---------------------------------------------------------------------------
# plain test build
# ---------------------------------------------------------------------------

test: mexcheck $(TEST_BIN)
	@echo
	@sh ./run_tests.sh $(TEST_BIN) $(BUILD_DIR)/test.log

# ---------------------------------------------------------------------------
# MATLAB mex glue
#
# The mexFunction() half of cl1norm.cpp sits behind #ifdef MATLAB_MEX_FILE and
# is never part of the normal test build, so a change to the internal cl1()
# signature can break it without anything noticing until someone runs `mex` in
# MATLAB. mexstub/mex.h declares just enough of the MEX API to type check that
# half here, with no MATLAB installed.
#
# Both configurations are checked: mex -O defines NDEBUG, which compiles the
# DBGCHECK() bounds check away and changes which parameters are still used.
# ---------------------------------------------------------------------------

MEXFLAGS := -fsyntax-only -DMATLAB_MEX_FILE -Imexstub -I$(SRC_DIR)

mexcheck:
	@echo "--- type checking the MATLAB mex glue ---"
	@$(CXX) $(CXXFLAGS) $(MEXFLAGS) $(LIB_SRC)
	@$(CXX) $(CXXFLAGS) $(MEXFLAGS) -DNDEBUG $(LIB_SRC)
	@echo "mex glue compiles, with and without NDEBUG"

$(TEST_BIN): $(ALL_SRC) test_framework.h l1_reference.h cl1_typed.h reference/cl1_reference.h $(SRC_DIR)/cl1norm.h | $(EIGEN_STAMP)
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(ALL_SRC)

# ---------------------------------------------------------------------------
# gcov instrumented build + coverage report
# ---------------------------------------------------------------------------

coverage: $(COV_BIN)
	@echo
	@rm -f $(BUILD_DIR)/cov/*.gcda
	@sh ./run_tests.sh $(COV_BIN) $(BUILD_DIR)/cov/test.log
	@echo
	@echo "--- generating coverage report ---"
	@mkdir -p $(COV_DIR)
	@$(GCOVR) $(GCOVR_FLAGS) \
	          --txt $(COV_DIR)/coverage.txt \
	          --html-details $(COV_DIR)/index.html \
	          --xml $(COV_DIR)/coverage.xml \
	          --print-summary
	@$(GCOVR) $(GCOVR_FLAGS) \
	          --txt-metric branch --txt $(COV_DIR)/coverage-branches.txt
	@echo
	@cat $(COV_DIR)/coverage.txt
	@# GCOVR_EXTRA is the hook for CI thresholds, e.g.
	@#   make coverage GCOVR_EXTRA="--fail-under-line 90 --fail-under-branch 80"
	@# it runs last so that every report is written even when it fails
	@test -z '$(GCOVR_EXTRA)' || $(GCOVR) $(GCOVR_FLAGS) $(GCOVR_EXTRA)
	@echo
	@echo "line coverage report:   $(COV_DIR)/coverage.txt"
	@echo "branch coverage report: $(COV_DIR)/coverage-branches.txt"
	@echo "HTML report:            $(COV_DIR)/index.html"

$(COV_BIN): $(ALL_SRC) test_framework.h l1_reference.h cl1_typed.h reference/cl1_reference.h $(SRC_DIR)/cl1norm.h | $(EIGEN_STAMP)
	@mkdir -p $(BUILD_DIR)/cov
	$(CXX) $(CXXFLAGS) $(COV_CXXFLAGS) $(CPPFLAGS) \
	       -o $@ $(ALL_SRC) $(COV_LDFLAGS)

# fallback if gcovr is not available: plain gcov annotated source
coverage-gcov: $(COV_BIN)
	@rm -f $(BUILD_DIR)/cov/*.gcda
	@$(COV_BIN)
	@mkdir -p $(COV_DIR)
	@rm -f *.gcov
	$(GCOV) -b -c -o $(BUILD_DIR)/cov $(BUILD_DIR)/cov/*cl1norm.gcda
	@mv cl1norm.cpp.gcov $(COV_DIR)/
	@rm -f *.gcov
	@echo "annotated source: $(COV_DIR)/cl1norm.cpp.gcov"

# ---------------------------------------------------------------------------
# address / undefined behaviour sanitizers
#
# The most valuable extra check when restructuring the index arithmetic of the
# translated FORTRAN code. Needs libasan/libubsan, i.e. GCC or clang on Linux
# or macOS -- the MinGW toolchain on Windows does not ship them.
# ---------------------------------------------------------------------------

SAN_FLAGS := -fsanitize=address,undefined -fno-omit-frame-pointer

sanitize: | $(EIGEN_STAMP)
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(SAN_FLAGS) $(CPPFLAGS) 	       -o $(BUILD_DIR)/cl1norm_test_san$(EXE) $(ALL_SRC) $(SAN_FLAGS)
	@sh ./run_tests.sh $(BUILD_DIR)/cl1norm_test_san$(EXE) $(BUILD_DIR)/san.log

clean:
	rm -rf $(BUILD_DIR) $(COV_DIR)
