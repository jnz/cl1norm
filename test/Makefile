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
# Useful overrides: CC, CFLAGS, CXX, CXXFLAGS, EIGEN_DIR,
#                   GCOVR_EXTRA (coverage thresholds)
#
# The solver core (src/cl1norm.c) is C99 and is compiled with the C compiler,
# the tests and the Eigen wrapper with the C++ compiler, and the two are
# linked together -- exactly how a C++ project would consume the library.
#
# The Makefile needs a POSIX shell (on Windows: Git Bash / MSYS2), gcc/g++
# and, for the coverage report, gcov and gcovr (pip install gcovr).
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

# Pick the C compiler that matches CXX unless CC was set explicitly: make's
# built-in default `cc` is not available everywhere (e.g. MSYS2/MinGW), and
# mixing gcc objects into a clang++ link would hide clang's C warnings.
ifeq ($(origin CC),default)
  ifneq (,$(findstring clang,$(CXX)))
    CC := $(subst clang++,clang,$(CXX))
  else
    CC := gcc
  endif
endif
# gcovr is a python tool and is not always on PATH (pip --user installs),
# so fall back to running it as a module
GCOVR ?= $(shell command -v gcovr >/dev/null 2>&1 && echo gcovr || echo python -m gcovr)

ifeq ($(OS),Windows_NT)
EXE := .exe
else
EXE :=
endif

TEST_SRC := test_main.cpp test_c_interface.cpp test_solve_interface.cpp test_eigen_interface.cpp test_differential.cpp reference/cl1_reference_impl.cpp
CORE_SRC := $(SRC_DIR)/cl1norm.c
EIGEN_SRC := $(SRC_DIR)/cl1norm_eigen.cpp
MEX_SRC  := $(SRC_DIR)/cl1norm_mex.c
CXX_SRC  := $(TEST_SRC) $(EIGEN_SRC)

CORE_DEPS := $(CORE_SRC) $(SRC_DIR)/cl1norm_impl.inc $(SRC_DIR)/cl1norm.h
TEST_DEPS := $(CXX_SRC) test_framework.h l1_reference.h cl1_typed.h \
             reference/cl1_reference.h $(SRC_DIR)/cl1norm.h $(SRC_DIR)/cl1norm_eigen.h

# -isystem keeps the (very noisy) Eigen headers out of the warning output.
# EIGEN_MPL2_ONLY makes the build fail if anything ever pulls in one of the
# few LGPL licensed Eigen headers (none are part of the vendored subset).
CPPFLAGS := -I. -I$(SRC_DIR) -isystem $(EIGEN_DIR) -DEIGEN_MPL2_ONLY
CXXFLAGS ?= -std=c++11 -O0 -g -Wall -Wextra
# the core must stay plain C99: -pedantic turns any C++ism or extension into
# a diagnostic, and ccheck below promotes them to errors
CFLAGS   ?= -std=c99 -O0 -g -Wall -Wextra -pedantic

COV_CXXFLAGS := --coverage -fprofile-update=single
COV_LDFLAGS  := --coverage

TEST_BIN     := $(BUILD_DIR)/cl1norm_test$(EXE)
COV_BIN      := $(BUILD_DIR)/cov/cl1norm_test_cov$(EXE)
SAN_BIN      := $(BUILD_DIR)/san/cl1norm_test_san$(EXE)
SMOKE_BIN    := $(BUILD_DIR)/c_smoke$(EXE)

EIGEN_STAMP := $(EIGEN_DIR)/Eigen/Core

# modules kept in the vendored subset (see third_party/README.md)
EIGEN_MODULES := Cholesky Core Householder Jacobi LU QR
EIGEN_SRCDIRS := Cholesky Core Householder Jacobi LU QR misc plugins

# only the library is reported (core, kernel and Eigen wrapper), not the test
# code or Eigen itself
GCOVR_FLAGS := --root .. --filter '.*src/cl1norm[^/]*$$' \
               --gcov-executable "$(GCOV)" $(BUILD_DIR)/cov

.PHONY: all test test-dacc ccheck mexcheck coverage coverage-gcov sanitize update-eigen clean help

all: test

help:
	@echo "targets: test, test-dacc, ccheck, mexcheck, coverage, coverage-gcov, sanitize, update-eigen, clean"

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

test: ccheck mexcheck $(TEST_BIN) test-dacc
	@echo
	@sh ./run_tests.sh $(TEST_BIN) $(BUILD_DIR)/test.log

$(BUILD_DIR)/cl1norm.o: $(CORE_DEPS)
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) -I$(SRC_DIR) -c -o $@ $(CORE_SRC)

$(TEST_BIN): $(BUILD_DIR)/cl1norm.o $(TEST_DEPS) | $(EIGEN_STAMP)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(CXX_SRC) $(BUILD_DIR)/cl1norm.o

# ---------------------------------------------------------------------------
# the opt-out configuration CL1_FLOAT_DOUBLE_ACCUMULATOR
#
# Changes the float solver, so the whole suite runs a second time with it.
# Core and tests get the define: test_differential.cpp picks the oracle that
# matches. Only the summary line is shown, the full log is in the build dir.
# ---------------------------------------------------------------------------

DACC_DIR := $(BUILD_DIR)/dacc
DACC_BIN := $(DACC_DIR)/cl1norm_test_dacc$(EXE)

test-dacc: $(DACC_BIN)
	@echo "--- test suite with -DCL1_FLOAT_DOUBLE_ACCUMULATOR ---"
	@sh ./run_tests.sh $(DACC_BIN) $(DACC_DIR)/test.log > $(DACC_DIR)/run.log 2>&1 \
	    || { cat $(DACC_DIR)/run.log; exit 1; }
	@tail -n 1 $(DACC_DIR)/run.log

$(DACC_DIR)/cl1norm.o: $(CORE_DEPS)
	@mkdir -p $(DACC_DIR)
	$(CC) $(CFLAGS) -DCL1_FLOAT_DOUBLE_ACCUMULATOR -I$(SRC_DIR) -c -o $@ $(CORE_SRC)

$(DACC_BIN): $(DACC_DIR)/cl1norm.o $(TEST_DEPS) | $(EIGEN_STAMP)
	$(CXX) $(CXXFLAGS) -DCL1_FLOAT_DOUBLE_ACCUMULATOR $(CPPFLAGS) \
	       -o $@ $(CXX_SRC) $(DACC_DIR)/cl1norm.o

# ---------------------------------------------------------------------------
# plain C build path
#
# The C++ test binary cannot tell whether the core still builds as C on its
# own. This compiles cl1norm.c with warnings as errors in every configuration
# a user can select (NDEBUG, CL1_NO_FLOAT, CL1_NO_DOUBLE,
# CL1_FLOAT_DOUBLE_ACCUMULATOR), then builds and
# runs c_smoke.c with the C compiler alone: no C++ runtime, no heap.
# ---------------------------------------------------------------------------

CCHECK_FLAGS := $(CFLAGS) -Werror -fsyntax-only -I$(SRC_DIR)

ccheck: $(SMOKE_BIN)
	@echo "--- checking the plain C99 build of the core ---"
	@$(CC) $(CCHECK_FLAGS) $(CORE_SRC)
	@$(CC) $(CCHECK_FLAGS) -DNDEBUG $(CORE_SRC)
	@$(CC) $(CCHECK_FLAGS) -DCL1_NO_FLOAT $(CORE_SRC)
	@$(CC) $(CCHECK_FLAGS) -DCL1_NO_DOUBLE -DNDEBUG $(CORE_SRC)
	@$(CC) $(CCHECK_FLAGS) -DCL1_NO_DOUBLE -DCL1_FLOAT_DOUBLE_ACCUMULATOR $(CORE_SRC)
	@$(SMOKE_BIN)

$(SMOKE_BIN): c_smoke.c $(CORE_DEPS)
	@mkdir -p $(BUILD_DIR)
	@$(CC) $(CFLAGS) -Werror -I$(SRC_DIR) -o $@ c_smoke.c $(CORE_SRC) -lm

# ---------------------------------------------------------------------------
# MATLAB mex glue
#
# src/cl1norm_mex.c is never part of the normal test build, so a change to
# the C interface can break it without anything noticing until someone runs
# `mex` in MATLAB. mexstub/mex.h declares just enough of the MEX API to type
# check it here, with no MATLAB installed.
#
# Both configurations are checked: mex -O defines NDEBUG.
# ---------------------------------------------------------------------------

MEXFLAGS := -Werror -fsyntax-only -DMATLAB_MEX_FILE -Imexstub -I$(SRC_DIR)

mexcheck:
	@echo "--- type checking the MATLAB mex glue ---"
	@$(CC) $(CFLAGS) $(MEXFLAGS) $(MEX_SRC)
	@$(CC) $(CFLAGS) $(MEXFLAGS) -DNDEBUG $(MEX_SRC)
	@echo "mex glue compiles, with and without NDEBUG"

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

$(BUILD_DIR)/cov/cl1norm.o: $(CORE_DEPS)
	@mkdir -p $(BUILD_DIR)/cov
	$(CC) $(CFLAGS) $(COV_CXXFLAGS) -I$(SRC_DIR) -c -o $@ $(CORE_SRC)

$(COV_BIN): $(BUILD_DIR)/cov/cl1norm.o $(TEST_DEPS) | $(EIGEN_STAMP)
	$(CXX) $(CXXFLAGS) $(COV_CXXFLAGS) $(CPPFLAGS) \
	       -o $@ $(CXX_SRC) $(BUILD_DIR)/cov/cl1norm.o $(COV_LDFLAGS)

# fallback if gcovr is not available: plain gcov annotated source
coverage-gcov: $(COV_BIN)
	@rm -f $(BUILD_DIR)/cov/*.gcda
	@$(COV_BIN)
	@mkdir -p $(COV_DIR)
	@rm -f *.gcov
	$(GCOV) -b -c -o $(BUILD_DIR)/cov $(BUILD_DIR)/cov/cl1norm.gcda \
	        $(BUILD_DIR)/cov/*cl1norm_eigen.gcda
	@mv cl1norm*.gcov $(COV_DIR)/
	@rm -f *.gcov
	@echo "annotated source: $(COV_DIR)/cl1norm*.gcov"

# ---------------------------------------------------------------------------
# address / undefined behaviour sanitizers
#
# The most valuable extra check when restructuring the index arithmetic of the
# translated FORTRAN code. Needs libasan/libubsan, i.e. GCC or clang on Linux
# or macOS -- the MinGW toolchain on Windows does not ship them.
# ---------------------------------------------------------------------------

SAN_FLAGS := -fsanitize=address,undefined -fno-omit-frame-pointer

sanitize: $(SAN_BIN)
	@sh ./run_tests.sh $(SAN_BIN) $(BUILD_DIR)/san.log

$(BUILD_DIR)/san/cl1norm.o: $(CORE_DEPS)
	@mkdir -p $(BUILD_DIR)/san
	$(CC) $(CFLAGS) $(SAN_FLAGS) -I$(SRC_DIR) -c -o $@ $(CORE_SRC)

$(SAN_BIN): $(BUILD_DIR)/san/cl1norm.o $(TEST_DEPS) | $(EIGEN_STAMP)
	$(CXX) $(CXXFLAGS) $(SAN_FLAGS) $(CPPFLAGS) \
	       -o $@ $(CXX_SRC) $(BUILD_DIR)/san/cl1norm.o $(SAN_FLAGS)

clean:
	rm -rf $(BUILD_DIR) $(COV_DIR)
