# ---------------------------------------------------------------------------
# cl1norm examples (the same code as in the Examples section of readme.md)
#
#   make            build and run the C, the C++ (Eigen) and the L-infinity
#                   (linf.c) example
#   make check      also check that readme.md shows exactly these files and
#                   their output (needs python3)
#   make clean      remove the build directory
#
# The C++ example builds against the Eigen subset vendored for the tests.
# Point it somewhere else with  make EIGEN_DIR=/usr/include/eigen3
# (Eigen 5 needs CXXFLAGS='-std=c++14 -O2').
#
# The .py files are the Python examples (pip install cl1norm, or pip install
# . in the repository root), the .m files the MATLAB examples (cl1norm.mex*
# on the path). The CI checks them too: .github/workflows/tests.yml and
# mex.yml (check_example.m).
# ---------------------------------------------------------------------------

SHELL := /bin/sh

SRC_DIR   := ../src
BUILD_DIR := build
EIGEN_DIR ?= ../test/third_party/eigen

CXX    ?= g++
PYTHON ?= python3

# make's built-in default `cc` is not available everywhere (MSYS2/MinGW)
ifeq ($(origin CC),default)
  ifneq (,$(findstring clang,$(CXX)))
    CC := $(subst clang++,clang,$(CXX))
  else
    CC := gcc
  endif
endif

ifeq ($(OS),Windows_NT)
EXE := .exe
else
EXE :=
endif

CFLAGS   ?= -std=c99 -O2 -Wall -Wextra -pedantic
CXXFLAGS ?= -std=c++11 -O2 -Wall -Wextra

CORE_DEPS := $(SRC_DIR)/cl1norm.c $(SRC_DIR)/cl1norm_impl.inc $(SRC_DIR)/cl1norm.h

BIN_C     := $(BUILD_DIR)/example_c$(EXE)
BIN_EIGEN := $(BUILD_DIR)/example_eigen$(EXE)
BIN_LINF  := $(BUILD_DIR)/linf$(EXE)
LDLIBS    := -lm

.PHONY: all run check clean

all: run

run: $(BIN_C) $(BIN_EIGEN) $(BIN_LINF)
	./$(BIN_C)
	./$(BIN_EIGEN)
	./$(BIN_LINF)

check: $(BIN_C) $(BIN_EIGEN) $(BIN_LINF)
	$(PYTHON) check.py --run example.c=./$(BIN_C) \
	    --run example_eigen.cpp=./$(BIN_EIGEN) --run linf.c=./$(BIN_LINF)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/cl1norm.o: $(CORE_DEPS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $(SRC_DIR)/cl1norm.c -o $@

$(BIN_C): example.c $(CORE_DEPS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -I$(SRC_DIR) example.c $(SRC_DIR)/cl1norm.c -o $@ $(LDLIBS)

$(BIN_LINF): linf.c $(CORE_DEPS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -I$(SRC_DIR) linf.c $(SRC_DIR)/cl1norm.c -o $@ $(LDLIBS)

$(BIN_EIGEN): example_eigen.cpp $(SRC_DIR)/cl1norm_eigen.cpp $(SRC_DIR)/cl1norm_eigen.h \
              $(BUILD_DIR)/cl1norm.o | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SRC_DIR) -isystem $(EIGEN_DIR) -DEIGEN_MPL2_ONLY \
	    example_eigen.cpp $(SRC_DIR)/cl1norm_eigen.cpp $(BUILD_DIR)/cl1norm.o -o $@

clean:
	rm -rf $(BUILD_DIR)
