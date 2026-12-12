#!/bin/bash
#
# Builds build/cl1norm.mexa64 with MATLAB's mex tool, next to a copy of
# src/cl1norm.m (the help text: help cl1norm).
#
#   ./mexcompile_linux.sh [path/to/mex]
#
# Without an argument, mex is taken from PATH (or asked for). The compiler is
# the one mex is configured for; set CC to use another one, e.g.
#   CC=gcc-13 ./mexcompile_linux.sh
#
# The mex module is plain C99, so no specific gcc version is needed (the old
# C++ module had to match the libstdc++ that ships with MATLAB). Newer gcc
# releases than the one a MATLAB release lists as supported only cause a
# warning from mex.

set -euo pipefail

cd "$(dirname "$0")"

mex="${1:-$(command -v mex || true)}"
if [ -z "$mex" ]; then
    read -r -e -p "Path to MATLAB's mex (e.g. /usr/local/MATLAB/R2024b/bin/mex): " mex
fi
if [ ! -x "$mex" ]; then
    echo "mex not found or not executable: $mex" >&2
    exit 1
fi

args=()
if [ -n "${CC:-}" ]; then
    args+=("GCC=$CC")
fi

mkdir -p build
cd build
# Old MATLAB releases pass -ansi to gcc for C files, so -std=c99 is appended
# explicitly (the last -std option wins).
"$mex" ${args[@]+"${args[@]}"} CFLAGS='$CFLAGS -std=c99' -O -output cl1norm \
    ../src/cl1norm_mex.c ../src/cl1norm.c
cp ../src/cl1norm.m .
