#!/bin/sh
#
# Runs the test binary and turns two kinds of silent failure into a hard error.
#
#   usage: run_tests.sh <binary> <logfile> [args...]
#
# 1) The DBGCHECK() bounds check in cl1norm.cpp only *prints* when a matrix
#    access runs out of bounds (outside of MATLAB it cannot abort), and then
#    performs the access anyway. Without this wrapper such a bug would scroll
#    past in the output while the suite still reports success -- exactly the
#    failure mode a refactoring of the index arithmetic is most likely to hit.
#
# 2) A crash that produces no test output at all.
#
set -u

bin="$1"
log="$2"
shift 2

"$bin" "$@" > "$log" 2>&1
status=$?

cat "$log"

if grep -q "Error in line" "$log"; then
    echo
    echo "FAILED: DBGCHECK reported an out of bounds matrix access in cl1norm.cpp"
    echo "        (see the 'Error in line <n>: row <r> col <c>' messages above)"
    exit 1
fi

if ! grep -q "test case(s)" "$log"; then
    echo
    echo "FAILED: the test binary produced no test results (exit status $status)"
    exit 1
fi

exit $status
