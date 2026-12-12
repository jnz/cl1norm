#!/bin/bash
#
# Makes the Octave package cl1norm-octave.tar.gz:
#
#   octave/make_pkg.sh [outdir]       (default: build/octave)
#
# Install it in Octave with
#
#   pkg install cl1norm-octave.tar.gz
#   pkg load cl1norm
#
# pkg compiles the mex module on the user's machine (src/Makefile), so the
# package works with any Octave release and on any platform. A compiled
# Octave mex file would only load in the Octave release it was built with.
# The version is the one of the Python package (python/cl1norm/__init__.py),
# which release-pypi.yml checks against the release tag.

set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
outdir="$(mkdir -p "${1:-$root/build/octave}" && cd "${1:-$root/build/octave}" && pwd)"

version="$(sed -n 's/^__version__ = "\(.*\)"$/\1/p' "$root/python/cl1norm/__init__.py")"
if [ -z "$version" ]; then
    echo "no __version__ in python/cl1norm/__init__.py" >&2
    exit 1
fi
# the date of the commit, so the same commit gives the same DESCRIPTION
date="$(git -C "$root" log -1 --format=%cs 2>/dev/null || date +%F)"

stage="$(mktemp -d)"
trap 'rm -rf "$stage"' EXIT
pkg="$stage/cl1norm"
mkdir -p "$pkg/src" "$pkg/inst"

sed -e "s/@VERSION@/$version/" -e "s/@DATE@/$date/" \
    "$root/octave/DESCRIPTION" > "$pkg/DESCRIPTION"
cp "$root/LICENSE" "$pkg/COPYING"
cp "$root/octave/Makefile" "$pkg/src/Makefile"
cp "$root/src/cl1norm.h" "$root/src/cl1norm.c" "$root/src/cl1norm_impl.inc" \
   "$root/src/cl1norm_mex.c" "$pkg/src/"
cp "$root/src/cl1norm.m" "$root/src/cl1norm_linf.m" "$pkg/inst/"

tar -C "$stage" -czf "$outdir/cl1norm-octave.tar.gz" cl1norm
echo "$outdir/cl1norm-octave.tar.gz (cl1norm $version)"
