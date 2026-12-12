# Builds the mex module during "pkg install". Only used inside the package
# made by octave/make_pkg.sh, where it is src/Makefile next to the C files.
# pkg sets MKOCTFILE to the mkoctfile of the Octave that installs.
#
# The module is __cl1norm_mex__, called by cl1norm.m: pkg puts mex files in
# a folder of their own, where Octave would find no help text for a
# cl1norm.mex (see src/cl1norm.m).

MKOCTFILE ?= mkoctfile

all: __cl1norm_mex__.mex

__cl1norm_mex__.mex: cl1norm_mex.c cl1norm.c cl1norm.h cl1norm_impl.inc
	$(MKOCTFILE) --mex -o __cl1norm_mex__.mex cl1norm_mex.c cl1norm.c

clean:
	rm -f __cl1norm_mex__.mex *.o

.PHONY: all clean
