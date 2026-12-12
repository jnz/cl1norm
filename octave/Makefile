# Builds the mex module during "pkg install". Only used inside the package
# made by octave/make_pkg.sh, where it is src/Makefile next to the C files.
# pkg sets MKOCTFILE to the mkoctfile of the Octave that installs.

MKOCTFILE ?= mkoctfile

all: cl1norm.mex

cl1norm.mex: cl1norm_mex.c cl1norm.c cl1norm.h cl1norm_impl.inc
	$(MKOCTFILE) --mex -o cl1norm.mex cl1norm_mex.c cl1norm.c

clean:
	rm -f cl1norm.mex *.o

.PHONY: all clean
