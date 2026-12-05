#!/bin/bash

echo -n "Please enter path to mex application > "
read -i "/usr/local/MATLAB/R2016b/bin/mex" -e pathmex
echo "You entered: $pathmex"
#check if file exist
if [ ! -f $pathmex ]
then
  echo "File doesnt exists"
  exit
fi

CCPATH="/usr/bin/gcc-4.9"

if [ ! -f $CCPATH ]
then
  echo "GCC not found"
  echo "Install GCC 4.9: sudo apt-get install gcc-4.9"
  exit
fi

pushd build

# The sources are C99. Old MATLAB releases pass -ansi to gcc for C files,
# so -std=c99 is appended explicitly.
$pathmex GCC="$CCPATH" CFLAGS='$CFLAGS -std=c99' -O -output cl1norm \
    ../src/cl1norm_mex.c ../src/cl1norm.c

popd
