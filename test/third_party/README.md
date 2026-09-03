Vendored third party code
=========================

eigen/
------

A trimmed subset of the [Eigen](https://eigen.tuxfamily.org/) 3.4.0 header
only library, vendored so that `make` in `test/` works offline, without curl,
tar or network access.

**Do not edit these files.** They are an unmodified copy of the upstream
headers; only files that cl1norm and its tests do not need were removed.

### What is included

| kept                                                    | why                                  |
|---------------------------------------------------------|--------------------------------------|
| `Eigen/Core`, `Eigen/src/Core`, `Eigen/src/plugins`      | `Matrix`, blocks, casts — all `src/cl1norm.h` needs |
| `Eigen/LU`, `Eigen/src/LU`, `Eigen/src/misc`             | `FullPivLU` in the brute force reference and the rank checks |
| `Eigen/QR`, `Eigen/src/QR`                               | `colPivHouseholderQr` in the least squares comparison |
| `Eigen/Cholesky`, `Eigen/Householder`, `Eigen/Jacobi` (+ `src/`) | pulled in by LU and QR |
| `COPYING.*`, `signature_of_eigen3_matrix_library`         | licence texts and the CMake marker    |

Dropped: `SVD`, `Eigenvalues`, `Geometry`, `SparseCore`, `SparseLU`,
`SparseQR`, `IterativeLinearSolvers`, `OrderingMethods`, `StlSupport`,
`PardisoSupport`, `SuperLUSupport`, `UmfPackSupport`, `KLUSupport`,
`CholmodSupport`, `SPQRSupport`, `MetisSupport`, `PaStiXSupport`,
`Eigen/Dense`, `Eigen/Eigen`, and the whole `unsupported/`, `doc/`, `test/`,
`bench/`, `blas/`, `lapack/`, `demos/`, `scripts/` and `ci/` trees.

This is why `src/cl1norm.h` includes `<Eigen/Core>` rather than
`<Eigen/Dense>` — `Dense` would drag in SVD, Eigenvalues, Cholesky and
Geometry, none of which the solver uses.

### Licence

Eigen 3.4.0 is primarily **MPL2** licensed, see `eigen/COPYING.README`. The
subset contains no LGPL licensed file — the only one upstream
(`Eigen/src/IterativeLinearSolvers/IncompleteLUT.h`) is in a module that was
dropped. The test suite compiles with `-DEIGEN_MPL2_ONLY` (set in the
`Makefile`), so the build fails loudly if an LGPL header ever gets pulled in.
A handful of Core files are BSD licensed (the MKL/BLAS bindings), see
`eigen/COPYING.BSD`.

### Refreshing the subset

    cd test
    make update-eigen     # downloads upstream, trims, replaces eigen/
    make                  # verifies that the subset is still complete

Bump `EIGEN_VERSION` in `test/Makefile` first if you want a different
release. `update-eigen` is the only target that needs the network; it is
never run as part of a normal build.

### Using your own Eigen instead

    make EIGEN_DIR=/usr/include/eigen3
