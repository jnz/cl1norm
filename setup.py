"""Build hook of the cl1norm Python package: the C extension module.

All metadata lives in pyproject.toml. This file only adds the extension,
which setuptools cannot declare there: python/cl1norm/_cl1norm.c plus the
solver core src/cl1norm.c, compiled into cl1norm._cl1norm.

The module uses the stable ABI (Py_LIMITED_API 3.11), so the wheel is
tagged cp311-abi3-<platform> and serves every CPython from 3.11 on. A
free-threaded interpreter (3.13t, 3.14t) has no stable ABI: there the
module is built for that interpreter only.
"""

import sysconfig

from setuptools import Extension, setup

LIMITED_API = not sysconfig.get_config_var("Py_GIL_DISABLED")

macros = [("NDEBUG", "1")]  # no internal bounds check (MSVC does not set it)
if LIMITED_API:
    macros.append(("Py_LIMITED_API", "0x030B0000"))

setup(
    ext_modules=[
        Extension(
            "cl1norm._cl1norm",
            sources=["python/cl1norm/_cl1norm.c", "src/cl1norm.c"],
            include_dirs=["src"],
            define_macros=macros,
            py_limited_api=LIMITED_API,
        )
    ],
    options={"bdist_wheel": {"py_limited_api": "cp311"}} if LIMITED_API else {},
)
