# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
# Copyright (c) 2026 Cristiano De Michele
# See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

"""Zero-copy Python/NumPy bindings for quarticpp (ACM TOMS Algorithm 1010 + SIMD/OpenMP).

All batch solvers operate directly on C-contiguous NumPy buffers via a stable C ABI
(`ctypes`) with zero external dependencies beyond NumPy and the Python standard library.
"""

from __future__ import annotations

import ctypes
import os
import platform
from pathlib import Path
from typing import Dict, Optional, Tuple, Union

import numpy as np

__all__ = [
    "WarmHints",
    "capabilities",
    "solve_batch",
    "solve_batch_cmplx",
    "solve_batch_real",
    "solve_batch_warm",
    "solve_poly",
    "try_solve_batch_warm",
]

_C_INT_DTYPE = np.dtype(ctypes.c_int)
_REAL_DTYPES = (np.dtype(np.float64), np.dtype(np.float32))


def _default_lib_name() -> str:
    sys_name = platform.system().lower()
    if sys_name == "windows":
        return "_quarticpp.dll"
    if sys_name == "darwin":
        return "_quarticpp.dylib"
    return "_quarticpp.so"


def _find_library_path() -> Path:
    env_path = os.environ.get("QUARTICPP_LIB")
    if env_path:
        p = Path(env_path)
        if p.is_file():
            return p
        raise OSError(f"QUARTICPP_LIB points to a non-existent file: {p}")

    pkg_dir = Path(__file__).resolve().parent
    candidate = pkg_dir / _default_lib_name()
    if candidate.is_file():
        return candidate

    raise OSError(
        f"quarticpp shared library not found at {candidate}. "
        "Build it first with: python python/build_lib.py"
    )


def _load_library() -> Tuple[ctypes.CDLL, Dict[str, Union[bool, int]]]:
    lib_path = _find_library_path()
    lib = ctypes.CDLL(str(lib_path))

    c_size_t = ctypes.c_size_t
    c_void_p = ctypes.c_void_p
    c_int = ctypes.c_int
    c_int_p = ctypes.POINTER(c_int)
    c_double = ctypes.c_double

    # quarticpp_get_capabilities
    lib.quarticpp_get_capabilities.argtypes = [
        c_int_p, c_int_p, c_int_p, c_int_p, c_int_p, c_int_p,
    ]
    lib.quarticpp_get_capabilities.restype = None

    # quarticpp_solve_batch_double[_omp]
    _batch_12 = [c_size_t] + [c_void_p] * 12
    lib.quarticpp_solve_batch_double.argtypes = _batch_12
    lib.quarticpp_solve_batch_double.restype = None

    lib.quarticpp_solve_batch_double_omp.argtypes = _batch_12 + [c_size_t]
    lib.quarticpp_solve_batch_double_omp.restype = None

    # quarticpp_solve_batch_real_double[_omp]
    _real_9 = [c_size_t] + [c_void_p] * 9
    lib.quarticpp_solve_batch_real_double.argtypes = _real_9
    lib.quarticpp_solve_batch_real_double.restype = None

    lib.quarticpp_solve_batch_real_double_omp.argtypes = _real_9 + [c_size_t]
    lib.quarticpp_solve_batch_real_double_omp.restype = None

    # quarticpp_solve_batch_float[_omp]
    lib.quarticpp_solve_batch_float.argtypes = _batch_12
    lib.quarticpp_solve_batch_float.restype = None

    lib.quarticpp_solve_batch_float_omp.argtypes = _batch_12 + [c_size_t]
    lib.quarticpp_solve_batch_float_omp.restype = None

    # Query capabilities to conditionally bind extension hooks (#3 and #4)
    has_avx2 = c_int(0)
    has_fma = c_int(0)
    has_openmp = c_int(0)
    max_threads = c_int(1)
    has_cmplx = c_int(0)
    has_warm = c_int(0)
    lib.quarticpp_get_capabilities(
        ctypes.byref(has_avx2),
        ctypes.byref(has_fma),
        ctypes.byref(has_openmp),
        ctypes.byref(max_threads),
        ctypes.byref(has_cmplx),
        ctypes.byref(has_warm),
    )

    if has_cmplx.value:
        _cmplx_16 = [c_size_t] + [c_void_p] * 16
        lib.quarticpp_solve_batch_cmplx_double.argtypes = _cmplx_16
        lib.quarticpp_solve_batch_cmplx_double.restype = None

        lib.quarticpp_solve_batch_cmplx_double_omp.argtypes = _cmplx_16 + [c_size_t]
        lib.quarticpp_solve_batch_cmplx_double_omp.restype = None

    if has_warm.value:
        # try: N + 4 coeff + 8 roots + 5 hints + 1 hit_mask + err_gate + max_iters
        lib.quarticpp_try_solve_batch_warm_double.argtypes = (
            [c_size_t] + [c_void_p] * 18 + [c_double, c_int]
        )
        lib.quarticpp_try_solve_batch_warm_double.restype = c_size_t

        lib.quarticpp_try_solve_batch_warm_double_omp.argtypes = (
            [c_size_t] + [c_void_p] * 18 + [c_double, c_int, c_size_t]
        )
        lib.quarticpp_try_solve_batch_warm_double_omp.restype = c_size_t

        # solve: N + 4 coeff + 8 roots + 5 hints + err_gate + max_iters
        lib.quarticpp_solve_batch_warm_double.argtypes = (
            [c_size_t] + [c_void_p] * 17 + [c_double, c_int]
        )
        lib.quarticpp_solve_batch_warm_double.restype = c_size_t

        lib.quarticpp_solve_batch_warm_double_omp.argtypes = (
            [c_size_t] + [c_void_p] * 17 + [c_double, c_int, c_size_t]
        )
        lib.quarticpp_solve_batch_warm_double_omp.restype = c_size_t

    caps: Dict[str, Union[bool, int]] = {
        "avx2": bool(has_avx2.value),
        "fma": bool(has_fma.value),
        "openmp": bool(has_openmp.value),
        "max_threads": int(max_threads.value),
        "has_cmplx_batch": bool(has_cmplx.value),
        "has_warm_batch": bool(has_warm.value),
    }
    return lib, caps


_LIB, _CAPS = _load_library()


def capabilities() -> Dict[str, Union[bool, int]]:
    """Return compile-time and runtime capabilities of the loaded shared library.

    Returns a dict with keys:
        - ``avx2`` (bool): Built with AVX2 SIMD instructions.
        - ``fma`` (bool): Built with hardware FMA instructions.
        - ``openmp`` (bool): Built with OpenMP multithreading support.
        - ``max_threads`` (int): Current OpenMP max thread count (1 if no OpenMP).
        - ``has_cmplx_batch`` (bool): Complex-coefficient batch C ABI hook enabled.
        - ``has_warm_batch`` (bool): Warm-start batch C ABI hook enabled.
    """
    has_avx2 = ctypes.c_int(0)
    has_fma = ctypes.c_int(0)
    has_openmp = ctypes.c_int(0)
    max_threads = ctypes.c_int(1)
    has_cmplx = ctypes.c_int(0)
    has_warm = ctypes.c_int(0)
    _LIB.quarticpp_get_capabilities(
        ctypes.byref(has_avx2),
        ctypes.byref(has_fma),
        ctypes.byref(has_openmp),
        ctypes.byref(max_threads),
        ctypes.byref(has_cmplx),
        ctypes.byref(has_warm),
    )
    return {
        "avx2": bool(has_avx2.value),
        "fma": bool(has_fma.value),
        "openmp": bool(has_openmp.value),
        "max_threads": int(max_threads.value),
        "has_cmplx_batch": bool(has_cmplx.value),
        "has_warm_batch": bool(has_warm.value),
    }


def _validate_min_chunk(min_chunk: int) -> int:
    if isinstance(min_chunk, bool) or not isinstance(min_chunk, (int, np.integer)):
        raise TypeError(f"min_chunk must be an integer, got {type(min_chunk).__name__}")
    val = int(min_chunk)
    if val < 0:
        raise ValueError(f"min_chunk must be non-negative, got {val}")
    return val


def _validate_1d_inputs(
    a, b, c, d, allowed_dtypes: Tuple[np.dtype, ...]
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, np.dtype]:
    arrs = []
    for name, x in (("a", a), ("b", b), ("c", c), ("d", d)):
        arr = x if isinstance(x, np.ndarray) else np.asarray(x)
        if arr.dtype not in allowed_dtypes:
            allowed_str = " or ".join(dt.name for dt in allowed_dtypes)
            raise TypeError(
                f"Coefficient '{name}' has unsupported dtype '{arr.dtype}'; "
                f"expected {allowed_str}"
            )
        if arr.ndim != 1:
            raise ValueError(
                f"Coefficient '{name}' must be 1D, got shape {arr.shape}"
            )
        arrs.append(arr)

    dtype = arrs[0].dtype
    n = arrs[0].shape[0]
    for name, arr in zip(("b", "c", "d"), arrs[1:]):
        if arr.dtype != dtype:
            raise TypeError(
                f"All coefficient arrays must have the same dtype; "
                f"'a' is {dtype}, '{name}' is {arr.dtype}"
            )
        if arr.shape[0] != n:
            raise ValueError(
                f"All coefficient arrays must have the same length; "
                f"'a' has length {n}, '{name}' has length {arr.shape[0]}"
            )

    # Zero-copy when already C-contiguous; contiguous copy only for strided views
    a_c = arrs[0] if arrs[0].flags.c_contiguous else np.ascontiguousarray(arrs[0])
    b_c = arrs[1] if arrs[1].flags.c_contiguous else np.ascontiguousarray(arrs[1])
    c_c = arrs[2] if arrs[2].flags.c_contiguous else np.ascontiguousarray(arrs[2])
    d_c = arrs[3] if arrs[3].flags.c_contiguous else np.ascontiguousarray(arrs[3])
    return a_c, b_c, c_c, d_c, n, dtype


def _validate_out_array(
    arr, name: str, expected_shape: Tuple[int, ...], expected_dtype: np.dtype
) -> np.ndarray:
    if not isinstance(arr, np.ndarray):
        raise TypeError(f"{name} must be a numpy.ndarray, got {type(arr).__name__}")
    if arr.dtype != expected_dtype:
        raise TypeError(
            f"{name} has dtype '{arr.dtype}', expected '{expected_dtype}'"
        )
    if arr.shape != expected_shape:
        raise ValueError(
            f"{name} has shape {arr.shape}, expected {expected_shape}"
        )
    if not arr.flags.c_contiguous:
        raise ValueError(f"{name} must be C-contiguous for zero-copy output")
    if not arr.flags.writeable:
        raise ValueError(f"{name} must be writeable")
    return arr


def solve_batch(
    a,
    b,
    c,
    d,
    *,
    omp: bool = True,
    min_chunk: int = 4096,
    out_re: Optional[np.ndarray] = None,
    out_im: Optional[np.ndarray] = None,
) -> Union[np.ndarray, Tuple[np.ndarray, np.ndarray]]:
    """Solve N monic real-coefficient quartics in a vectorized batch.

    Solves ``x^4 + a[i]*x^3 + b[i]*x^2 + c[i]*x + d[i] = 0`` for ``i = 0..N-1``.
    Automatically dispatches to the FP64 or 8-wide FP32 kernel based on input dtype.

    Parameters
    ----------
    a, b, c, d : array-like of float64 or float32, shape (N,)
        Monic quartic coefficients. Zero-copy when C-contiguous 1D NumPy arrays.
    omp : bool, default True
        Use the OpenMP-parallel batch entry point when True.
    min_chunk : int, default 4096
        Minimum quartics per OpenMP worker chunk.
    out_re, out_im : ndarray of shape (4, N), optional
        Pre-allocated C-contiguous output buffers of matching dtype for SoA
        real and imaginary parts. When both are provided, writes directly in-place
        with **zero allocations and zero copies**, returning ``(out_re, out_im)``.

    Returns
    -------
    roots : ndarray of shape (N, 4), complex128 or complex64
        Returned when ``out_re`` and ``out_im`` are None.
    (out_re, out_im) : tuple of ndarray of shape (4, N)
        Returned when ``out_re`` and ``out_im`` are provided.
    """
    chunk = _validate_min_chunk(min_chunk)
    a_c, b_c, c_c, d_c, n, dtype = _validate_1d_inputs(a, b, c, d, _REAL_DTYPES)
    is_f64 = dtype == np.dtype(np.float64)
    cdtype = np.complex128 if is_f64 else np.complex64

    if (out_re is None) != (out_im is None):
        raise ValueError("out_re and out_im must either both be provided or both be None")

    inplace = out_re is not None
    if inplace:
        re = _validate_out_array(out_re, "out_re", (4, n), dtype)
        im = _validate_out_array(out_im, "out_im", (4, n), dtype)
        if n > 0 and np.may_share_memory(re, im):
            raise ValueError("out_re and out_im must not overlap in memory")
        if n == 0:
            return re, im
    else:
        if n == 0:
            return np.empty((0, 4), dtype=cdtype)
        re = np.empty((4, n), dtype=dtype)
        im = np.empty((4, n), dtype=dtype)

    row_bytes = n * dtype.itemsize
    re_base = re.ctypes.data
    im_base = im.ctypes.data

    if is_f64:
        if omp:
            _LIB.quarticpp_solve_batch_double_omp(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                chunk,
            )
        else:
            _LIB.quarticpp_solve_batch_double(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
            )
    else:
        if omp:
            _LIB.quarticpp_solve_batch_float_omp(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                chunk,
            )
        else:
            _LIB.quarticpp_solve_batch_float(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
            )

    if inplace:
        return re, im

    roots = np.empty((n, 4), dtype=cdtype)
    roots.real = re.T
    roots.imag = im.T
    return roots


def solve_batch_real(
    a,
    b,
    c,
    d,
    *,
    omp: bool = True,
    min_chunk: int = 4096,
    out_roots: Optional[np.ndarray] = None,
    out_nreal: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Solve N monic real-coefficient quartics in FP64, extracting only real roots.

    For each quartic ``i``, ``nreal[i]`` is 0, 2, or 4, and the first ``nreal[i]``
    entries of row ``i`` (or rows ``0..nreal[i]-1`` in zero-copy SoA mode) hold
    the real roots.

    Parameters
    ----------
    a, b, c, d : array-like of float64, shape (N,)
        Monic quartic coefficients. Zero-copy when C-contiguous 1D float64 arrays.
    omp : bool, default True
        Use the OpenMP-parallel batch entry point when True.
    min_chunk : int, default 4096
        Minimum quartics per OpenMP worker chunk.
    out_roots : ndarray of float64, shape (4, N), optional
        Pre-allocated C-contiguous SoA buffer for real roots (zero-copy mode).
    out_nreal : ndarray of int32, shape (N,), optional
        Pre-allocated C-contiguous buffer for real-root counts (zero-copy mode).

    Returns
    -------
    (roots, nreal) : (ndarray (N, 4) float64, ndarray (N,) int32)
        Returned when ``out_roots`` and ``out_nreal`` are None.
    (out_roots, out_nreal) : (ndarray (4, N) float64, ndarray (N,) int32)
        Returned when ``out_roots`` and ``out_nreal`` are provided.
    """
    chunk = _validate_min_chunk(min_chunk)
    f64 = np.dtype(np.float64)
    a_c, b_c, c_c, d_c, n, _ = _validate_1d_inputs(a, b, c, d, (f64,))

    if (out_roots is None) != (out_nreal is None):
        raise ValueError(
            "out_roots and out_nreal must either both be provided or both be None"
        )

    inplace = out_roots is not None
    if inplace:
        r_soa = _validate_out_array(out_roots, "out_roots", (4, n), f64)
        nreal = _validate_out_array(out_nreal, "out_nreal", (n,), _C_INT_DTYPE)
        if n == 0:
            return r_soa, nreal
    else:
        if n == 0:
            return np.empty((0, 4), dtype=f64), np.empty((0,), dtype=_C_INT_DTYPE)
        r_soa = np.empty((4, n), dtype=f64)
        nreal = np.empty((n,), dtype=_C_INT_DTYPE)

    row_bytes = n * f64.itemsize
    r_base = r_soa.ctypes.data

    if omp:
        _LIB.quarticpp_solve_batch_real_double_omp(
            n,
            a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
            r_base, r_base + row_bytes, r_base + 2 * row_bytes, r_base + 3 * row_bytes,
            nreal.ctypes.data,
            chunk,
        )
    else:
        _LIB.quarticpp_solve_batch_real_double(
            n,
            a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
            r_base, r_base + row_bytes, r_base + 2 * row_bytes, r_base + 3 * row_bytes,
            nreal.ctypes.data,
        )

    if inplace:
        return r_soa, nreal

    return np.ascontiguousarray(r_soa.T), nreal


def solve_poly(
    coeffs,
    *,
    omp: bool = True,
    min_chunk: int = 4096,
) -> np.ndarray:
    """Solve a batch of quartic polynomials in descending power order (like ``np.roots``).

    Parameters
    ----------
    coeffs : array-like of float64 or float32, shape (N, 5) or (N, 4)
        - Shape ``(N, 5)``: general quartics ``[c4, c3, c2, c1, c0]`` representing
          ``c4*x^4 + c3*x^3 + c2*x^2 + c1*x + c0 = 0`` (same descending order as
          ``numpy.roots``). All ``c4`` must be non-zero.
        - Shape ``(N, 4)``: monic quartics ``[a, b, c, d]`` representing
          ``x^4 + a*x^3 + b*x^2 + c*x + d = 0``.
    omp : bool, default True
        Use OpenMP multithreading when True.
    min_chunk : int, default 4096
        Minimum quartics per OpenMP worker chunk.

    Returns
    -------
    roots : ndarray of shape (N, 4), complex128 or complex64
        Complex roots for each polynomial.
    """
    arr = coeffs if isinstance(coeffs, np.ndarray) else np.asarray(coeffs)
    if arr.dtype not in _REAL_DTYPES:
        raise TypeError(
            f"coeffs has unsupported dtype '{arr.dtype}'; expected float64 or float32"
        )
    if arr.ndim != 2 or arr.shape[1] not in (4, 5):
        raise ValueError(
            f"coeffs must have shape (N, 5) or (N, 4), got shape {arr.shape}"
        )

    n = arr.shape[0]
    cdtype = np.complex128 if arr.dtype == np.dtype(np.float64) else np.complex64
    if n == 0:
        return np.empty((0, 4), dtype=cdtype)

    if arr.shape[1] == 5:
        c4 = arr[:, 0]
        if np.any(c4 == 0):
            raise ValueError(
                "Leading coefficient c4 must be non-zero for quartic polynomials"
            )
        a = np.ascontiguousarray(arr[:, 1] / c4)
        b = np.ascontiguousarray(arr[:, 2] / c4)
        c = np.ascontiguousarray(arr[:, 3] / c4)
        d = np.ascontiguousarray(arr[:, 4] / c4)
    else:
        a = np.ascontiguousarray(arr[:, 0])
        b = np.ascontiguousarray(arr[:, 1])
        c = np.ascontiguousarray(arr[:, 2])
        d = np.ascontiguousarray(arr[:, 3])

    return solve_batch(a, b, c, d, omp=omp, min_chunk=min_chunk)


def solve_batch_cmplx(
    a,
    b,
    c,
    d,
    *,
    omp: bool = True,
    min_chunk: int = 2048,
    out_re: Optional[np.ndarray] = None,
    out_im: Optional[np.ndarray] = None,
) -> Union[np.ndarray, Tuple[np.ndarray, np.ndarray]]:
    """Solve N monic complex-coefficient quartics (requires ``has_cmplx_batch``).

    Available when the shared library is built with ``QUARTICPP_HAS_CMPLX_BATCH``
    (i.e. ``quartic_batch_cmplx.hpp`` present).
    """
    if not _CAPS["has_cmplx_batch"]:
        raise NotImplementedError(
            "Shared library was built without complex-coefficient batch support "
            "(QUARTICPP_HAS_CMPLX_BATCH)."
        )

    chunk = _validate_min_chunk(min_chunk)
    c128 = np.dtype(np.complex128)
    f64 = np.dtype(np.float64)
    a_c, b_c, c_c, d_c, n, _ = _validate_1d_inputs(a, b, c, d, (c128,))

    if (out_re is None) != (out_im is None):
        raise ValueError("out_re and out_im must either both be provided or both be None")

    inplace = out_re is not None
    if inplace:
        re = _validate_out_array(out_re, "out_re", (4, n), f64)
        im = _validate_out_array(out_im, "out_im", (4, n), f64)
        if n > 0 and np.may_share_memory(re, im):
            raise ValueError("out_re and out_im must not overlap in memory")
        if n == 0:
            return re, im
    else:
        if n == 0:
            return np.empty((0, 4), dtype=c128)
        re = np.empty((4, n), dtype=f64)
        im = np.empty((4, n), dtype=f64)

    ar = np.ascontiguousarray(a_c.real, dtype=f64)
    ai = np.ascontiguousarray(a_c.imag, dtype=f64)
    br = np.ascontiguousarray(b_c.real, dtype=f64)
    bi = np.ascontiguousarray(b_c.imag, dtype=f64)
    cr = np.ascontiguousarray(c_c.real, dtype=f64)
    ci = np.ascontiguousarray(c_c.imag, dtype=f64)
    dr = np.ascontiguousarray(d_c.real, dtype=f64)
    di = np.ascontiguousarray(d_c.imag, dtype=f64)

    row_bytes = n * f64.itemsize
    re_base = re.ctypes.data
    im_base = im.ctypes.data

    if omp:
        _LIB.quarticpp_solve_batch_cmplx_double_omp(
            n,
            ar.ctypes.data, ai.ctypes.data,
            br.ctypes.data, bi.ctypes.data,
            cr.ctypes.data, ci.ctypes.data,
            dr.ctypes.data, di.ctypes.data,
            re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
            im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
            chunk,
        )
    else:
        _LIB.quarticpp_solve_batch_cmplx_double(
            n,
            ar.ctypes.data, ai.ctypes.data,
            br.ctypes.data, bi.ctypes.data,
            cr.ctypes.data, ci.ctypes.data,
            dr.ctypes.data, di.ctypes.data,
            re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
            im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
        )

    if inplace:
        return re, im

    roots = np.empty((n, 4), dtype=c128)
    roots.real = re.T
    roots.imag = im.T
    return roots


class WarmHints:
    """Caller-owned SoA quadratic-factor hints for vectorized warm-start batching.

    Attributes
    ----------
    aq, bq, cq, dq : ndarray of float64, shape (N,)
        Unscaled real quadratic factor coefficients ``(x^2 + aq*x + bq)(x^2 + cq*x + dq)``.
    valid : ndarray of uint8, shape (N,)
        Validity mask (0 = cold, non-zero = valid factor hint).
    """

    __slots__ = ("aq", "bq", "cq", "dq", "valid")

    def __init__(
        self,
        aq: np.ndarray,
        bq: np.ndarray,
        cq: np.ndarray,
        dq: np.ndarray,
        valid: np.ndarray,
    ) -> None:
        self.aq = aq
        self.bq = bq
        self.cq = cq
        self.dq = dq
        self.valid = valid

    @classmethod
    def empty(cls, n: int) -> "WarmHints":
        """Allocate a cold (all-invalid) SoA hint buffer for ``n`` quartics."""
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 0:
            raise ValueError(f"n must be a non-negative integer, got {n!r}")
        size = int(n)
        return cls(
            aq=np.zeros((size,), dtype=np.float64),
            bq=np.zeros((size,), dtype=np.float64),
            cq=np.zeros((size,), dtype=np.float64),
            dq=np.zeros((size,), dtype=np.float64),
            valid=np.zeros((size,), dtype=np.uint8),
        )


def _validate_warm_hints(hints: WarmHints, n: int) -> None:
    if not isinstance(hints, WarmHints):
        raise TypeError(f"hints must be a WarmHints instance, got {type(hints).__name__}")
    f64 = np.dtype(np.float64)
    u8 = np.dtype(np.uint8)
    _validate_out_array(hints.aq, "hints.aq", (n,), f64)
    _validate_out_array(hints.bq, "hints.bq", (n,), f64)
    _validate_out_array(hints.cq, "hints.cq", (n,), f64)
    _validate_out_array(hints.dq, "hints.dq", (n,), f64)
    _validate_out_array(hints.valid, "hints.valid", (n,), u8)


def solve_batch_warm(
    a,
    b,
    c,
    d,
    hints: WarmHints,
    *,
    omp: bool = True,
    min_chunk: int = 4096,
    err_gate: float = 0.25,
    max_iters: int = 5,
    out_re: Optional[np.ndarray] = None,
    out_im: Optional[np.ndarray] = None,
) -> Tuple[Union[np.ndarray, Tuple[np.ndarray, np.ndarray]], int]:
    """Solve N monic FP64 quartics using vectorized warm-start with auto-fallback.

    Requires ``capabilities()["has_warm_batch"] == True``.
    Updates ``hints`` in-place and returns ``(roots, hits)`` (or ``((out_re, out_im), hits)``).
    """
    if not _CAPS["has_warm_batch"]:
        raise NotImplementedError(
            "Shared library was built without warm-start batch support "
            "(QUARTICPP_HAS_WARM_BATCH)."
        )

    chunk = _validate_min_chunk(min_chunk)
    f64 = np.dtype(np.float64)
    a_c, b_c, c_c, d_c, n, _ = _validate_1d_inputs(a, b, c, d, (f64,))
    _validate_warm_hints(hints, n)

    if (out_re is None) != (out_im is None):
        raise ValueError("out_re and out_im must either both be provided or both be None")

    inplace = out_re is not None
    if inplace:
        re = _validate_out_array(out_re, "out_re", (4, n), f64)
        im = _validate_out_array(out_im, "out_im", (4, n), f64)
        if n > 0 and np.may_share_memory(re, im):
            raise ValueError("out_re and out_im must not overlap in memory")
        if n == 0:
            return (re, im), 0
    else:
        if n == 0:
            return np.empty((0, 4), dtype=np.complex128), 0
        re = np.empty((4, n), dtype=f64)
        im = np.empty((4, n), dtype=f64)

    row_bytes = n * f64.itemsize
    re_base = re.ctypes.data
    im_base = im.ctypes.data

    if omp:
        hits = int(
            _LIB.quarticpp_solve_batch_warm_double_omp(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                hints.aq.ctypes.data, hints.bq.ctypes.data,
                hints.cq.ctypes.data, hints.dq.ctypes.data,
                hints.valid.ctypes.data,
                float(err_gate), int(max_iters), chunk,
            )
        )
    else:
        hits = int(
            _LIB.quarticpp_solve_batch_warm_double(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                hints.aq.ctypes.data, hints.bq.ctypes.data,
                hints.cq.ctypes.data, hints.dq.ctypes.data,
                hints.valid.ctypes.data,
                float(err_gate), int(max_iters),
            )
        )

    if inplace:
        return (re, im), hits

    roots = np.empty((n, 4), dtype=np.complex128)
    roots.real = re.T
    roots.imag = im.T
    return roots, hits


def try_solve_batch_warm(
    a,
    b,
    c,
    d,
    hints: WarmHints,
    *,
    omp: bool = True,
    min_chunk: int = 4096,
    err_gate: float = 0.25,
    max_iters: int = 5,
    out_re: Optional[np.ndarray] = None,
    out_im: Optional[np.ndarray] = None,
    out_hit_mask: Optional[np.ndarray] = None,
) -> Tuple[Union[np.ndarray, Tuple[np.ndarray, np.ndarray]], np.ndarray, int]:
    """Attempt vectorized warm-start without fallback (requires ``has_warm_batch``).

    Missed lanes leave ``out_re``/``out_im`` and ``hints`` bit-for-bit untouched.
    Returns ``(roots_or_out, hit_mask, hits)``.
    """
    if not _CAPS["has_warm_batch"]:
        raise NotImplementedError(
            "Shared library was built without warm-start batch support "
            "(QUARTICPP_HAS_WARM_BATCH)."
        )

    chunk = _validate_min_chunk(min_chunk)
    f64 = np.dtype(np.float64)
    u8 = np.dtype(np.uint8)
    a_c, b_c, c_c, d_c, n, _ = _validate_1d_inputs(a, b, c, d, (f64,))
    _validate_warm_hints(hints, n)

    if (out_re is None) != (out_im is None):
        raise ValueError("out_re and out_im must either both be provided or both be None")

    hit_mask = (
        _validate_out_array(out_hit_mask, "out_hit_mask", (n,), u8)
        if out_hit_mask is not None
        else np.empty((n,), dtype=u8)
    )

    inplace = out_re is not None
    if inplace:
        re = _validate_out_array(out_re, "out_re", (4, n), f64)
        im = _validate_out_array(out_im, "out_im", (4, n), f64)
        if n > 0 and np.may_share_memory(re, im):
            raise ValueError("out_re and out_im must not overlap in memory")
        if n == 0:
            return (re, im), hit_mask, 0
    else:
        if n == 0:
            return np.empty((0, 4), dtype=np.complex128), hit_mask, 0
        re = np.zeros((4, n), dtype=f64)
        im = np.zeros((4, n), dtype=f64)

    row_bytes = n * f64.itemsize
    re_base = re.ctypes.data
    im_base = im.ctypes.data

    if omp:
        hits = int(
            _LIB.quarticpp_try_solve_batch_warm_double_omp(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                hints.aq.ctypes.data, hints.bq.ctypes.data,
                hints.cq.ctypes.data, hints.dq.ctypes.data,
                hints.valid.ctypes.data,
                hit_mask.ctypes.data,
                float(err_gate), int(max_iters), chunk,
            )
        )
    else:
        hits = int(
            _LIB.quarticpp_try_solve_batch_warm_double(
                n,
                a_c.ctypes.data, b_c.ctypes.data, c_c.ctypes.data, d_c.ctypes.data,
                re_base, re_base + row_bytes, re_base + 2 * row_bytes, re_base + 3 * row_bytes,
                im_base, im_base + row_bytes, im_base + 2 * row_bytes, im_base + 3 * row_bytes,
                hints.aq.ctypes.data, hints.bq.ctypes.data,
                hints.cq.ctypes.data, hints.dq.ctypes.data,
                hints.valid.ctypes.data,
                hit_mask.ctypes.data,
                float(err_gate), int(max_iters),
            )
        )

    if inplace:
        return (re, im), hit_mask, hits

    roots = np.empty((n, 4), dtype=np.complex128)
    roots.real = re.T
    roots.imag = im.T
    return roots, hit_mask, hits
