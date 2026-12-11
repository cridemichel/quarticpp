"""Comprehensive pytest suite for quarticpp Python/NumPy bindings."""

from __future__ import annotations

from decimal import Decimal, localcontext
import itertools
import os
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import pytest

PYTHON_DIR = Path(__file__).resolve().parents[1]
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

import quarticpp


_PERMS_4 = list(itertools.permutations(range(4)))


def _max_root_rel_error(computed: np.ndarray, expected: np.ndarray) -> float:
    """Best permutation match max relative error (or abs error when exact root == 0)."""
    if not np.all(np.isfinite(computed)):
        return float("inf")
    best_sum = float("inf")
    best_max = float("inf")
    for perm in _PERMS_4:
        s = 0.0
        mx = 0.0
        for i in range(4):
            c = computed[perm[i]]
            e = expected[i]
            ae = abs(e)
            err = abs(c - e) if ae == 0.0 else abs(c - e) / ae
            s += err
            if err > mx:
                mx = err
        if s < best_sum:
            best_sum = s
            best_max = mx
    return best_max


def _vieta_rel_error(a: float, b: float, c: float, d: float, roots: np.ndarray) -> float:
    """Relative Vieta coefficient reconstruction error for monic quartic."""
    r0, r1, r2, r3 = roots
    ra = -(r0 + r1 + r2 + r3)
    rb = r0 * r1 + (r0 + r1) * (r2 + r3) + r2 * r3
    rc = -r0 * r1 * (r2 + r3) - r2 * r3 * (r0 + r1)
    rd = r0 * r1 * r2 * r3

    def rel(got: complex, ref: float) -> float:
        denom = abs(ref)
        return abs(got - ref) if denom == 0.0 else abs(got - ref) / denom

    return max(rel(ra, a), rel(rb, b), rel(rc, c), rel(rd, d))


def _dec_complex_mul(z1, z2):
    return (z1[0] * z2[0] - z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])


def _dec_complex_add(z1, z2):
    return (z1[0] + z2[0], z1[1] + z2[1])


def _coeffs_from_exact_roots_dec(roots_spec):
    """Compute exact monic (a, b, c, d) in high-precision Decimal, rounded to float64."""
    with localcontext() as ctx:
        ctx.prec = 100
        rs = [(Decimal(re), Decimal(im)) for re, im in roots_spec]
        # Expand (x - r0)(x - r1)(x - r2)(x - r3)
        poly = [(Decimal(1), Decimal(0))]
        for r in rs:
            neg_r = (-r[0], -r[1])
            nxt = [(Decimal(0), Decimal(0))] * (len(poly) + 1)
            for i, coeff in enumerate(poly):
                nxt[i] = _dec_complex_add(nxt[i], coeff)
                nxt[i + 1] = _dec_complex_add(nxt[i + 1], _dec_complex_mul(coeff, neg_r))
            poly = nxt
        # poly = [1, a, b, c, d]
        a, b, c, d = (float(poly[k][0]) for k in (1, 2, 3, 4))
        expected = np.array(
            [complex(float(re), float(im)) for re, im in rs], dtype=np.complex128
        )
        return (a, b, c, d), expected


def _build_table1_24_cases():
    """All 24 benchmark cases from Table 1 of ACM TOMS Algorithm 1010."""
    specs = [
        (1,  [("1e9", "0"), ("1e6", "0"), ("1e3", "0"), ("1", "0")], 1e-14, True),
        (2,  [("2.003", "0"), ("2.002", "0"), ("2.001", "0"), ("2.0", "0")], 5e-6, True),
        (3,  [("1e53", "0"), ("1e50", "0"), ("1e49", "0"), ("1e47", "0")], 1e-14, True),
        (4,  [("1e14", "0"), ("2", "0"), ("1", "0"), ("-1", "0")], 1e-14, True),
        (5,  [("-2e7", "0"), ("1e7", "0"), ("1", "0"), ("-1", "0")], 1e-14, True),
        (6,  [("1e7", "0"), ("-1e6", "0"), ("1", "1"), ("1", "-1")], 1e-14, True),
        (7,  [("-7", "0"), ("-4", "0"), ("-1e6", "1e5"), ("-1e6", "-1e5")], 1e-14, True),
        (8,  [("1e8", "0"), ("11", "0"), ("1e3", "1"), ("1e3", "-1")], 1e-14, True),
        (9,  [("1e7", "1e6"), ("1e7", "-1e6"), ("1", "2"), ("1", "-2")], 1e-14, True),
        (10, [("1e4", "3"), ("1e4", "-3"), ("-7", "1e3"), ("-7", "-1e3")], 1e-14, True),
        (11, [("1.001", "4.998"), ("1.001", "-4.998"), ("1", "5.001"), ("1", "-5.001")], 1e-12, True),
        (12, [("1e3", "3"), ("1e3", "-3"), ("1e3", "1"), ("1e3", "-1")], 1e-12, True),
        (13, [("2", "1e4"), ("2", "-1e4"), ("1", "1e3"), ("1", "-1e3")], 1e-14, True),
        (14, [("1000", "0"), ("1000", "0"), ("1000", "0"), ("1000", "0")], 1e-12, True),
        (15, [("1000", "0"), ("1000", "0"), ("1000", "0"), ("1e-15", "0")], 1e-14, True),
        (16, [("1", "0.1"), ("1", "-0.1"), ("1e16", "1e7"), ("1e16", "-1e7")], 1e-8, True),
        (17, [("10000", "0"), ("10001", "0"), ("10010", "0"), ("10100", "0")], 5e-6, True),
        (18, [("40000", "300"), ("40000", "-300"), ("30000", "7000"), ("30000", "-7000")], 1e-13, True),
        (19, [("1e44", "0"), ("1e30", "0"), ("1e30", "0"), ("1", "0")], 5e-8, True),
        (20, [("1e14", "0"), ("1e7", "0"), ("1e7", "0"), ("1", "0")], 1e-7, True),
        (21, [("1e15", "0"), ("1e7", "0"), ("1e7", "0"), ("1", "0")], 1e-14, True),
        (22, [("1e154", "0"), ("1e152", "0"), ("10", "0"), ("1", "0")], 1e-14, False),
    ]
    cases = []
    for case_id, roots_spec, tol, check_vieta in specs:
        coeffs, expected = _coeffs_from_exact_roots_dec(roots_spec)
        cases.append((case_id, coeffs, expected, tol, check_vieta))

    # Case 23: a=1, b=1, c=3/8, d=1e-3 (near-zero d2)
    cases.append((
        23,
        (1.0, 1.0, 3.0 / 8.0, 1e-3),
        np.array([
            complex(-0.25, 0.828350341238939),
            complex(-0.25, -0.828350341238939),
            complex(-0.4973141480600485, 0.0),
            complex(-0.00268585193995149, 0.0),
        ], dtype=np.complex128),
        1e-13,
        True,
    ))

    # Case 24: S = 1e30 -> roots -S, S, 1, 1/S
    s = 1e30
    cases.append((
        24,
        (-(1.0 + 1.0 / s), 1.0 / s - s * s, s * s + s, -s),
        np.array([
            complex(-s, 0.0),
            complex(s, 0.0),
            complex(1.0, 0.0),
            complex(1.0 / s, 0.0),
        ], dtype=np.complex128),
        1e-14,
        False,
    ))
    return cases


def _random_monic_batch(n: int, seed: int = 12345, dtype=np.float64):
    """Generate a mixed batch of 4-real, 2R+2C, and 4C quartics with known roots."""
    rng = np.random.default_rng(seed)
    a = np.empty(n, dtype=dtype)
    b = np.empty(n, dtype=dtype)
    c = np.empty(n, dtype=dtype)
    d = np.empty(n, dtype=dtype)
    exact = np.empty((n, 4), dtype=np.complex128)
    expected_nreal = np.empty(n, dtype=np.int32)

    for i in range(n):
        kind = i % 3
        if kind == 0:
            # 4 distinct real roots
            r = rng.uniform(-5.0, 5.0, size=4)
            rc = r.astype(np.complex128)
            expected_nreal[i] = 4
        elif kind == 1:
            # 2 real + 2 complex conjugate roots (imag well away from 0)
            r0, r1 = rng.uniform(-5.0, 5.0, size=2)
            x = rng.uniform(-5.0, 5.0)
            y = rng.uniform(0.25, 5.0)
            rc = np.array([r0, r1, complex(x, y), complex(x, -y)], dtype=np.complex128)
            expected_nreal[i] = 2
        else:
            # 4 complex roots (2 conjugate pairs, imag well away from 0)
            x1, x2 = rng.uniform(-5.0, 5.0, size=2)
            y1, y2 = rng.uniform(0.25, 5.0, size=2)
            rc = np.array(
                [complex(x1, y1), complex(x1, -y1), complex(x2, y2), complex(x2, -y2)],
                dtype=np.complex128,
            )
            expected_nreal[i] = 0

        exact[i] = rc
        poly = np.poly(rc).real
        a[i] = dtype(poly[1])
        b[i] = dtype(poly[2])
        c[i] = dtype(poly[3])
        d[i] = dtype(poly[4])

    return a, b, c, d, exact, expected_nreal


# ============================================================================
# 1. Capabilities & Standalone DLL Loading
# ============================================================================

def test_capabilities_sanity():
    caps = quarticpp.capabilities()
    expected_keys = {
        "avx2",
        "fma",
        "openmp",
        "max_threads",
        "has_cmplx_batch",
        "has_warm_batch",
    }
    assert set(caps.keys()) == expected_keys
    assert isinstance(caps["avx2"], bool)
    assert isinstance(caps["fma"], bool)
    assert isinstance(caps["openmp"], bool)
    assert isinstance(caps["max_threads"], int)
    assert isinstance(caps["has_cmplx_batch"], bool)
    assert isinstance(caps["has_warm_batch"], bool)
    assert caps["has_cmplx_batch"] is True
    assert caps["has_warm_batch"] is True
    assert caps["max_threads"] >= 1
    if not caps["openmp"]:
        assert caps["max_threads"] == 1
    # Returning a fresh dict ensures caller mutation cannot corrupt internal state
    caps["avx2"] = not caps["avx2"]
    assert quarticpp.capabilities()["avx2"] != caps["avx2"]


def test_import_without_mingw_in_path():
    """Verify the shared library loads cleanly in a fresh Python process without MinGW in PATH."""
    env = os.environ.copy()
    path_sep = os.pathsep
    orig_path = env.get("PATH", "")
    # Strip any compiler/MinGW/MSYS/Qt toolchain entries from PATH
    filtered = [
        entry
        for entry in orig_path.split(path_sep)
        if not any(tok in entry.lower() for tok in ("mingw", "msys", "cygwin", "qt\\tools", "llvm"))
    ]
    if platform.system().lower() == "windows":
        # Keep only Windows system directories + Python directory
        sys_root = os.environ.get("SystemRoot", r"C:\Windows")
        py_dir = str(Path(sys.executable).resolve().parent)
        env["PATH"] = path_sep.join([py_dir, os.path.join(sys_root, "System32"), sys_root])
    else:
        env["PATH"] = path_sep.join(filtered)

    env["PYTHONPATH"] = str(PYTHON_DIR)
    code = (
        "import numpy as np, quarticpp; "
        "c = quarticpp.capabilities(); "
        "r = quarticpp.solve_batch(np.array([-10.0]), np.array([35.0]), "
        "np.array([-50.0]), np.array([24.0])); "
        "assert r.shape == (1, 4); "
        "assert np.allclose(np.sort(r[0].real), [1.0, 2.0, 3.0, 4.0], atol=1e-12); "
        "print('OK', c)"
    )
    res = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"Standalone import failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert res.stdout.strip().startswith("OK ")


# ============================================================================
# 2. All 24 ACM TOMS Table 1 Benchmark Cases
# ============================================================================

def test_toms_table1_all_24_cases():
    cases = _build_table1_24_cases()
    assert len(cases) == 24

    a = np.array([c[1][0] for c in cases], dtype=np.float64)
    b = np.array([c[1][1] for c in cases], dtype=np.float64)
    c = np.array([c[1][2] for c in cases], dtype=np.float64)
    d = np.array([c[1][3] for c in cases], dtype=np.float64)

    for omp in (False, True):
        roots = quarticpp.solve_batch(a, b, c, d, omp=omp, min_chunk=8)
        assert roots.shape == (24, 4)
        assert roots.dtype == np.complex128
        assert np.all(np.isfinite(roots))

        for idx, (case_id, coeffs, expected, tol, check_vieta) in enumerate(cases):
            err = _max_root_rel_error(roots[idx], expected)
            assert err <= tol, f"Table 1 Case {case_id} (omp={omp}): rel err {err:.3e} > tol {tol:.3e}"
            if check_vieta:
                verr = _vieta_rel_error(*coeffs, roots[idx])
                assert verr <= 1e-11, f"Table 1 Case {case_id}: Vieta err {verr:.3e}"


# ============================================================================
# 3. Degenerate & Extreme Edge Cases
# ============================================================================

def test_degenerate_and_extreme_cases():
    edge_cases = [
        # d == 0: x(x-1)(x-2)(x-3)
        ("d0_real", (-6.0, 11.0, -6.0, 0.0), [0, 1, 2, 3], 1e-13),
        # x^4 == 0
        ("x4_zero", (0.0, 0.0, 0.0, 0.0), [0, 0, 0, 0], 0.0),
        # (x^2 + 1)^2
        ("double_imag", (0.0, 2.0, 0.0, 1.0), [1j, 1j, -1j, -1j], 1e-14),
        # (x - 1)^4 quadruple root
        ("quadruple_1", (-4.0, 6.0, -4.0, 1.0), [1, 1, 1, 1], 1e-4),
        # (x^2 - 1)^2
        ("double_real", (0.0, -2.0, 0.0, 1.0), [1, 1, -1, -1], 1e-13),
        # d == 0 with complex pair: x(x+5)(x^2+4)
        ("d0_cmplx", (5.0, 4.0, 20.0, 0.0), [0, -5, 2j, -2j], 1e-13),
        # Biquadratic 4 real: (x^2 - 1)(x^2 - 4)
        ("biquad_real", (0.0, -5.0, 0.0, 4.0), [1, -1, 2, -2], 1e-14),
        # Biquadratic 4 imag: (x^2 + 1)(x^2 + 4)
        ("biquad_imag", (0.0, 5.0, 0.0, 4.0), [1j, -1j, 2j, -2j], 1e-14),
        # Biquadratic x^4 + 4 = 0
        ("biquad_cmplx", (0.0, 0.0, 0.0, 4.0), [1 + 1j, 1 - 1j, -1 + 1j, -1 - 1j], 1e-14),
        # Extreme 1e150 biquadratic: (x^2 - 1e150)(x^2 - 1e100)
        ("extreme_1e150_biquad", (0.0, -1e150, 0.0, 1e250), [1e75, -1e75, 1e50, -1e50], 1e-13),
        # Extreme 1e150 spread roots: (x - 1e150)(x - 1e148)(x - 10)(x - 1)
        ("extreme_1e150_spread", (-1.01e150, 1e298, -1.1e299, 1e299), [1e150, 1e148, 10.0, 1.0], 1e-13),
        # Extreme d == 0: x(x^3 - 1e306)
        ("extreme_d0", (0.0, 0.0, -1e306, 0.0),
         [0.0, 1e102, complex(-0.5e102, 0.86602540378443864676e102),
          complex(-0.5e102, -0.86602540378443864676e102)], 1e-13),
        # Double zero + quadratic: x^2(x-3)(x+7)
        ("double_zero", (4.0, -21.0, 0.0, 0.0), [0, 0, 3, -7], 1e-14),
    ]

    a = np.array([e[1][0] for e in edge_cases], dtype=np.float64)
    b = np.array([e[1][1] for e in edge_cases], dtype=np.float64)
    c = np.array([e[1][2] for e in edge_cases], dtype=np.float64)
    d = np.array([e[1][3] for e in edge_cases], dtype=np.float64)

    roots = quarticpp.solve_batch(a, b, c, d, omp=False)
    assert np.all(np.isfinite(roots))
    for i, (name, _, exp_list, tol) in enumerate(edge_cases):
        exp = np.array(exp_list, dtype=np.complex128)
        err = _max_root_rel_error(roots[i], exp)
        assert err <= tol, f"Edge case {name}: rel err {err:.3e} > tol {tol:.3e}"


# ============================================================================
# 4. Arbitrary Sizes, Views, Zero-Copy In-Place, OMP Bit-Identity
# ============================================================================

@pytest.mark.parametrize("n", [0, 1, 2, 3, 4, 7, 8, 9, 64, 65, 10000])
def test_arbitrary_sizes_fp64_fp32_real_and_poly(n: int):
    a64, b64, c64, d64, exact, exp_nreal = _random_monic_batch(n, seed=100 + n, dtype=np.float64)

    # FP64 solve_batch
    r64 = quarticpp.solve_batch(a64, b64, c64, d64, omp=True, min_chunk=64)
    assert r64.shape == (n, 4)
    assert r64.dtype == np.complex128
    assert np.all(np.isfinite(r64))

    # FP64 solve_batch_real
    rr, nr = quarticpp.solve_batch_real(a64, b64, c64, d64, omp=True, min_chunk=64)
    assert rr.shape == (n, 4)
    assert rr.dtype == np.float64
    assert nr.shape == (n,)
    assert nr.dtype == np.int32

    # FP32 solve_batch
    a32, b32, c32, d32 = (x.astype(np.float32) for x in (a64, b64, c64, d64))
    r32 = quarticpp.solve_batch(a32, b32, c32, d32, omp=True, min_chunk=64)
    assert r32.shape == (n, 4)
    assert r32.dtype == np.complex64
    assert np.all(np.isfinite(r32))

    # solve_poly (monic (N, 4) and general (N, 5))
    monic_mat = np.column_stack([a64, b64, c64, d64]) if n > 0 else np.empty((0, 4), dtype=np.float64)
    r_monic = quarticpp.solve_poly(monic_mat, omp=True, min_chunk=64)
    assert r_monic.shape == (n, 4)
    assert np.array_equal(r_monic, r64)

    # Spot-check accuracy on all items for small N, and sample for N=10000
    check_indices = range(n) if n <= 100 else range(0, n, 100)
    for i in check_indices:
        err64 = _max_root_rel_error(r64[i], exact[i])
        assert err64 < 1e-10, f"n={n}, i={i}: FP64 err {err64:.3e}"
        assert nr[i] == exp_nreal[i], f"n={n}, i={i}: nreal={nr[i]} != {exp_nreal[i]}"
        if nr[i] > 0:
            real_ref = np.sort(exact[i][np.abs(exact[i].imag) == 0.0].real)
            real_got = np.sort(rr[i, : nr[i]])
            assert np.allclose(real_got, real_ref, rtol=1e-10, atol=1e-10)
        # FP32 Vieta residual check
        verr32 = _vieta_rel_error(float(a32[i]), float(b32[i]), float(c32[i]), float(d32[i]), r32[i].astype(np.complex128))
        assert verr32 < 1e-4, f"n={n}, i={i}: FP32 Vieta err {verr32:.3e}"


def test_non_contiguous_strided_views():
    a, b, c, d, _, _ = _random_monic_batch(64, seed=777)
    ref = quarticpp.solve_batch(a[::2].copy(), b[::2].copy(), c[::2].copy(), d[::2].copy(), omp=False)
    got = quarticpp.solve_batch(a[::2], b[::2], c[::2], d[::2], omp=False)
    assert not a[::2].flags.c_contiguous
    assert np.array_equal(got, ref)

    # Reversed views (negative stride)
    ref_rev = quarticpp.solve_batch(a[::-1].copy(), b[::-1].copy(), c[::-1].copy(), d[::-1].copy(), omp=False)
    got_rev = quarticpp.solve_batch(a[::-1], b[::-1], c[::-1], d[::-1], omp=False)
    assert np.array_equal(got_rev, ref_rev)


def test_zero_copy_inplace_outputs():
    n = 129
    a64, b64, c64, d64, _, _ = _random_monic_batch(n, seed=2026)

    # FP64 solve_batch zero-copy
    ref64 = quarticpp.solve_batch(a64, b64, c64, d64, omp=False)
    out_re = np.empty((4, n), dtype=np.float64)
    out_im = np.empty((4, n), dtype=np.float64)
    re_ptr, im_ptr = out_re.ctypes.data, out_im.ctypes.data
    ret_re, ret_im = quarticpp.solve_batch(
        a64, b64, c64, d64, omp=False, out_re=out_re, out_im=out_im
    )
    assert ret_re is out_re and ret_im is out_im
    assert ret_re.ctypes.data == re_ptr and ret_im.ctypes.data == im_ptr
    assert np.array_equal(ret_re.T, ref64.real)
    assert np.array_equal(ret_im.T, ref64.imag)

    # Single combined (8, N) buffer split into non-overlapping [:4] and [4:] slices
    buf = np.empty((8, n), dtype=np.float64)
    s_re, s_im = quarticpp.solve_batch(
        a64, b64, c64, d64, omp=False, out_re=buf[:4], out_im=buf[4:]
    )
    assert np.array_equal(s_re, out_re)
    assert np.array_equal(s_im, out_im)

    # FP32 solve_batch zero-copy
    a32, b32, c32, d32 = (x.astype(np.float32) for x in (a64, b64, c64, d64))
    ref32 = quarticpp.solve_batch(a32, b32, c32, d32, omp=False)
    out_re32 = np.empty((4, n), dtype=np.float32)
    out_im32 = np.empty((4, n), dtype=np.float32)
    ret_re32, ret_im32 = quarticpp.solve_batch(
        a32, b32, c32, d32, omp=False, out_re=out_re32, out_im=out_im32
    )
    assert ret_re32 is out_re32 and ret_im32 is out_im32
    assert np.array_equal(ret_re32.T, ref32.real)
    assert np.array_equal(ret_im32.T, ref32.imag)

    # FP64 solve_batch_real zero-copy
    ref_rr, ref_nr = quarticpp.solve_batch_real(a64, b64, c64, d64, omp=False)
    out_rr = np.empty((4, n), dtype=np.float64)
    out_nr = np.empty((n,), dtype=np.int32)
    ret_rr, ret_nr = quarticpp.solve_batch_real(
        a64, b64, c64, d64, omp=False, out_roots=out_rr, out_nreal=out_nr
    )
    assert ret_rr is out_rr and ret_nr is out_nr
    assert np.array_equal(ret_rr.T, ref_rr)
    assert np.array_equal(ret_nr, ref_nr)

    # Zero-copy with N == 0
    z = np.empty((0,), dtype=np.float64)
    zre = np.empty((4, 0), dtype=np.float64)
    zim = np.empty((4, 0), dtype=np.float64)
    r_zre, r_zim = quarticpp.solve_batch(z, z, z, z, out_re=zre, out_im=zim)
    assert r_zre is zre and r_zim is zim


def test_omp_vs_serial_bit_identical():
    n = 10000
    a64, b64, c64, d64, _, _ = _random_monic_batch(n, seed=999)

    r64_serial = quarticpp.solve_batch(a64, b64, c64, d64, omp=False)
    r64_omp = quarticpp.solve_batch(a64, b64, c64, d64, omp=True, min_chunk=256)
    assert np.array_equal(r64_serial, r64_omp)

    rr_serial, nr_serial = quarticpp.solve_batch_real(a64, b64, c64, d64, omp=False)
    rr_omp, nr_omp = quarticpp.solve_batch_real(a64, b64, c64, d64, omp=True, min_chunk=256)
    assert np.array_equal(nr_serial, nr_omp)
    for i in range(n):
        k = nr_serial[i]
        assert np.array_equal(rr_serial[i, :k], rr_omp[i, :k])

    a32, b32, c32, d32 = (x.astype(np.float32) for x in (a64, b64, c64, d64))
    r32_serial = quarticpp.solve_batch(a32, b32, c32, d32, omp=False)
    r32_omp = quarticpp.solve_batch(a32, b32, c32, d32, omp=True, min_chunk=256)
    assert np.array_equal(r32_serial, r32_omp)


# ============================================================================
# 5. Differential Verification Against numpy.roots & Vieta Residuals
# ============================================================================

def test_differential_against_np_roots_and_solve_poly():
    n = 250
    rng = np.random.default_rng(4242)
    # General non-monic quartics [c4, c3, c2, c1, c0] with c4 bounded away from 0
    c4 = rng.choice([-1.0, 1.0], size=n) * rng.uniform(0.2, 50.0, size=n)
    c3 = rng.uniform(-20.0, 20.0, size=n)
    c2 = rng.uniform(-20.0, 20.0, size=n)
    c1 = rng.uniform(-20.0, 20.0, size=n)
    c0 = rng.uniform(-20.0, 20.0, size=n)
    polys = np.column_stack([c4, c3, c2, c1, c0])

    got = quarticpp.solve_poly(polys, omp=True, min_chunk=32)
    assert got.shape == (n, 4)
    assert got.dtype == np.complex128

    for i in range(n):
        ref = np.roots(polys[i])
        err = _max_root_rel_error(got[i], ref)
        assert err < 1e-10, f"poly {i}: mismatch vs np.roots {err:.3e}"
        verr = _vieta_rel_error(
            polys[i, 1] / polys[i, 0],
            polys[i, 2] / polys[i, 0],
            polys[i, 3] / polys[i, 0],
            polys[i, 4] / polys[i, 0],
            got[i],
        )
        assert verr < 1e-11, f"poly {i}: Vieta residual {verr:.3e}"

    # Also test float32 solve_poly (both general and monic)
    polys32 = polys.astype(np.float32)
    got32 = quarticpp.solve_poly(polys32, omp=False)
    assert got32.shape == (n, 4)
    assert got32.dtype == np.complex64
    for i in range(0, n, 10):
        ref = np.roots(polys32[i].astype(np.float64))
        err = _max_root_rel_error(got32[i].astype(np.complex128), ref)
        assert err < 1e-4, f"poly32 {i}: mismatch vs np.roots {err:.3e}"


# ============================================================================
# 6. Input Validation & Extension Stub Tests
# ============================================================================

def test_input_validation_errors():
    ok = np.ones(4, dtype=np.float64)
    short = np.ones(3, dtype=np.float64)
    ok32 = np.ones(4, dtype=np.float32)

    # Length mismatch -> ValueError
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, short, ok, ok)
    with pytest.raises(ValueError):
        quarticpp.solve_batch_real(ok, ok, short, ok)

    # Non-1D -> ValueError
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok.reshape(2, 2), ok, ok, ok)

    # Unsupported dtypes -> TypeError
    with pytest.raises(TypeError):
        quarticpp.solve_batch(np.ones(4, dtype=np.int64), ok, ok, ok)
    with pytest.raises(TypeError):
        quarticpp.solve_batch(
            np.ones(4, dtype=np.complex128),
            np.ones(4, dtype=np.complex128),
            np.ones(4, dtype=np.complex128),
            np.ones(4, dtype=np.complex128),
        )
    # Mixed float64 / float32 -> TypeError
    with pytest.raises(TypeError):
        quarticpp.solve_batch(ok, ok32, ok, ok)
    # float32 into solve_batch_real (FP64 only) -> TypeError
    with pytest.raises(TypeError):
        quarticpp.solve_batch_real(ok32, ok32, ok32, ok32)

    # Invalid out_re / out_im combinations
    out_re = np.empty((4, 4), dtype=np.float64)
    out_im = np.empty((4, 4), dtype=np.float64)
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, ok, ok, ok, out_re=out_re)
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, ok, ok, ok, out_im=out_im)
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, ok, ok, ok, out_re=out_re, out_im=out_re)  # overlap
    with pytest.raises(ValueError):
        quarticpp.solve_batch(
            ok, ok, ok, ok,
            out_re=np.empty((4, 5), dtype=np.float64),
            out_im=out_im,
        )
    with pytest.raises(TypeError):
        quarticpp.solve_batch(
            ok, ok, ok, ok,
            out_re=np.empty((4, 4), dtype=np.float32),
            out_im=out_im,
        )
    with pytest.raises(ValueError):
        quarticpp.solve_batch(
            ok, ok, ok, ok,
            out_re=np.asfortranarray(out_re),
            out_im=out_im,
        )
    ro = out_re.copy()
    ro.setflags(write=False)
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, ok, ok, ok, out_re=ro, out_im=out_im)

    # Invalid out_roots / out_nreal
    with pytest.raises(ValueError):
        quarticpp.solve_batch_real(ok, ok, ok, ok, out_roots=out_re)
    with pytest.raises(TypeError):
        quarticpp.solve_batch_real(
            ok, ok, ok, ok,
            out_roots=out_re,
            out_nreal=np.empty((4,), dtype=np.int64),
        )

    # Invalid min_chunk
    with pytest.raises(ValueError):
        quarticpp.solve_batch(ok, ok, ok, ok, min_chunk=-1)
    with pytest.raises(TypeError):
        quarticpp.solve_batch(ok, ok, ok, ok, min_chunk=True)

    # solve_poly validation
    with pytest.raises(ValueError):
        quarticpp.solve_poly(np.ones((4,), dtype=np.float64))  # 1D
    with pytest.raises(ValueError):
        quarticpp.solve_poly(np.ones((4, 3), dtype=np.float64))  # wrong cols
    with pytest.raises(ValueError):
        quarticpp.solve_poly(np.ones((4, 6), dtype=np.float64))  # wrong cols
    with pytest.raises(TypeError):
        quarticpp.solve_poly(np.ones((4, 5), dtype=np.int64))
    # Leading coefficient c4 == 0 -> ValueError
    bad_polys = np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 2.0, 3.0, 4.0]])
    with pytest.raises(ValueError):
        quarticpp.solve_poly(bad_polys)


def test_extension_hooks_and_warm_hints():
    caps = quarticpp.capabilities()
    assert caps["has_cmplx_batch"] is True
    assert caps["has_warm_batch"] is True

    hints = quarticpp.WarmHints.empty(4)
    assert hints.aq.shape == (4,) and hints.aq.dtype == np.float64
    assert hints.bq.shape == (4,) and hints.bq.dtype == np.float64
    assert hints.cq.shape == (4,) and hints.cq.dtype == np.float64
    assert hints.dq.shape == (4,) and hints.dq.dtype == np.float64
    assert hints.valid.shape == (4,) and hints.valid.dtype == np.uint8
    assert np.all(hints.valid == 0)

    with pytest.raises(ValueError):
        quarticpp.WarmHints.empty(-1)
    with pytest.raises(ValueError):
        quarticpp.WarmHints.empty(True)


# ============================================================================
# 7. Complex-Coefficient SIMD Batch (#3) Tests
# ============================================================================

def _random_cmplx_monic_batch(n: int, seed: int = 31415, scale: float = 2.0):
    """Generate monic complex-coefficient quartics with known complex roots."""
    rng = np.random.default_rng(seed)
    a = np.empty(n, dtype=np.complex128)
    b = np.empty(n, dtype=np.complex128)
    c = np.empty(n, dtype=np.complex128)
    d = np.empty(n, dtype=np.complex128)
    exact = np.empty((n, 4), dtype=np.complex128)
    for i in range(n):
        re = rng.uniform(-scale, scale, size=4)
        im = rng.uniform(-scale, scale, size=4)
        rc = re + 1j * im
        exact[i] = rc
        poly = np.poly(rc)
        a[i] = poly[1]
        b[i] = poly[2]
        c[i] = poly[3]
        d[i] = poly[4]
    return a, b, c, d, exact


def _cmplx_vieta_rel_error(a: complex, b: complex, c: complex, d: complex, roots: np.ndarray) -> float:
    r0, r1, r2, r3 = roots
    ra = -(r0 + r1 + r2 + r3)
    rb = r0 * r1 + (r0 + r1) * (r2 + r3) + r2 * r3
    rc = -r0 * r1 * (r2 + r3) - r2 * r3 * (r0 + r1)
    rd = r0 * r1 * r2 * r3

    def rel(got: complex, ref: complex) -> float:
        denom = abs(ref)
        return abs(got - ref) if denom == 0.0 else abs(got - ref) / denom

    return max(rel(ra, a), rel(rb, b), rel(rc, c), rel(rd, d))


@pytest.mark.parametrize("n", [0, 1, 2, 3, 4, 7, 8, 65, 1025])
def test_cmplx_batch_sizes_omp_and_zero_copy(n: int):
    a, b, c, d, exact = _random_cmplx_monic_batch(n, seed=500 + n)

    r_serial = quarticpp.solve_batch_cmplx(a, b, c, d, omp=False)
    r_omp = quarticpp.solve_batch_cmplx(a, b, c, d, omp=True, min_chunk=64)
    assert r_serial.shape == (n, 4)
    assert r_serial.dtype == np.complex128
    assert np.all(np.isfinite(r_serial))
    assert np.array_equal(r_serial, r_omp)

    # Zero-copy SoA output
    out_re = np.empty((4, n), dtype=np.float64)
    out_im = np.empty((4, n), dtype=np.float64)
    re_ptr, im_ptr = out_re.ctypes.data, out_im.ctypes.data
    ret_re, ret_im = quarticpp.solve_batch_cmplx(
        a, b, c, d, omp=True, min_chunk=64, out_re=out_re, out_im=out_im
    )
    assert ret_re is out_re and ret_im is out_im
    assert ret_re.ctypes.data == re_ptr and ret_im.ctypes.data == im_ptr
    assert np.array_equal(ret_re.T, r_serial.real)
    assert np.array_equal(ret_im.T, r_serial.imag)

    check_indices = range(n) if n <= 100 else range(0, n, 25)
    for i in check_indices:
        err = _max_root_rel_error(r_serial[i], exact[i])
        assert err < 1e-10, f"cmplx n={n}, i={i}: err {err:.3e}"


def test_cmplx_batch_strided_differential_vs_np_roots_and_edge_cases():
    # Non-contiguous strided & reversed views
    a, b, c, d, _ = _random_cmplx_monic_batch(64, seed=909)
    assert not a[::2].flags.c_contiguous
    assert np.array_equal(
        quarticpp.solve_batch_cmplx(a[::2], b[::2], c[::2], d[::2], omp=False),
        quarticpp.solve_batch_cmplx(a[::2].copy(), b[::2].copy(), c[::2].copy(), d[::2].copy(), omp=False),
    )
    assert np.array_equal(
        quarticpp.solve_batch_cmplx(a[::-1], b[::-1], c[::-1], d[::-1], omp=False),
        quarticpp.solve_batch_cmplx(a[::-1].copy(), b[::-1].copy(), c[::-1].copy(), d[::-1].copy(), omp=False),
    )

    # Differential against np.roots + complex Vieta on random complex coefficients
    rng = np.random.default_rng(202612)
    n = 200
    ar = rng.uniform(-5.0, 5.0, size=n) + 1j * rng.uniform(-5.0, 5.0, size=n)
    br = rng.uniform(-5.0, 5.0, size=n) + 1j * rng.uniform(-5.0, 5.0, size=n)
    cr = rng.uniform(-5.0, 5.0, size=n) + 1j * rng.uniform(-5.0, 5.0, size=n)
    dr = rng.uniform(-5.0, 5.0, size=n) + 1j * rng.uniform(-5.0, 5.0, size=n)

    got = quarticpp.solve_batch_cmplx(ar, br, cr, dr, omp=True, min_chunk=32)
    assert np.all(np.isfinite(got))
    for i in range(n):
        ref = np.roots([1.0 + 0.0j, ar[i], br[i], cr[i], dr[i]])
        err = _max_root_rel_error(got[i], ref)
        assert err < 1e-10, f"cmplx diff i={i}: err {err:.3e}"
        verr = _cmplx_vieta_rel_error(ar[i], br[i], cr[i], dr[i], got[i])
        assert verr < 1e-11, f"cmplx Vieta i={i}: verr {verr:.3e}"

    # Complex edge cases (degenerate, biquadratic, double roots, extreme 1e150)
    edge_roots = [
        ("x4_zero", np.array([0j, 0j, 0j, 0j]), 0.0),
        ("d0_cmplx", np.array([0j, 1 + 2j, -3 + 4j, 5 - 1j]), 1e-12),
        ("biquad_cmplx", np.array([1 + 1j, -1 - 1j, 2 - 3j, -2 + 3j]), 1e-12),
        ("double_cmplx", np.array([1 + 2j, 1 + 2j, -3 + 4j, -3 + 4j]), 1e-6),
    ]
    ea, eb, ec, ed = [], [], [], []
    for _, rs, _ in edge_roots:
        p = np.poly(rs)
        ea.append(p[1])
        eb.append(p[2])
        ec.append(p[3])
        ed.append(p[4])
    # Also add extreme 1e150 complex biquadratic: (x^2 - 1e150*i)(x^2 - 1e100)
    ea.append(0j)
    eb.append(-(1e150j + 1e100))
    ec.append(0j)
    ed.append(1e250j)

    r_edge = quarticpp.solve_batch_cmplx(
        np.array(ea, dtype=np.complex128),
        np.array(eb, dtype=np.complex128),
        np.array(ec, dtype=np.complex128),
        np.array(ed, dtype=np.complex128),
        omp=False,
    )
    assert np.all(np.isfinite(r_edge))
    for idx, (name, rs, tol) in enumerate(edge_roots):
        err = _max_root_rel_error(r_edge[idx], rs)
        assert err <= tol, f"cmplx edge {name}: err {err:.3e} > tol {tol:.3e}"
    # Extreme 1e150 lane: roots are +-sqrt(i)*1e75, +-1e50
    s75 = np.sqrt(0.5) * 1e75 * (1.0 + 1.0j)
    exp_ext = np.array([s75, -s75, 1e50 + 0j, -1e50 + 0j], dtype=np.complex128)
    assert _max_root_rel_error(r_edge[4], exp_ext) < 1e-12


def test_cmplx_batch_validation_errors():
    ok = np.ones(4, dtype=np.complex128)
    short = np.ones(3, dtype=np.complex128)
    f64 = np.ones(4, dtype=np.float64)
    c64 = np.ones(4, dtype=np.complex64)

    with pytest.raises(ValueError):
        quarticpp.solve_batch_cmplx(ok, short, ok, ok)
    with pytest.raises(ValueError):
        quarticpp.solve_batch_cmplx(ok.reshape(2, 2), ok, ok, ok)
    with pytest.raises(TypeError):
        quarticpp.solve_batch_cmplx(f64, f64, f64, f64)
    with pytest.raises(TypeError):
        quarticpp.solve_batch_cmplx(c64, c64, c64, c64)
    with pytest.raises(ValueError):
        quarticpp.solve_batch_cmplx(ok, ok, ok, ok, min_chunk=-1)

    out_re = np.empty((4, 4), dtype=np.float64)
    out_im = np.empty((4, 4), dtype=np.float64)
    with pytest.raises(ValueError):
        quarticpp.solve_batch_cmplx(ok, ok, ok, ok, out_re=out_re)
    with pytest.raises(ValueError):
        quarticpp.solve_batch_cmplx(ok, ok, ok, ok, out_re=out_re, out_im=out_re)
    with pytest.raises(TypeError):
        quarticpp.solve_batch_cmplx(
            ok, ok, ok, ok, out_re=np.empty((4, 4), dtype=np.float32), out_im=out_im
        )


# ============================================================================
# 8. Vectorized Warm-Start Batch (#4) Tests
# ============================================================================

def _copy_hints(h: quarticpp.WarmHints) -> quarticpp.WarmHints:
    return quarticpp.WarmHints(
        h.aq.copy(), h.bq.copy(), h.cq.copy(), h.dq.copy(), h.valid.copy()
    )


def test_warm_batch_perturbation_sweep_and_hits():
    n = 512
    a, b, c, d, _, _ = _random_monic_batch(n, seed=4040)

    # Cold solve populates hints in-place with 0 warm hits
    base_hints = quarticpp.WarmHints.empty(n)
    r_cold, cold_hits = quarticpp.solve_batch_warm(a, b, c, d, base_hints, omp=False)
    assert cold_hits == 0
    assert r_cold.shape == (n, 4) and r_cold.dtype == np.complex128
    assert np.all(base_hints.valid == 1)

    ref_cold = quarticpp.solve_batch(a, b, c, d, omp=False)
    for i in range(0, n, 8):
        assert _max_root_rel_error(r_cold[i], ref_cold[i]) < 1e-11

    rng = np.random.default_rng(4041)
    for delta, min_hit_rate in ((1e-8, 0.99), (1e-6, 0.98), (1e-4, 0.90), (1e-2, 0.60)):
        pa = a * (1.0 + delta * rng.uniform(-1.0, 1.0, size=n))
        pb = b * (1.0 + delta * rng.uniform(-1.0, 1.0, size=n))
        pc = c * (1.0 + delta * rng.uniform(-1.0, 1.0, size=n))
        pd = d * (1.0 + delta * rng.uniform(-1.0, 1.0, size=n))

        ref = quarticpp.solve_batch(pa, pb, pc, pd, omp=False)

        h_ser = _copy_hints(base_hints)
        r_ser, hits_ser = quarticpp.solve_batch_warm(pa, pb, pc, pd, h_ser, omp=False)
        h_omp = _copy_hints(base_hints)
        r_omp, hits_omp = quarticpp.solve_batch_warm(
            pa, pb, pc, pd, h_omp, omp=True, min_chunk=64
        )

        assert hits_ser == hits_omp
        assert hits_ser / n >= min_hit_rate, f"delta={delta}: hit rate {hits_ser / n:.3f} < {min_hit_rate}"
        assert np.all(np.isfinite(r_ser)) and np.all(np.isfinite(r_omp))
        for i in range(0, n, 8):
            assert _max_root_rel_error(r_ser[i], ref[i]) < 1e-10
            assert _max_root_rel_error(r_omp[i], ref[i]) < 1e-10


def test_try_solve_batch_warm_untouched_misses_and_omp():
    n = 257
    a, b, c, d, _, _ = _random_monic_batch(n, seed=7070)

    # Seed valid hints from base batch
    hints_seed = quarticpp.WarmHints.empty(n)
    _, cold_hits = quarticpp.solve_batch_warm(a, b, c, d, hints_seed, omp=False)
    assert cold_hits == 0

    # Perturb slightly and inject cold, stale, and NaN hint lanes
    rng = np.random.default_rng(7071)
    pa = a * (1.0 + 1e-6 * rng.uniform(-1.0, 1.0, size=n))
    pb = b * (1.0 + 1e-6 * rng.uniform(-1.0, 1.0, size=n))
    pc = c * (1.0 + 1e-6 * rng.uniform(-1.0, 1.0, size=n))
    pd = d * (1.0 + 1e-6 * rng.uniform(-1.0, 1.0, size=n))

    for i in range(n):
        if i % 7 == 0:
            hints_seed.valid[i] = 0  # cold
        elif i % 11 == 0:
            hints_seed.aq[i] = 123.0
            hints_seed.bq[i] = -456.0  # stale
        elif i % 19 == 0:
            hints_seed.cq[i] = np.nan  # NaN

    sentinel = -12345.625
    sentinel_bits = np.float64(sentinel).view(np.uint64)

    def run_try(omp_flag: bool):
        h = _copy_hints(hints_seed)
        h_orig = _copy_hints(hints_seed)
        out_re = np.full((4, n), sentinel, dtype=np.float64)
        out_im = np.full((4, n), sentinel, dtype=np.float64)
        out_mask = np.full((n,), 9, dtype=np.uint8)
        re_ptr, im_ptr, m_ptr = out_re.ctypes.data, out_im.ctypes.data, out_mask.ctypes.data

        (ret_re, ret_im), ret_mask, hits = quarticpp.try_solve_batch_warm(
            pa, pb, pc, pd, h,
            omp=omp_flag, min_chunk=32,
            out_re=out_re, out_im=out_im, out_hit_mask=out_mask,
        )
        assert ret_re is out_re and ret_im is out_im and ret_mask is out_mask
        assert ret_re.ctypes.data == re_ptr
        assert ret_im.ctypes.data == im_ptr
        assert ret_mask.ctypes.data == m_ptr
        assert hits == int(ret_mask.sum())
        assert 0 < hits < n

        # Every missed lane must remain bit-for-bit untouched in outputs AND hints
        miss_idx = np.where(ret_mask == 0)[0]
        assert len(miss_idx) > 0
        for idx in miss_idx:
            assert np.all(out_re[:, idx].view(np.uint64) == sentinel_bits)
            assert np.all(out_im[:, idx].view(np.uint64) == sentinel_bits)
            assert h.valid[idx] == h_orig.valid[idx]
            assert h.aq[idx].view(np.uint64) == h_orig.aq[idx].view(np.uint64)
            assert h.bq[idx].view(np.uint64) == h_orig.bq[idx].view(np.uint64)
            assert h.cq[idx].view(np.uint64) == h_orig.cq[idx].view(np.uint64)
            assert h.dq[idx].view(np.uint64) == h_orig.dq[idx].view(np.uint64)
        return out_re, out_im, out_mask, h, hits

    re_s, im_s, mask_s, h_s, hits_s = run_try(False)
    re_o, im_o, mask_o, h_o, hits_o = run_try(True)

    # Serial vs OMP try_solve_batch_warm must be 100% bit-identical
    assert hits_s == hits_o
    assert np.array_equal(mask_s, mask_o)
    assert np.array_equal(re_s.view(np.uint64), re_o.view(np.uint64))
    assert np.array_equal(im_s.view(np.uint64), im_o.view(np.uint64))
    assert np.array_equal(h_s.valid, h_o.valid)

    # Hit lanes match cold solve_batch accurately
    ref = quarticpp.solve_batch(pa, pb, pc, pd, omp=False)
    for idx in np.where(mask_s == 1)[0]:
        got = re_s[:, idx] + 1j * im_s[:, idx]
        assert _max_root_rel_error(got, ref[idx]) < 1e-10


@pytest.mark.parametrize("n", [0, 1, 2, 3, 4, 65, 1025])
def test_warm_batch_sizes_zero_copy_and_continuation(n: int):
    a, b, c, d, exact, _ = _random_monic_batch(n, seed=8181 + n)
    hints = quarticpp.WarmHints.empty(n)
    out_re = np.empty((4, n), dtype=np.float64)
    out_im = np.empty((4, n), dtype=np.float64)
    re_ptr, im_ptr = out_re.ctypes.data, out_im.ctypes.data

    (ret_re, ret_im), hits0 = quarticpp.solve_batch_warm(
        a, b, c, d, hints, omp=True, min_chunk=32, out_re=out_re, out_im=out_im
    )
    assert ret_re is out_re and ret_im is out_im
    assert ret_re.ctypes.data == re_ptr and ret_im.ctypes.data == im_ptr
    assert hits0 == 0

    # Second call on identical coefficients must hit 100% of valid lanes
    roots_warm, hits1 = quarticpp.solve_batch_warm(a, b, c, d, hints, omp=True, min_chunk=32)
    assert roots_warm.shape == (n, 4)
    assert hits1 == int(hints.valid.sum())
    if n > 0:
        assert np.array_equal(roots_warm.real, ret_re.T) or _max_root_rel_error(roots_warm[0], exact[0]) < 1e-10

    # Also test N == 0 for try_solve_batch_warm AoS and zero-copy
    if n == 0:
        z_r, z_m, z_h = quarticpp.try_solve_batch_warm(a, b, c, d, hints, omp=True)
        assert z_r.shape == (0, 4) and z_m.shape == (0,) and z_h == 0


def test_warm_batch_smooth_bifurcation_continuation():
    k = 16
    hints = quarticpp.WarmHints.empty(k)
    total_hits = 0
    idx = np.arange(k, dtype=np.float64)
    for step in range(31):
        t = (-15 + step) * 1e-4 + idx * 5e-5
        aq = np.full(k, -2.0, dtype=np.float64)
        bq = 1.0 + t
        cq = 4.0 + 0.1 * idx
        dq = 5.0 + 0.2 * idx
        a = aq + cq
        b = bq + aq * cq + dq
        c = bq * cq + aq * dq
        d = bq * dq
        roots, hits = quarticpp.solve_batch_warm(a, b, c, d, hints, omp=False)
        assert np.all(np.isfinite(roots))
        if step == 0:
            assert hits == 0
        else:
            assert hits == k
            total_hits += hits
    assert total_hits == 30 * k


def test_warm_batch_validation_errors():
    ok = np.ones(4, dtype=np.float64)
    hints = quarticpp.WarmHints.empty(4)
    bad_hints_len = quarticpp.WarmHints.empty(3)

    with pytest.raises(TypeError):
        quarticpp.solve_batch_warm(ok, ok, ok, ok, "not_hints")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        quarticpp.solve_batch_warm(ok, ok, ok, ok, bad_hints_len)
    with pytest.raises(ValueError):
        quarticpp.try_solve_batch_warm(ok, ok, ok, ok, bad_hints_len)
    with pytest.raises(TypeError):
        bad_valid = quarticpp.WarmHints(
            hints.aq, hints.bq, hints.cq, hints.dq, np.zeros(4, dtype=np.int32)
        )
        quarticpp.solve_batch_warm(ok, ok, ok, ok, bad_valid)
    with pytest.raises(TypeError):
        quarticpp.try_solve_batch_warm(
            ok, ok, ok, ok, hints, out_hit_mask=np.zeros(4, dtype=np.int32)
        )
    with pytest.raises(ValueError):
        quarticpp.try_solve_batch_warm(ok, ok, ok, ok, hints, min_chunk=-1)
