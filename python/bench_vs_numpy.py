#!/usr/bin/env python3
"""Benchmark quarticpp Python/NumPy bindings against numpy.roots.

Compares:
  - numpy.roots loop (`[np.roots(p) for p in polys]`)
  - quarticpp.solve_batch FP64 (1T, omp=False)
  - quarticpp.solve_batch FP64 (MT, omp=True)
  - quarticpp.solve_batch FP64 zero-copy SoA (1T & MT)
  - quarticpp.solve_batch_real FP64 zero-copy SoA (1T & MT)
  - quarticpp.solve_batch FP32 (1T & MT, zero-copy SoA)
  - quarticpp.solve_batch_cmplx FP64 (1T & MT, AoS & zero-copy SoA) vs complex np.roots
  - quarticpp.solve_batch_warm FP64 (1T & MT, zero-copy SoA, delta=1e-6) vs cold solve_batch

across N = 100, 1_000, 10_000, 100_000 (and 1_000_000 for quarticpp).
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time
from typing import Callable, List, Optional, Tuple

import numpy as np

PYTHON_DIR = Path(__file__).resolve().parent
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

import quarticpp


def _generate_batch(n: int, seed: int = 4242) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate Sample B-style quartics (2 real + 2 complex roots)."""
    rng = np.random.default_rng(seed)
    r0 = rng.uniform(-0.5, 0.5, size=n)
    r1 = rng.uniform(-0.5, 0.5, size=n)
    x = rng.uniform(-0.5, 0.5, size=n)
    y = rng.uniform(-0.5, 0.5, size=n)

    # (x - r0)(x - r1) = x^2 + p1*x + q1
    p1 = -(r0 + r1)
    q1 = r0 * r1
    # (x - (x0+iy))(x - (x0-iy)) = x^2 + p2*x + q2
    p2 = -2.0 * x
    q2 = x * x + y * y

    # Product: x^4 + a*x^3 + b*x^2 + c*x + d
    a = np.ascontiguousarray(p1 + p2, dtype=np.float64)
    b = np.ascontiguousarray(q1 + q2 + p1 * p2, dtype=np.float64)
    c = np.ascontiguousarray(p1 * q2 + p2 * q1, dtype=np.float64)
    d = np.ascontiguousarray(q1 * q2, dtype=np.float64)
    return a, b, c, d


def _generate_cmplx_batch(
    n: int, seed: int = 5353
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate complex-coefficient monic quartics from unit-box complex roots."""
    rng = np.random.default_rng(seed)
    z0 = rng.uniform(-0.5, 0.5, size=n) + 1j * rng.uniform(-0.5, 0.5, size=n)
    z1 = rng.uniform(-0.5, 0.5, size=n) + 1j * rng.uniform(-0.5, 0.5, size=n)
    z2 = rng.uniform(-0.5, 0.5, size=n) + 1j * rng.uniform(-0.5, 0.5, size=n)
    z3 = rng.uniform(-0.5, 0.5, size=n) + 1j * rng.uniform(-0.5, 0.5, size=n)

    s1 = z0 + z1
    p1 = z0 * z1
    s2 = z2 + z3
    p2 = z2 * z3
    a = np.ascontiguousarray(-(s1 + s2), dtype=np.complex128)
    b = np.ascontiguousarray(p1 + p2 + s1 * s2, dtype=np.complex128)
    c = np.ascontiguousarray(-(p1 * s2 + p2 * s1), dtype=np.complex128)
    d = np.ascontiguousarray(p1 * p2, dtype=np.complex128)
    return a, b, c, d


def _time_fn(fn: Callable[[], object], warmup: int, repeats: int) -> float:
    """Return median elapsed time in seconds."""
    for _ in range(warmup):
        fn()
    samples: List[float] = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        t1 = time.perf_counter()
        samples.append(t1 - t0)
    return float(np.median(samples))


def _format_row(
    label: str, n: int, sec: float, np_sec: Optional[float]
) -> str:
    ms = sec * 1e3
    ns_per_q = (sec * 1e9) / n
    if np_sec is not None:
        speedup = f"{np_sec / sec:9.1f}x"
    else:
        speedup = "      n/a"
    return f"  {label:<34s} | {ms:9.3f} ms | {ns_per_q:10.2f} ns/q | {speedup}"


def run_benchmark(sizes: List[int], max_numpy_n: int = 100_000) -> None:
    caps = quarticpp.capabilities()
    threads = caps["max_threads"]
    print("quarticpp Python/NumPy Benchmark vs numpy.roots")
    print("=" * 78)
    print(
        f"Capabilities: avx2={caps['avx2']}, fma={caps['fma']}, "
        f"openmp={caps['openmp']}, max_threads={threads}, "
        f"cmplx_batch={caps['has_cmplx_batch']}, warm_batch={caps['has_warm_batch']}"
    )
    print("=" * 78)

    for n in sizes:
        a64, b64, c64, d64 = _generate_batch(n)
        a32 = np.ascontiguousarray(a64, dtype=np.float32)
        b32 = np.ascontiguousarray(b64, dtype=np.float32)
        c32 = np.ascontiguousarray(c64, dtype=np.float32)
        d32 = np.ascontiguousarray(d64, dtype=np.float32)

        out_re64 = np.empty((4, n), dtype=np.float64)
        out_im64 = np.empty((4, n), dtype=np.float64)
        out_rr64 = np.empty((4, n), dtype=np.float64)
        out_nr64 = np.empty((n,), dtype=np.int32)
        out_re32 = np.empty((4, n), dtype=np.float32)
        out_im32 = np.empty((4, n), dtype=np.float32)

        if n <= 1_000:
            warmup, repeats = 3, 15
        elif n <= 10_000:
            warmup, repeats = 2, 9
        elif n <= 100_000:
            warmup, repeats = 2, 7
        else:
            warmup, repeats = 1, 5

        print(f"\nN = {n:,}")
        print(f"  {'Method':<34s} | {'Time (med)':>12s} | {'Throughput':>15s} | {'vs np.roots':>10s}")
        print("  " + "-" * 78)

        np_sec: Optional[float] = None
        if n <= max_numpy_n:
            polys = np.column_stack([np.ones(n, dtype=np.float64), a64, b64, c64, d64])
            np_reps = 5 if n <= 1_000 else (3 if n <= 10_000 else 1)
            np_warm = 1 if n <= 10_000 else 0
            np_sec = _time_fn(lambda: [np.roots(p) for p in polys], warmup=np_warm, repeats=np_reps)
            print(_format_row("numpy.roots (Python loop)", n, np_sec, np_sec))

        t_f64_1t = _time_fn(
            lambda: quarticpp.solve_batch(a64, b64, c64, d64, omp=False),
            warmup, repeats,
        )
        print(_format_row("solve_batch FP64 (1T, AoS)", n, t_f64_1t, np_sec))

        t_f64_mt = _time_fn(
            lambda: quarticpp.solve_batch(a64, b64, c64, d64, omp=True),
            warmup, repeats,
        )
        print(_format_row(f"solve_batch FP64 ({threads}T, AoS)", n, t_f64_mt, np_sec))

        t_f64_zc_1t = _time_fn(
            lambda: quarticpp.solve_batch(
                a64, b64, c64, d64, omp=False, out_re=out_re64, out_im=out_im64
            ),
            warmup, repeats,
        )
        print(_format_row("solve_batch FP64 (1T, 0-copy SoA)", n, t_f64_zc_1t, np_sec))

        t_f64_zc_mt = _time_fn(
            lambda: quarticpp.solve_batch(
                a64, b64, c64, d64, omp=True, out_re=out_re64, out_im=out_im64
            ),
            warmup, repeats,
        )
        print(_format_row(f"solve_batch FP64 ({threads}T, 0-copy SoA)", n, t_f64_zc_mt, np_sec))

        t_real_1t = _time_fn(
            lambda: quarticpp.solve_batch_real(
                a64, b64, c64, d64, omp=False, out_roots=out_rr64, out_nreal=out_nr64
            ),
            warmup, repeats,
        )
        print(_format_row("solve_batch_real FP64 (1T, SoA)", n, t_real_1t, np_sec))

        t_real_mt = _time_fn(
            lambda: quarticpp.solve_batch_real(
                a64, b64, c64, d64, omp=True, out_roots=out_rr64, out_nreal=out_nr64
            ),
            warmup, repeats,
        )
        print(_format_row(f"solve_batch_real FP64 ({threads}T, SoA)", n, t_real_mt, np_sec))

        t_f32_1t = _time_fn(
            lambda: quarticpp.solve_batch(
                a32, b32, c32, d32, omp=False, out_re=out_re32, out_im=out_im32
            ),
            warmup, repeats,
        )
        print(_format_row("solve_batch FP32 (1T, 0-copy SoA)", n, t_f32_1t, np_sec))

        t_f32_mt = _time_fn(
            lambda: quarticpp.solve_batch(
                a32, b32, c32, d32, omp=True, out_re=out_re32, out_im=out_im32
            ),
            warmup, repeats,
        )
        print(_format_row(f"solve_batch FP32 ({threads}T, 0-copy SoA)", n, t_f32_mt, np_sec))

        if caps["has_warm_batch"]:
            # Seed hints from base batch, then benchmark delta=1e-6 perturbation step
            base_hints = quarticpp.WarmHints.empty(n)
            quarticpp.solve_batch_warm(
                a64, b64, c64, d64, base_hints, omp=True, out_re=out_re64, out_im=out_im64
            )
            rng_w = np.random.default_rng(7777 + n)
            delta = 1e-6
            pa = np.ascontiguousarray(a64 * (1.0 + delta * rng_w.uniform(-1.0, 1.0, size=n)))
            pb = np.ascontiguousarray(b64 * (1.0 + delta * rng_w.uniform(-1.0, 1.0, size=n)))
            pc = np.ascontiguousarray(c64 * (1.0 + delta * rng_w.uniform(-1.0, 1.0, size=n)))
            pd = np.ascontiguousarray(d64 * (1.0 + delta * rng_w.uniform(-1.0, 1.0, size=n)))

            def _make_work_hints() -> quarticpp.WarmHints:
                return quarticpp.WarmHints(
                    base_hints.aq.copy(),
                    base_hints.bq.copy(),
                    base_hints.cq.copy(),
                    base_hints.dq.copy(),
                    base_hints.valid.copy(),
                )

            def _time_warm(omp_flag: bool) -> Tuple[float, int]:
                samples_w: List[float] = []
                last_hits = 0
                for _ in range(warmup):
                    wh = _make_work_hints()
                    _, last_hits = quarticpp.solve_batch_warm(
                        pa, pb, pc, pd, wh, omp=omp_flag, out_re=out_re64, out_im=out_im64
                    )
                for _ in range(repeats):
                    wh = _make_work_hints()
                    t0 = time.perf_counter()
                    _, last_hits = quarticpp.solve_batch_warm(
                        pa, pb, pc, pd, wh, omp=omp_flag, out_re=out_re64, out_im=out_im64
                    )
                    t1 = time.perf_counter()
                    samples_w.append(t1 - t0)
                return float(np.median(samples_w)), last_hits

            t_warm_1t, hits_1t = _time_warm(False)
            t_warm_mt, _ = _time_warm(True)
            hit_pct = 100.0 * hits_1t / n
            print(
                _format_row("solve_batch_warm 1e-6 (1T, SoA)", n, t_warm_1t, np_sec)
                + f"  ({t_f64_zc_1t / t_warm_1t:.2f}x vs cold 1T, hit={hit_pct:.1f}%)"
            )
            print(
                _format_row(f"solve_batch_warm 1e-6 ({threads}T, SoA)", n, t_warm_mt, np_sec)
                + f"  ({t_f64_zc_mt / t_warm_mt:.2f}x vs cold {threads}T)"
            )

        if caps["has_cmplx_batch"]:
            ac, bc, cc, dc = _generate_cmplx_batch(n)
            np_cmplx_sec: Optional[float] = None
            if n <= max_numpy_n:
                c_polys = np.column_stack([np.ones(n, dtype=np.complex128), ac, bc, cc, dc])
                np_reps = 5 if n <= 1_000 else (3 if n <= 10_000 else 1)
                np_warm = 1 if n <= 10_000 else 0
                np_cmplx_sec = _time_fn(
                    lambda: [np.roots(p) for p in c_polys], warmup=np_warm, repeats=np_reps
                )
                print(_format_row("numpy.roots complex (loop)", n, np_cmplx_sec, np_cmplx_sec))

            t_cmplx_1t = _time_fn(
                lambda: quarticpp.solve_batch_cmplx(
                    ac, bc, cc, dc, omp=False, out_re=out_re64, out_im=out_im64
                ),
                warmup, repeats,
            )
            print(_format_row("solve_batch_cmplx (1T, 0-copy)", n, t_cmplx_1t, np_cmplx_sec))

            t_cmplx_mt = _time_fn(
                lambda: quarticpp.solve_batch_cmplx(
                    ac, bc, cc, dc, omp=True, out_re=out_re64, out_im=out_im64
                ),
                warmup, repeats,
            )
            print(_format_row(f"solve_batch_cmplx ({threads}T, 0-copy)", n, t_cmplx_mt, np_cmplx_sec))


def main() -> int:
    parser = argparse.ArgumentParser(description="Benchmark quarticpp vs numpy.roots.")
    parser.add_argument(
        "--sizes",
        type=int,
        nargs="+",
        default=[100, 1_000, 10_000, 100_000, 1_000_000],
        help="Batch sizes to benchmark.",
    )
    parser.add_argument(
        "--max-numpy-n",
        type=int,
        default=100_000,
        help="Skip numpy.roots above this batch size.",
    )
    args = parser.parse_args()
    run_benchmark(args.sizes, max_numpy_n=args.max_numpy_n)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
