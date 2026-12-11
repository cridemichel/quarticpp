#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
# Copyright (c) 2026 Cristiano De Michele
# See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

"""Cross-platform builder for the quarticpp C ABI shared library.

Builds `python/quarticpp/_quarticpp.(dll|so|dylib)` from `python/quarticpp_capi.cpp`
using only the C++17 compiler (g++ or clang++) and Python standard library.

Examples:
    python python/build_lib.py
    python python/build_lib.py --portable --no-openmp
    python python/build_lib.py --cxx g++ --verbose
"""

from __future__ import annotations

import argparse
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional, Sequence


PYTHON_DIR = Path(__file__).resolve().parent
REPO_ROOT = PYTHON_DIR.parent
CAPI_SRC = PYTHON_DIR / "quarticpp_capi.cpp"
PKG_DIR = PYTHON_DIR / "quarticpp"


def shared_lib_filename(system: Optional[str] = None) -> str:
    sys_name = (system or platform.system()).lower()
    if sys_name == "windows":
        return "_quarticpp.dll"
    if sys_name == "darwin":
        return "_quarticpp.dylib"
    return "_quarticpp.so"


def detect_compiler(explicit_cxx: Optional[str] = None) -> str:
    if explicit_cxx:
        resolved = shutil.which(explicit_cxx) or explicit_cxx
        if not Path(resolved).exists() and shutil.which(explicit_cxx) is None:
            raise RuntimeError(f"Specified C++ compiler not found: {explicit_cxx}")
        return resolved

    env_cxx = os.environ.get("CXX")
    candidates: List[str] = []
    if env_cxx:
        candidates.append(env_cxx)
    candidates.extend(["g++", "clang++", "c++"])

    for cand in candidates:
        found = shutil.which(cand)
        if found:
            return found

    raise RuntimeError(
        "No C++17 compiler found (checked CXX, g++, clang++, c++). "
        "Install g++/clang++ or pass --cxx <path>."
    )


def _run_probe(cmd: Sequence[str]) -> bool:
    try:
        res = subprocess.run(
            list(cmd),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        return res.returncode == 0
    except OSError:
        return False


def probe_compiler_flag(cxx: str, flags: Sequence[str], code: str = "int main() { return 0; }\n") -> bool:
    with tempfile.TemporaryDirectory(prefix="quarticpp_probe_") as tmpdir:
        tmp = Path(tmpdir)
        src = tmp / "probe.cpp"
        out = tmp / ("probe.exe" if platform.system() == "Windows" else "probe.out")
        src.write_text(code, encoding="utf-8")
        cmd = [cxx, "-std=c++17", *flags, str(src), "-o", str(out)]
        return _run_probe(cmd)


def detect_openmp_flags(cxx: str, sys_name: str) -> List[str]:
    omp_code = (
        "#include <omp.h>\n"
        "int main() { return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    )
    if probe_compiler_flag(cxx, ["-fopenmp"], omp_code):
        return ["-fopenmp"]
    if sys_name == "darwin":
        for extra in (
            ["-Xpreprocessor", "-fopenmp", "-lomp"],
            ["-Xpreprocessor", "-fopenmp", "-I/opt/homebrew/opt/libomp/include",
             "-L/opt/homebrew/opt/libomp/lib", "-lomp"],
            ["-Xpreprocessor", "-fopenmp", "-I/usr/local/opt/libomp/include",
             "-L/usr/local/opt/libomp/lib", "-lomp"],
        ):
            if probe_compiler_flag(cxx, extra, omp_code):
                return list(extra)
    return []


def build(
    *,
    portable: bool = False,
    openmp: bool = True,
    cxx: Optional[str] = None,
    output: Optional[Path] = None,
    strict: bool = True,
    cmplx_batch: Optional[bool] = None,
    warm_batch: Optional[bool] = None,
    verbose: bool = False,
) -> Path:
    sys_name = platform.system().lower()
    compiler = detect_compiler(cxx)

    PKG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = Path(output) if output else (PKG_DIR / shared_lib_filename())
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Auto-detect optional extension headers (#3 and #4) unless explicitly overridden
    has_cmplx = (REPO_ROOT / "quartic_batch_cmplx.hpp").is_file() if cmplx_batch is None else cmplx_batch
    has_warm = (REPO_ROOT / "quartic_batch_warm.hpp").is_file() if warm_batch is None else warm_batch

    base_flags: List[str] = ["-std=c++17", "-O3"]
    if strict:
        base_flags.extend(["-Wall", "-Wextra", "-Werror"])
    else:
        base_flags.extend(["-Wall", "-Wextra"])

    if not portable:
        if probe_compiler_flag(compiler, ["-march=native"]):
            base_flags.append("-march=native")
        elif verbose:
            print("[build_lib] Note: -march=native unsupported by compiler; building portable -O3")

    omp_flags: List[str] = []
    if openmp:
        omp_flags = detect_openmp_flags(compiler, sys_name)
        if not omp_flags:
            print(
                "[build_lib] Warning: OpenMP requested but compiler probe failed; "
                "building without OpenMP.",
                file=sys.stderr,
            )

    define_flags: List[str] = ["-DQUARTICPP_BUILDING_DLL"]
    if has_cmplx:
        define_flags.append("-DQUARTICPP_HAS_CMPLX_BATCH=1")
    if has_warm:
        define_flags.append("-DQUARTICPP_HAS_WARM_BATCH=1")

    shared_flags: List[str] = []
    link_attempts: List[List[str]] = []

    if sys_name == "windows":
        shared_flags = ["-shared"]
        # Prefer fully standalone Windows DLL (zero MinGW runtime DLL dependencies
        # such as libgcc_s_seh-1.dll, libstdc++-6.dll, libgomp-1.dll, libwinpthread-1.dll)
        # so ctypes.CDLL loads cleanly even without MinGW in PATH.
        if omp_flags:
            link_attempts = [
                ["-static", "-static-libgcc", "-static-libstdc++"],
                ["-static-libgcc", "-static-libstdc++", "-Wl,-Bstatic", "-lgomp", "-lpthread", "-Wl,-Bdynamic"],
                ["-static-libgcc", "-static-libstdc++"],
                [],
            ]
        else:
            link_attempts = [
                ["-static", "-static-libgcc", "-static-libstdc++"],
                ["-static-libgcc", "-static-libstdc++"],
                [],
            ]
    elif sys_name == "darwin":
        shared_flags = ["-fPIC", "-dynamiclib", "-fvisibility=hidden"]
        link_attempts = [[]]
    else:
        shared_flags = ["-fPIC", "-shared", "-fvisibility=hidden"]
        link_attempts = [[]]

    last_err = ""
    for idx, link_flags in enumerate(link_attempts):
        cmd = [
            compiler,
            *base_flags,
            *omp_flags,
            *define_flags,
            *shared_flags,
            str(CAPI_SRC),
            "-o",
            str(out_path),
            *link_flags,
        ]
        if verbose:
            print("[build_lib] Running:", " ".join(cmd))

        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode == 0:
            if res.stdout.strip():
                print(res.stdout.strip())
            if res.stderr.strip():
                print(res.stderr.strip(), file=sys.stderr)
            if idx > 0 and sys_name == "windows":
                print(
                    "[build_lib] Note: Fell back to non-fully-static MinGW link flags: "
                    + " ".join(link_flags),
                    file=sys.stderr,
                )
            print(f"[build_lib] Built {out_path}")
            return out_path

        last_err = (res.stderr or res.stdout or "").strip()
        if idx + 1 < len(link_attempts) and verbose:
            print(
                f"[build_lib] Link attempt {idx + 1} failed, trying fallback...\n{last_err}",
                file=sys.stderr,
            )

    raise RuntimeError(f"Failed to compile {CAPI_SRC}:\n{last_err}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build the quarticpp C ABI shared library for Python/NumPy bindings."
    )
    parser.add_argument(
        "--portable",
        action="store_true",
        help="Build portable -O3 binary without -march=native.",
    )
    parser.add_argument(
        "--no-openmp",
        action="store_true",
        help="Disable OpenMP multithreading support.",
    )
    parser.add_argument(
        "--cxx",
        default=None,
        help="Explicit C++17 compiler path or name (default: auto-detect g++/clang++).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Optional custom output path for the shared library.",
    )
    parser.add_argument(
        "--no-werror",
        action="store_true",
        help="Do not pass -Werror (still passes -Wall -Wextra).",
    )
    parser.add_argument(
        "--no-cmplx-batch",
        action="store_true",
        help="Disable complex-coefficient batch C ABI hook even if header is present.",
    )
    parser.add_argument(
        "--no-warm-batch",
        action="store_true",
        help="Disable warm-start batch C ABI hook even if header is present.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print compiler commands and fallback diagnostics.",
    )

    args = parser.parse_args(argv)
    build(
        portable=args.portable,
        openmp=not args.no_openmp,
        cxx=args.cxx,
        output=Path(args.output) if args.output else None,
        strict=not args.no_werror,
        cmplx_batch=False if args.no_cmplx_batch else None,
        warm_batch=False if args.no_warm_batch else None,
        verbose=args.verbose,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
