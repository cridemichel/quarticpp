#!/usr/bin/env python3
"""Repeatable verification of quarticpp dual-licensing, SPDX headers, and CLA files."""

from __future__ import annotations

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

PUBLIC_HEADERS = [
    "pvector.hpp",
    "quartic.hpp",
    "quartic_batch.hpp",
    "quartic_batch_cmplx.hpp",
    "quartic_batch_omp.hpp",
    "quartic_batch_warm.hpp",
    "quartic_warm.hpp",
]

C_AND_PYTHON_FILES = [
    ("python/quarticpp_capi.h", "/* SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial */"),
    ("python/quarticpp_capi.cpp", "// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial"),
    ("python/quarticpp/__init__.py", "# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial"),
    ("python/build_lib.py", "# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial"),
]

EXPECTED_SPDX = "// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial"


def fail(msg: str, errors: list[str]) -> None:
    errors.append(msg)


def read_text(rel_path: str, errors: list[str]) -> str:
    path = ROOT / rel_path
    if not path.is_file():
        fail(f"Missing required file: {rel_path}", errors)
        return ""
    return path.read_text(encoding="utf-8")


def main() -> int:
    errors: list[str] = []

    # 1. Canonical GNU GPL v3.0 LICENSE
    gpl = read_text("LICENSE", errors)
    if gpl:
        for needle in (
            "GNU GENERAL PUBLIC LICENSE",
            "Version 3, 29 June 2007",
            "END OF TERMS AND CONDITIONS",
        ):
            if needle not in gpl:
                fail(f"LICENSE missing expected GPL-3.0 text: {needle!r}", errors)

    # 2. Commercial license terms ($10 small business under $1M + lead capture)
    commercial = read_text("LICENSE-COMMERCIAL.md", errors)
    if commercial:
        for needle in (
            "GPL-3.0-only",
            "LicenseRef-quarticpp-Commercial",
            "1,000,000 USD",
            "10 USD",
            "Small Business Commercial License",
            "Enterprise Commercial License",
            "Use Case / Application Domain",
        ):
            if needle not in commercial:
                fail(f"LICENSE-COMMERCIAL.md missing expected clause: {needle!r}", errors)

    # 3. CLA with explicit dual-licensing/relicensing grant + copyright & patent grants
    cla = read_text("CLA.md", errors)
    if cla:
        for needle in (
            "Grant of Copyright License",
            "Grant of Patent License",
            "Dual-Licensing Authorization",
            "sublicense",
            "commercial licenses",
            "I have read the quarticpp Contributor License Agreement (CLA.md) and I hereby sign the CLA.",
        ):
            if needle not in cla:
                fail(f"CLA.md missing expected clause: {needle!r}", errors)

    # 4. Contributing guide, PR template, and CITATION.cff
    contributing = read_text("CONTRIBUTING.md", errors)
    if contributing and "CLA.md" not in contributing:
        fail("CONTRIBUTING.md must reference CLA.md", errors)

    pr_tmpl = read_text(".github/PULL_REQUEST_TEMPLATE.md", errors)
    if pr_tmpl and "CLA.md" not in pr_tmpl:
        fail(".github/PULL_REQUEST_TEMPLATE.md must include CLA sign-off checkbox", errors)

    cff = read_text("CITATION.cff", errors)
    if cff:
        for needle in ("cff-version:", 'license: "GPL-3.0-only"', 'doi: "10.1145/3386241"'):
            if needle not in cff:
                fail(f"CITATION.cff missing expected field: {needle!r}", errors)

    # 5. Public header, C ABI, and Python SPDX notices
    for header in PUBLIC_HEADERS:
        content = read_text(header, errors)
        if not content:
            continue
        first_line = content.splitlines()[0].strip()
        if first_line != EXPECTED_SPDX:
            fail(f"{header}: first line must be {EXPECTED_SPDX!r}, got {first_line!r}", errors)

    for rel_path, expected_line in C_AND_PYTHON_FILES:
        content = read_text(rel_path, errors)
        if not content:
            continue
        lines = [ln.strip() for ln in content.splitlines()[:2]]
        if expected_line not in lines:
            fail(f"{rel_path}: expected SPDX header {expected_line!r} in first 2 lines", errors)

    # 6. README updated (old non-commercial notice removed, new dual-license & CLA linked)
    readme = read_text("README.md", errors)
    if readme:
        if "personal or classroom use" in readme:
            fail("README.md still contains legacy non-commercial copyright notice", errors)
        for ref in ("LICENSE", "LICENSE-COMMERCIAL.md", "CLA.md", "CONTRIBUTING.md", "CITATION.cff"):
            if f"]({ref})" not in readme:
                fail(f"README.md missing markdown link to {ref}", errors)

    # 7. CMakeLists.txt installs LICENSE and LICENSE-COMMERCIAL.md
    cmake = read_text("CMakeLists.txt", errors)
    if cmake and not re.search(r"install\s*\(\s*FILES\s+LICENSE\s+LICENSE-COMMERCIAL\.md", cmake):
        fail("CMakeLists.txt must install LICENSE and LICENSE-COMMERCIAL.md", errors)

    # 8. Automated GitHub Actions CLA workflow, script, and unit tests
    cla_wf = read_text(".github/workflows/cla.yml", errors)
    if cla_wf:
        for needle in (
            "pull_request_target:",
            "issue_comment:",
            "scripts/cla_check.py",
            "CLA_SIGNATURES_BRANCH: cla-signatures",
        ):
            if needle not in cla_wf:
                fail(f".github/workflows/cla.yml missing expected entry: {needle!r}", errors)

    cla_script = read_text("scripts/cla_check.py", errors)
    if cla_script:
        expected_phrase = (
            "I have read the quarticpp Contributor License Agreement (CLA.md) "
            "and I hereby sign the CLA."
        )
        if expected_phrase not in cla_script:
            fail("scripts/cla_check.py SIGN_PHRASE out of sync with CLA.md", errors)

    read_text("tests/test_cla_check.py", errors)

    if errors:
        print("Licensing verification FAILED:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    print(
        f"Licensing verification PASSED: GPL-3.0, commercial tiers, CLA, "
        f"PR template, CITATION.cff, README, CMake, {len(PUBLIC_HEADERS)} C++ SPDX headers, "
        f"and {len(C_AND_PYTHON_FILES)} C ABI / Python SPDX headers verified."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
