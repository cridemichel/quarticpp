#!/usr/bin/env python3
"""Deduplicated per-header coverage aggregator for quarticpp.

Merges `gcov -b --json-format --stdout` output across multiple `.gcno`/`.gcda`
translation units so header-only files are measured once per source line rather
than duplicated per test binary.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from typing import Dict, List, Tuple

PROJECT_HEADERS: List[str] = [
    "quartic.hpp",
    "pvector.hpp",
    "quartic_batch.hpp",
    "quartic_batch_cmplx.hpp",
    "quartic_batch_warm.hpp",
    "quartic_batch_omp.hpp",
    "quartic_warm.hpp",
]


def parse_gcno_json(gcov_bin: str, gcno_path: str) -> dict:
    cmd = [gcov_bin, "-b", "--json-format", "--stdout", gcno_path]
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"`{' '.join(cmd)}` exited with {proc.returncode}: {proc.stderr.strip()}"
        )
    return json.loads(proc.stdout)


def merge_coverage(
    gcov_bin: str, gcno_files: List[str], tracked_headers: List[str]
) -> Tuple[Dict[str, Dict[int, int]], Dict[str, Dict[int, List[int]]]]:
    tracked_set = set(tracked_headers)
    lines_by_file: Dict[str, Dict[int, int]] = {h: {} for h in tracked_headers}
    branches_by_file: Dict[str, Dict[int, List[int]]] = {h: {} for h in tracked_headers}

    for gcno in gcno_files:
        if not os.path.exists(gcno):
            continue
        doc = parse_gcno_json(gcov_bin, gcno)
        for fentry in doc.get("files", []):
            bn = os.path.basename(fentry.get("file", ""))
            if bn not in tracked_set:
                continue
            f_lines = lines_by_file[bn]
            f_branches = branches_by_file[bn]
            for ln in fentry.get("lines", []):
                num = int(ln["line_number"])
                cnt = int(ln.get("count", 0))
                f_lines[num] = f_lines.get(num, 0) + cnt
                br_list = ln.get("branches") or []
                if br_list:
                    existing = f_branches.get(num)
                    if existing is None:
                        f_branches[num] = [int(b.get("count", 0)) for b in br_list]
                    else:
                        if len(br_list) > len(existing):
                            existing.extend([0] * (len(br_list) - len(existing)))
                        for idx, b in enumerate(br_list):
                            existing[idx] += int(b.get("count", 0))
    return lines_by_file, branches_by_file


def summarize_header(
    line_map: Dict[int, int], branch_map: Dict[int, List[int]]
) -> dict:
    total_lines = len(line_map)
    hit_lines = sum(1 for c in line_map.values() if c > 0)
    uncovered = sorted(num for num, c in line_map.items() if c == 0)
    line_pct = (100.0 * hit_lines / total_lines) if total_lines else 0.0

    total_branches = 0
    hit_branches = 0
    for counts in branch_map.values():
        total_branches += len(counts)
        hit_branches += sum(1 for c in counts if c > 0)
    branch_pct = (100.0 * hit_branches / total_branches) if total_branches else 100.0

    return {
        "total_lines": total_lines,
        "hit_lines": hit_lines,
        "line_pct": line_pct,
        "uncovered": uncovered,
        "total_branches": total_branches,
        "hit_branches": hit_branches,
        "branch_pct": branch_pct,
    }


def write_lcov(path: str, lines_by_file: Dict[str, Dict[int, int]]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for header, line_map in lines_by_file.items():
            if not line_map:
                continue
            fh.write(f"SF:{os.path.abspath(header)}\n")
            hit = 0
            for num in sorted(line_map):
                cnt = line_map[num]
                if cnt > 0:
                    hit += 1
                fh.write(f"DA:{num},{cnt}\n")
            fh.write(f"LF:{len(line_map)}\n")
            fh.write(f"LH:{hit}\n")
            fh.write("end_of_record\n")


def format_markdown(rows: List[Tuple[str, dict]], total: dict) -> str:
    out = [
        "### quarticpp Header Coverage Summary (Deduplicated)",
        "",
        "| Header | Lines Hit / Total | Line % | Uncovered | Branches Taken / Total | Branch % |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for header, st in rows:
        out.append(
            f"| `{header}` | {st['hit_lines']} / {st['total_lines']} "
            f"| {st['line_pct']:.2f}% | {len(st['uncovered'])} "
            f"| {st['hit_branches']} / {st['total_branches']} | {st['branch_pct']:.2f}% |"
        )
    out.append(
        f"| **Total** | **{total['hit_lines']} / {total['total_lines']}** "
        f"| **{total['line_pct']:.2f}%** | **{total['uncovered_count']}** "
        f"| **{total['hit_branches']} / {total['total_branches']}** "
        f"| **{total['branch_pct']:.2f}%** |"
    )
    return "\n".join(out) + "\n"


def main(argv: List[str]) -> int:
    parser = argparse.ArgumentParser(
        description="Aggregate deduplicated per-header gcov coverage for quarticpp."
    )
    parser.add_argument("gcno_files", nargs="+", help="List of .gcno files to merge.")
    parser.add_argument("--gcov", default="gcov", help="gcov executable (default: gcov).")
    parser.add_argument(
        "--min-total-line-pct",
        type=float,
        default=0.0,
        help="Fail if total header line coverage percentage is below this threshold.",
    )
    parser.add_argument(
        "--min-file-line-pct",
        type=float,
        default=0.0,
        help="Fail if any individual header line coverage percentage is below this threshold.",
    )
    parser.add_argument(
        "--markdown-out",
        default="",
        help="Optional path to write Markdown coverage summary table.",
    )
    parser.add_argument(
        "--lcov-out",
        default="",
        help="Optional path to write merged LCOV tracefile.",
    )
    parser.add_argument(
        "--show-uncovered",
        action="store_true",
        help="Print uncovered line numbers for each header.",
    )
    args = parser.parse_args(argv)

    lines_by_file, branches_by_file = merge_coverage(
        args.gcov, args.gcno_files, PROJECT_HEADERS
    )

    rows: List[Tuple[str, dict]] = []
    tot_lines = 0
    tot_hit = 0
    tot_br = 0
    tot_br_hit = 0
    tot_uncov = 0

    for h in PROJECT_HEADERS:
        st = summarize_header(lines_by_file[h], branches_by_file[h])
        rows.append((h, st))
        tot_lines += st["total_lines"]
        tot_hit += st["hit_lines"]
        tot_br += st["total_branches"]
        tot_br_hit += st["hit_branches"]
        tot_uncov += len(st["uncovered"])

    total_line_pct = (100.0 * tot_hit / tot_lines) if tot_lines else 0.0
    total_br_pct = (100.0 * tot_br_hit / tot_br) if tot_br else 100.0
    total = {
        "total_lines": tot_lines,
        "hit_lines": tot_hit,
        "line_pct": total_line_pct,
        "uncovered_count": tot_uncov,
        "total_branches": tot_br,
        "hit_branches": tot_br_hit,
        "branch_pct": total_br_pct,
    }

    print("\n=== quarticpp Deduplicated Header Coverage ===")
    print(
        f"{'Header':<24} {'Lines':>13} {'Line %':>8} {'Uncov':>6} {'Branches':>15} {'Branch %':>9}"
    )
    print("-" * 80)
    for h, st in rows:
        print(
            f"{h:<24} {st['hit_lines']:>5} / {st['total_lines']:<5} "
            f"{st['line_pct']:>7.2f}% {len(st['uncovered']):>6} "
            f"{st['hit_branches']:>6} / {st['total_branches']:<6} {st['branch_pct']:>8.2f}%"
        )
    print("-" * 80)
    print(
        f"{'TOTAL':<24} {tot_hit:>5} / {tot_lines:<5} "
        f"{total_line_pct:>7.2f}% {tot_uncov:>6} "
        f"{tot_br_hit:>6} / {tot_br:<6} {total_br_pct:>8.2f}%"
    )

    if args.show_uncovered:
        for h, st in rows:
            if st["uncovered"]:
                preview = ", ".join(str(x) for x in st["uncovered"])
                print(f"  Uncovered in {h} ({len(st['uncovered'])}): {preview}")

    if args.markdown_out:
        with open(args.markdown_out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(format_markdown(rows, total))

    if args.lcov_out:
        write_lcov(args.lcov_out, lines_by_file)

    failed = False
    if total_line_pct < args.min_total_line_pct:
        print(
            f"[FAIL] Total line coverage {total_line_pct:.2f}% < threshold {args.min_total_line_pct:.2f}%",
            file=sys.stderr,
        )
        failed = True
    if args.min_file_line_pct > 0.0:
        for h, st in rows:
            if st["total_lines"] > 0 and st["line_pct"] < args.min_file_line_pct:
                print(
                    f"[FAIL] {h} line coverage {st['line_pct']:.2f}% < threshold {args.min_file_line_pct:.2f}%",
                    file=sys.stderr,
                )
                failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
