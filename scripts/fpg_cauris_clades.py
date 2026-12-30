#!/usr/bin/env python3
"""Report provisional nearest-control clades from canonical FungiPhyloGen SNP matrices."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

VERSION = "1.1.0"
REFERENCE = "reference"
ELIGIBLE_PROFILES = ("cauris", "cauris_small", "cauris_batch", "cauris_all")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_matrix(path: Path) -> tuple[list[str], dict[str, dict[str, int]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"empty matrix: {path}")
    names = rows[0][1:]
    if not names or "" in names or len(set(names)) != len(names):
        raise ValueError(f"invalid matrix header: {path}")
    if len(rows) != len(names) + 1 or any(len(row) != len(names) + 1 for row in rows[1:]):
        raise ValueError(f"not a square matrix: {path}")
    if {row[0] for row in rows[1:]} != set(names):
        raise ValueError(f"row/column labels differ: {path}")
    data = {row[0]: dict(zip(names, map(int, row[1:]))) for row in rows[1:]}
    if any(data[x][y] < 0 or data[x][y] != data[y][x] for x in names for y in names):
        raise ValueError(f"negative or asymmetric matrix: {path}")
    return names, data


def run(args: argparse.Namespace) -> None:
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    hashes = {Path(item["path"]).name: item["sha256"] for item in manifest["outputs"]}
    for path in (args.distances, args.comparable):
        if hashes.get(path.name) != digest(path):
            raise ValueError(f"matrix does not match alignment manifest: {path}")

    names, distances = load_matrix(args.distances)
    comp_names, comparable = load_matrix(args.comparable)
    ncol = int(manifest["alignment"]["columns"])
    if (
        set(names) != set(comp_names)
        or REFERENCE not in distances
        or ncol < 1
        or len(names) - 1 != manifest["alignment"]["sample_count"]
    ):
        raise ValueError("matrix labels or dimensions disagree with alignment manifest")

    if any(
        distances[x][x]
        or any(
            not 0 <= distances[x][y] <= comparable[x][y] <= min(ncol, comparable[x][x], comparable[y][y])
            for y in names
        )
        for x in names
    ):
        raise ValueError("invalid SNP distance or comparable-site counts")

    with args.controls.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header not in (["matrix_id", "clade"], ["matrix_id", "lineage"]):
            raise ValueError("control TSV header must be: matrix_id, clade (or matrix_id, lineage) tab-separated")
        controls: dict[str, str] = {}
        for row in reader:
            if not row or all(not cell.strip() for cell in row):
                continue
            if len(row) != 2:
                raise ValueError("control row must have exactly two fields")
            sample_id, clade = row[0].strip(), row[1].strip()
            if sample_id not in distances or sample_id == REFERENCE or sample_id in controls or not clade:
                raise ValueError(f"unknown, reserved, repeated or unlabelled control: {sample_id}")
            controls[sample_id] = clade

    clade_counts = Counter(controls.values())
    if len(clade_counts) < 2:
        raise ValueError("at least two distinct control clades are required")

    required = Fraction(args.min_comparable_fraction)
    if not 0 < required <= 1:
        raise ValueError("minimum comparable fraction must be in (0, 1]")

    fields = [
        "matrix_id",
        "known_control_clade",
        "status",
        "candidate_clade",
        "nearest_control",
        "snps",
        "comparable_sites",
        "snp_fraction",
        "runner_up_clade",
        "runner_up_snps",
        "runner_up_comparable_sites",
        "runner_up_snp_fraction",
        "snp_fraction_margin",
        "reason",
    ]

    results: list[dict] = []
    for x in names:
        if x == REFERENCE:
            continue
        best: dict[str, tuple[Fraction, str, int, int, str]] = {}
        excluded: list[str] = []
        for y, clade in sorted(controls.items()):
            if y == x:
                continue
            n_comp = comparable[x][y]
            if not n_comp or Fraction(n_comp, ncol) < required:
                excluded.append(y)
                continue
            cand = (Fraction(distances[x][y], n_comp), y, distances[x][y], n_comp, clade)
            if clade not in best or cand < best[clade]:
                best[clade] = cand

        ranked = sorted(best.values())
        is_control = x in controls
        is_singleton_control = is_control and clade_counts[controls[x]] == 1

        row: dict = {
            "matrix_id": x,
            "known_control_clade": controls.get(x, ""),
            "status": "control_diagnostic" if is_control else "unassigned",
            "candidate_clade": "",
        }
        if ranked:
            rate, y_best, snps_best, comp_best, clade_best = ranked[0]
            row.update(
                nearest_control=y_best,
                snps=snps_best,
                comparable_sites=comp_best,
                snp_fraction=float(rate),
            )
        if len(ranked) > 1:
            r2, _y2, s2, n2, k2 = ranked[1]
            row.update(
                runner_up_clade=k2,
                runner_up_snps=s2,
                runner_up_comparable_sites=n2,
                runner_up_snp_fraction=float(r2),
                snp_fraction_margin=float(r2 - rate),
            )

        if is_singleton_control:
            if excluded:
                row["reason"] = (
                    "singleton_control_excluded;insufficient_comparable_sites_for_control:"
                    + ",".join(excluded)
                )
            else:
                row["reason"] = "singleton_control_excluded"
        elif excluded:
            row["reason"] = "insufficient_comparable_sites_for_control:" + ",".join(excluded)
        elif len(ranked) < 2:
            row["reason"] = "fewer_than_two_comparable_clades"
        elif rate == r2:
            row["reason"] = "cross_clade_tie"
        else:
            row["candidate_clade"] = clade_best
            row["status"] = "control_diagnostic" if is_control else "provisional"
            row["reason"] = "nearest_panel_clade"

        results.append(row)

    prefix = args.output_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    tsv_path = Path(f"{prefix}.tsv")
    manifest_path = Path(f"{prefix}_manifest.json")

    with tsv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(results)

    limitations = [
        "No calibrated assignment threshold or whole-genome callability check",
        "Clades absent from the control panel cannot be ruled out",
        "Known controls are diagnostics, not predicted labels",
    ]
    af_warning = "INFO/AF" in args.effective_filter or args.profile in (
        "cauris",
        "cauris_small",
        "cauris_batch",
    )
    if af_warning:
        limitations.append(
            "Cohort allele-frequency filtering (INFO/AF) is active and may remove "
            "minority-clade markers in imbalanced cohorts; consider a quality-only profile "
            "(e.g. --filter_profile cauris_all or crypto_all) for multi-lineage typing"
        )

    audit = {
        "method": "nearest-control SNP fraction; provisional only",
        "script_version": VERSION,
        "python": sys.version,
        "argv": sys.argv,
        "filter_profile": args.profile,
        "effective_filter": args.effective_filter,
        "af_filter_warning": af_warning,
        "min_comparable_fraction": str(required),
        "input_sha256": {
            p.name: digest(p)
            for p in (args.distances, args.comparable, args.manifest, args.controls, Path(__file__))
        },
        "output_sha256": digest(tsv_path),
        "control_clades": sorted(clade_counts),
        "control_counts_per_clade": dict(sorted(clade_counts.items())),
        "alignment": manifest["alignment"],
        "fungiphylogen": manifest.get("fungiphylogen"),
        "limitations": limitations,
    }
    manifest_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("distances", "comparable", "manifest", "controls"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--profile", required=True)
    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=Path("cauris_clades"),
        help="Output file prefix (writes <prefix>.tsv and <prefix>_manifest.json).",
    )
    parser.add_argument(
        "--min-comparable-fraction",
        default="1",
        help="Minimum fraction of alignment columns comparable to each control (in (0, 1]; default: 1).",
    )
    parser.add_argument("--effective-filter", default="not supplied")
    return parser.parse_args()


if __name__ == "__main__":
    try:
        run(parse_args())
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
