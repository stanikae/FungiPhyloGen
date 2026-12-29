#!/usr/bin/env python3
"""Unit tests for the hardened C. auris provisional clade-assignment script."""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "fpg_cauris_clades.py"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


class CaurisCladeTests(unittest.TestCase):
    maxDiff = None

    def make_fixture(self, tmp: Path):
        taxa = ["reference", "C1_a", "C1_b", "C2_single", "Q_clade1", "Q_tie"]
        dist_rows = [
            ["reference", 0, 10, 12, 80, 11, 50],
            ["C1_a",     10,  0,  4, 90,  5, 40],
            ["C1_b",     12,  4,  0, 92,  6, 40],
            ["C2_single", 80, 90, 92, 0, 88, 40],
            ["Q_clade1", 11,  5,  6, 88,  0, 45],
            ["Q_tie",    50, 40, 40, 40, 45,  0],
        ]
        comp_rows = [[t] + [100] * len(taxa) for t in taxa]

        dist_path = tmp / "fpg_snp_distances.tsv"
        comp_path = tmp / "fpg_snp_comparable_sites.tsv"
        write_tsv(dist_path, ["Taxon", *taxa], dist_rows)
        write_tsv(comp_path, ["Taxon", *taxa], comp_rows)

        manifest_path = tmp / "fpg_snp_manifest.json"
        manifest = {
            "alignment": {"columns": 100, "sample_count": len(taxa) - 1},
            "fungiphylogen": {"version": "2.0.0-dev", "git_commit": "abc123"},
            "outputs": [
                {"path": dist_path.name, "sha256": sha256(dist_path)},
                {"path": comp_path.name, "sha256": sha256(comp_path)},
            ],
        }
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

        controls_path = tmp / "controls.tsv"
        write_tsv(
            controls_path,
            ["matrix_id", "clade"],
            [["C1_a", "Clade_I"], ["C1_b", "Clade_I"], ["C2_single", "Clade_II"]],
        )
        return dist_path, comp_path, manifest_path, controls_path

    def test_assignment_ties_and_singleton_control_fix(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            dist, comp, manifest, controls = self.make_fixture(tmp_path)
            prefix = tmp_path / "run_clades"

            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--distances", str(dist),
                    "--comparable", str(comp),
                    "--manifest", str(manifest),
                    "--controls", str(controls),
                    "--profile", "cauris_all",
                    "--effective-filter", 'TYPE!="snp" || MQ<40',
                    "--output-prefix", str(prefix),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)

            with Path(f"{prefix}.tsv").open(encoding="utf-8") as handle:
                rows = {r["matrix_id"]: r for r in csv.DictReader(handle, delimiter="\t")}

            self.assertEqual(rows["Q_clade1"]["status"], "provisional")
            self.assertEqual(rows["Q_clade1"]["candidate_clade"], "Clade_I")
            self.assertEqual(rows["Q_tie"]["status"], "unassigned")
            self.assertEqual(rows["Q_tie"]["reason"], "cross_clade_tie")
            self.assertEqual(rows["C1_a"]["status"], "control_diagnostic")
            self.assertEqual(rows["C1_a"]["candidate_clade"], "Clade_I")
            self.assertEqual(rows["C2_single"]["status"], "control_diagnostic")
            self.assertEqual(rows["C2_single"]["candidate_clade"], "")
            self.assertEqual(rows["C2_single"]["reason"], "singleton_control_excluded")

            audit = json.loads(Path(f"{prefix}_manifest.json").read_text(encoding="utf-8"))
            self.assertFalse(audit["af_filter_warning"])

    def test_af_filter_warning_and_checksum_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            dist, comp, manifest, controls = self.make_fixture(tmp_path)
            prefix = tmp_path / "af_clades"

            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--distances", str(dist),
                    "--comparable", str(comp),
                    "--manifest", str(manifest),
                    "--controls", str(controls),
                    "--profile", "cauris",
                    "--effective-filter", 'TYPE!="snp" || INFO/AF<0.25',
                    "--output-prefix", str(prefix),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            audit = json.loads(Path(f"{prefix}_manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(audit["af_filter_warning"])

            dist.write_text(dist.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            bad = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--distances", str(dist),
                    "--comparable", str(comp),
                    "--manifest", str(manifest),
                    "--controls", str(controls),
                    "--profile", "cauris",
                    "--output-prefix", str(tmp_path / "bad"),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(bad.returncode, 2)
            self.assertIn("manifest", bad.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
