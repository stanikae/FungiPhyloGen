#!/usr/bin/env python3
"""Unit tests for the FungiPhyloGen tool versions and provenance collector."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "fpg_collect_provenance.py"


class ProvenanceCollectorTests(unittest.TestCase):
    maxDiff = None

    def run_collector(
        self,
        version_files: list[Path],
        out_dir: Path,
        extra_args: list[str] | None = None,
        expect_success: bool = True,
    ) -> subprocess.CompletedProcess[str]:
        cmd = [
            sys.executable,
            str(SCRIPT),
            "--version-files",
            *[str(p) for p in version_files],
            "--output-dir",
            str(out_dir),
            "--pipeline-version-file",
            str(ROOT / "VERSION"),
            "--git-commit",
            "abc1234",
            "--nextflow-version",
            "26.10.4",
            "--execution-profile",
            "standard",
            "--container-engine",
            "none",
            "--project-name",
            "TEST_PRJ",
            "--filter-profile",
            "cauris",
            "--effective-filter",
            'TYPE!="snp" || MQ<40',
            "--ploidy",
            "1",
        ]
        if extra_args:
            cmd.extend(extra_args)
        result = subprocess.run(cmd, text=True, capture_output=True, check=False)
        if expect_success and result.returncode != 0:
            self.fail(f"collector failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}")
        if not expect_success and result.returncode == 0:
            self.fail("collector unexpectedly succeeded")
        return result

    def test_aggregates_deduplicates_and_writes_three_artifacts(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            v1 = tmp_path / "versions_1.yml"
            v2 = tmp_path / "versions_2.yml"
            v3 = tmp_path / "versions_3.yml"
            ref = tmp_path / "ref.fna"
            gbk = tmp_path / "ref.gbff"
            ref.write_text(">chr1\nACGT\n", encoding="utf-8")
            gbk.write_text("LOCUS chr1\n//\n", encoding="utf-8")

            v1.write_text(
                '"FUNGIPHYLOGEN:ALIGNBWAMEM":\n'
                '    _runtime: "conda:/envs/fpgAlign"\n'
                '    bwa: "0.7.17-r1188"\n'
                '    samtools: "1.16.1"\n',
                encoding="utf-8",
            )
            v2.write_text(
                '"FUNGIPHYLOGEN:ALIGNBWAMEM":\n'
                '    _runtime: "conda:/envs/fpgAlign"\n'
                '    bwa: "0.7.17-r1188"\n'
                '    samtools: "1.16.1"\n',
                encoding="utf-8",
            )
            v3.write_text(
                '"FUNGIPHYLOGEN:BCFTOOLS:CALLVARIANTS":\n'
                '    _runtime: "docker:quay.io/biocontainers/bcftools:1.16--hfe4b78e_1"\n'
                '    bcftools: "1.16"\n',
                encoding="utf-8",
            )

            out_dir = tmp_path / "out"
            self.run_collector(
                [v1, v2, v3],
                out_dir,
                extra_args=["--refseq", str(ref), "--gbk", str(gbk)],
            )

            yml_text = (out_dir / "software_versions.yml").read_text(encoding="utf-8")
            self.assertNotIn("_runtime", yml_text)
            self.assertIn('bwa: "0.7.17-r1188"', yml_text)
            self.assertIn('bcftools: "1.16"', yml_text)

            with (out_dir / "tool_versions_manifest.tsv").open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 3)
            by_tool = {(r["process"], r["tool"]): r for r in rows}
            self.assertEqual(
                by_tool[("FUNGIPHYLOGEN:ALIGNBWAMEM", "bwa")]["backend"], "conda"
            )
            self.assertEqual(
                by_tool[("FUNGIPHYLOGEN:BCFTOOLS:CALLVARIANTS", "bcftools")]["backend"],
                "docker",
            )
            self.assertEqual(
                by_tool[("FUNGIPHYLOGEN:BCFTOOLS:CALLVARIANTS", "bcftools")]["environment_or_image"],
                "quay.io/biocontainers/bcftools:1.16--hfe4b78e_1",
            )

            prov = json.loads((out_dir / "run_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["fungiphylogen"]["version"], (ROOT / "VERSION").read_text().strip())
            self.assertEqual(prov["nextflow"]["version"], "26.10.4")
            self.assertEqual(prov["run_configuration"]["filter_profile"], "cauris")
            self.assertIn("bcftools merge -0", prov["run_configuration"]["merge_semantics"])
            self.assertEqual(len(prov["references"]["refseq"]["sha256"]), 64)
            self.assertEqual(len(prov["references"]["gbk"]["sha256"]), 64)

    def test_conflicting_tool_versions_fail_fast(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            v1 = tmp_path / "versions_1.yml"
            v2 = tmp_path / "versions_2.yml"
            v1.write_text('"FUNGIPHYLOGEN:CALLVARIANTS":\n    bcftools: "1.16"\n', encoding="utf-8")
            v2.write_text('"FUNGIPHYLOGEN:CALLVARIANTS":\n    bcftools: "1.19"\n', encoding="utf-8")

            res = self.run_collector([v1, v2], tmp_path / "out", expect_success=False)
            self.assertEqual(res.returncode, 2)
            self.assertIn("Conflicting versions", res.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
