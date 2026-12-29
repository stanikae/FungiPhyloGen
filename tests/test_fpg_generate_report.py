#!/usr/bin/env python3
"""Unit tests for the self-contained HTML report generator."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "fpg_generate_report.py"


class ReportGeneratorTests(unittest.TestCase):
    def _write_core_inputs(self, tmp: Path) -> dict[str, Path]:
        cov = tmp / "cov.tsv"
        cov.write_text("sampleID\tmapped_pct\tmean_depth_x\tbreadth_ge_10x_pct\nS1\t98,50\t45,20\t99,10\nS2\t95,00\t12,40\t82,00\n", encoding="utf-8")

        aln_qc = tmp / "aln_qc.tsv"
        aln_qc.write_text("metric\tvalue\nambiguous_bases[reference]\t0\nambiguous_bases[S1]\t0\nambiguous_bases[S2]\t12\n", encoding="utf-8")

        dist = tmp / "dist.tsv"
        dist.write_text("Taxon\treference\tS1\tS2\nreference\t0\t10\t14\nS1\t10\t0\t4\nS2\t14\t4\t0\n", encoding="utf-8")

        snp_man = tmp / "snp_manifest.json"
        snp_man.write_text(
            json.dumps({
                "alignment": {"columns": 120, "sample_count": 2, "source_vcf_records": 120, "split_multiallelic_positions": 0},
                "fungiphylogen": {"version": "2.0.0-dev", "git_commit": "abc1234567890"},
            }),
            encoding="utf-8",
        )

        ver = tmp / "versions.tsv"
        ver.write_text("process\ttool\tversion\tbackend\tenvironment_or_image\nBCFTOOLS\tbcftools\t1.16\tconda\tfpgCallVariants\n", encoding="utf-8")

        prov = tmp / "prov.json"
        prov.write_text(
            json.dumps({
                "fungiphylogen": {"version": "2.0.0-dev", "git_commit": "abc1234567890"},
                "nextflow": {"profile": "standard"},
                "filter_profile": "cauris",
                "effective_filter": 'TYPE!="snp" || MQ<40',
            }),
            encoding="utf-8",
        )
        return {"cov": cov, "aln_qc": aln_qc, "dist": dist, "snp_man": snp_man, "ver": ver, "prov": prov}

    def test_full_report_with_amr_and_clades(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            core = self._write_core_inputs(t)

            amr_mut = t / "amr_mut.tsv"
            amr_mut.write_text(
                "locus_tag\tgene\tdrug_class\taa_change\thgvs_c\treview_status\tevidence_level\tn_samples_alt\tn_samples_het\tsamples_carrying_alt\n"
                "B9J08_03698\tERG11\tAzoles\tF126L\tc.376T>C\tcatalogued_marker\tEstablished\t1\t0\tS1\n",
                encoding="utf-8",
            )
            amr_mat = t / "amr_mat.tsv"
            amr_mat.write_text(
                "locus_tag\tgene\tmutation_label\tchrom\tpos\tref\talt\tS1\tS2\n"
                "B9J08_03698\tERG11\tERG11:F126L\tCM076440.1\t1475921\tA\tG\tALT\tREF\n",
                encoding="utf-8",
            )
            amr_man = t / "amr_man.json"
            amr_man.write_text(json.dumps({"summary": {"catalogued_matches": 1, "high_impact_review_required": 0, "observed_uncatalogued": 0}}), encoding="utf-8")

            clades = t / "clades.tsv"
            clades.write_text(
                "matrix_id\tknown_control_clade\tstatus\tcandidate_clade\tnearest_control\tsnps\trunner_up_clade\trunner_up_snps\treason\n"
                "S1\t\tprovisional\tClade III\tB11221\t45\tClade I\t110\tnearest_panel_clade\n",
                encoding="utf-8",
            )
            clade_man = t / "clade_man.json"
            clade_man.write_text(json.dumps({"af_filter_warning": True}), encoding="utf-8")

            out = t / "TEST_fpg_report.html"
            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--project-name", "TEST",
                    "--output", str(out),
                    "--coverage-qc", str(core["cov"]),
                    "--alignment-qc", str(core["aln_qc"]),
                    "--distances-tsv", str(core["dist"]),
                    "--snp-manifest", str(core["snp_man"]),
                    "--versions-tsv", str(core["ver"]),
                    "--provenance-json", str(core["prov"]),
                    "--amr-mutations", str(amr_mut),
                    "--amr-matrix", str(amr_mat),
                    "--amr-manifest", str(amr_man),
                    "--clades-tsv", str(clades),
                    "--clade-manifest", str(clade_man),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            html_text = out.read_text(encoding="utf-8")
            self.assertIn("FungiPhyloGen v2.0.0-dev", html_text)
            self.assertIn("ERG11:F126L", html_text)
            self.assertIn("Clade III", html_text)
            self.assertIn("INFO/AF", html_text)
            self.assertIn("heatmap", html_text)

    def test_minimal_report_without_optional_sections(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            core = self._write_core_inputs(t)
            out = t / "MIN_fpg_report.html"
            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--project-name", "MIN",
                    "--output", str(out),
                    "--coverage-qc", str(core["cov"]),
                    "--alignment-qc", str(core["aln_qc"]),
                    "--distances-tsv", str(core["dist"]),
                    "--snp-manifest", str(core["snp_man"]),
                    "--versions-tsv", str(core["ver"]),
                    "--provenance-json", str(core["prov"]),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            html_text = out.read_text(encoding="utf-8")
            self.assertIn("Skipped", html_text)
            self.assertNotIn("Targeted Antifungal Resistance", html_text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
