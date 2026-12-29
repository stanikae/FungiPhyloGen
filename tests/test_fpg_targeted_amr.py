#!/usr/bin/env python3
"""Unit tests for the species-agnostic, reference-aware targeted AMR reporter."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "fpg_targeted_amr.py"
V3_MAP = ROOT / "assets" / "amr" / "cauris_b8441_v3_genes.tsv"
V2_MAP = ROOT / "assets" / "amr" / "cauris_b8441_v2_genes.tsv"


CAURIS_V3_VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
chr1\t1000\t.\tA\tG\t200\tPASS\tANN=G|upstream_gene_variant|MODIFIER|OTHER|OTHER|transcript|OTHER|protein_coding||c.-50T>C||||||,G|missense_variant|MODERATE|B9J08_03698|B9J08_03698|transcript|B9J08_03698|protein_coding|1/1|c.374T>C|p.Val125Ala|374/1575|374/1575|125/524||\tGT:DP\t1:50\t0:45\t.:0
chr2\t2000\t.\tC\tT,A\t250\tPASS\tANN=T|synonymous_variant|LOW|B9J08_02922|B9J08_02922|transcript|B9J08_02922|protein_coding|1/1|c.1917C>T|p.Ser639Ser|||||,A|missense_variant|MODERATE|B9J08_02922|B9J08_02922|transcript|B9J08_02922|protein_coding|1/1|c.1916C>A|p.Ser639Tyr|||||\tGT:DP\t1:60\t2:55\t0:50
chr3\t3000\t.\tG\tT\t180\tPASS\tANN=T|stop_gained|HIGH|B9J08_05445|B9J08_05445|transcript|B9J08_05445|protein_coding|1/1|c.631G>T|p.Glu211*|||||\tGT:DP\t0/0:40\t0/1:42\t1/1:38
chr4\t4000\t.\tT\tC\t150\tPASS\tANN=C|missense_variant|MODERATE|UNRELATED|UNRELATED|transcript|UNRELATED|protein_coding|1/1|c.10T>C|p.Leu4Pro|||||\tGT:DP\t1:30\t1:30\t1:30
"""

CRYPTO_VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCR1\tCR2
chr1\t500\t.\tA\tT\t220\tPASS\tANN=T|missense_variant|MODERATE|CNAG_00040|CNAG_00040|transcript|CNAG_00040|protein_coding|1/1|c.395A>T|p.Tyr132Phe|||||\tGT:DP\t1:60\t0:55
"""


class TargetedAmrTests(unittest.TestCase):
    maxDiff = None

    def test_v3_multi_ann_catalogue_hook_and_high_impact_flags(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            vcf = tmp_path / "snpeff_ann.vcf"
            vcf.write_text(CAURIS_V3_VCF, encoding="utf-8")
            cat = tmp_path / "cat.tsv"
            cat.write_text(
                "gene_name\tvariant\tdrug_class\tevidence_level\tinterpretation\treference_doi\n"
                "FKS1\tS639Y\tEchinocandins\tIn-vivo supported\tEchinocandin hotspot\t10.1128/AAC.01243-22\n",
                encoding="utf-8",
            )
            prefix = tmp_path / "TEST"

            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--vcf", str(vcf),
                    "--gene-map", str(V3_MAP),
                    "--catalogue", str(cat),
                    "--output-prefix", str(prefix),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)

            with Path(f"{prefix}_amr_mutations.tsv").open(encoding="utf-8") as handle:
                rows = {r["gene"]: r for r in csv.DictReader(handle, delimiter="\t")}

            self.assertEqual(set(rows.keys()), {"ERG11", "FKS1", "FCY2"})
            self.assertEqual(rows["ERG11"]["aa_change"], "V125A")
            self.assertEqual(rows["ERG11"]["review_status"], "observed_uncatalogued")

            self.assertEqual(rows["FKS1"]["aa_change"], "S639Y")
            self.assertEqual(rows["FKS1"]["review_status"], "catalogued_marker")
            self.assertEqual(rows["FKS1"]["evidence_level"], "In-vivo supported")

            self.assertEqual(rows["FCY2"]["aa_change"], "E211*")
            self.assertEqual(rows["FCY2"]["review_status"], "high_impact_review_required")
            self.assertEqual(rows["FCY2"]["n_samples_het"], "1")
            self.assertEqual(rows["FCY2"]["n_samples_alt"], "1")

            manifest = json.loads(Path(f"{prefix}_amr_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["summary"]["catalogued_matches"], 1)
            self.assertEqual(manifest["summary"]["high_impact_review_required"], 1)
            self.assertEqual(manifest["summary"]["observed_uncatalogued"], 1)

    def test_v2_v3_locus_mismatch_fails_fast(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            vcf = tmp_path / "v3.vcf"
            vcf.write_text(CAURIS_V3_VCF, encoding="utf-8")
            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--vcf", str(vcf),
                    "--gene-map", str(V2_MAP),
                    "--output-prefix", str(tmp_path / "MISMATCH"),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 2)
            self.assertIn("B8441 reference mismatch", res.stderr)

    def test_non_cauris_species_via_gene_list_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            vcf = tmp_path / "crypto.vcf"
            vcf.write_text(CRYPTO_VCF, encoding="utf-8")
            glist = tmp_path / "crypto_genes.txt"
            glist.write_text("CNAG_00040\n", encoding="utf-8")
            prefix = tmp_path / "CRYPTO"

            res = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--vcf", str(vcf),
                    "--gene-list", str(glist),
                    "--output-prefix", str(prefix),
                ],
                text=True, capture_output=True, check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            with Path(f"{prefix}_amr_mutations.tsv").open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["locus_tag"], "CNAG_00040")
            self.assertEqual(rows[0]["aa_change"], "Y132F")
            self.assertEqual(rows[0]["samples_carrying_alt"], "CR1")


if __name__ == "__main__":
    unittest.main(verbosity=2)
