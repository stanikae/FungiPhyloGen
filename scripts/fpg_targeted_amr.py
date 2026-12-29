#!/usr/bin/env python3
"""Extract targeted antifungal-resistance-gene variants from a SnpEff-annotated VCF.

Species-agnostic design:
- Works for any fungal species given --gene-list (plain locus tags or gene names)
  and/or --gene-map (TSV mapping locus_tag -> gene_name, drug_class, etc.).
- Evaluates ALL comma-separated SnpEff ANN entries per record (not only ANN{0}).
- Matches each ANN allele to the exact ALT allele carried per sample (haploid,
  multiallelic, and diploid 0/1 or 1/1 calls).
- Enforces B8441 V2 (6-digit B9J08_XXXXXX) vs V3 (5-digit B9J08_XXXXX) consistency
  to prevent cross-reference annotation errors.
- Supports an optional variant-level --catalogue TSV (gene_name, variant,
  evidence_level, interpretation, reference_doi) without labelling uncatalogued
  missense variants as resistance determinants.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from typing import TextIO

VERSION = "1.0.0"
DEFAULT_EFFECTS = (
    "missense_variant",
    "stop_gained",
    "start_lost",
    "stop_lost",
    "frameshift_variant",
    "inframe_deletion",
    "inframe_insertion",
    "splice_donor_variant",
    "splice_acceptor_variant",
)
HIGH_IMPACT_EFFECTS = frozenset({
    "stop_gained",
    "start_lost",
    "stop_lost",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
})
AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}
HGVS_SUB_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)$")
HGVS_DEL_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)del$")
B8441_V2_RE = re.compile(r"^B9J08_\d{6}$")
B8441_V3_RE = re.compile(r"^B9J08_\d{5}$")
GT_SPLIT_RE = re.compile(r"[/|]")


class AmrReportError(RuntimeError):
    """Raised when input VCF, gene map, or reference locus versions are invalid."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def open_text(path: Path) -> TextIO:
    if not path.is_file():
        raise AmrReportError(f"Input file does not exist: {path}")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def hgvs_p_to_short(hgvs_p: str) -> str:
    text = hgvs_p.strip()
    if not text:
        return ""
    m_sub = HGVS_SUB_RE.match(text)
    if m_sub:
        ref_aa, pos, alt_aa = m_sub.groups()
        r1 = AA3_TO_AA1.get(ref_aa)
        a1 = "*" if alt_aa == "*" else AA3_TO_AA1.get(alt_aa)
        if r1 and a1:
            return f"{r1}{pos}{a1}"
    m_del = HGVS_DEL_RE.match(text)
    if m_del:
        ref_aa, pos = m_del.groups()
        r1 = AA3_TO_AA1.get(ref_aa)
        if r1:
            return f"{r1}{pos}del"
    return text


def load_gene_map(path: Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    if not path.is_file():
        raise AmrReportError(f"Gene map file does not exist: {path}")
    mapping: dict[str, dict[str, str]] = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "locus_tag" not in reader.fieldnames or "gene_name" not in reader.fieldnames:
            raise AmrReportError("Gene map TSV must contain at least 'locus_tag' and 'gene_name' columns.")
        for row in reader:
            locus = (row.get("locus_tag") or "").strip()
            gene = (row.get("gene_name") or "").strip()
            if not locus:
                continue
            mapping[locus] = {
                "gene_name": gene or locus,
                "drug_class": (row.get("drug_class") or "").strip(),
                "high_impact_review": (row.get("high_impact_review") or "").strip().lower() == "true",
                "description": (row.get("description") or "").strip(),
            }
    return mapping


def load_gene_list(path: Path | None) -> set[str]:
    if path is None:
        return set()
    if not path.is_file():
        raise AmrReportError(f"Gene list file does not exist: {path}")
    targets: set[str] = set()
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        token = raw.strip()
        if token and not token.startswith("#"):
            targets.add(token)
    return targets


def load_variant_catalogue(path: Path | None) -> dict[tuple[str, str], dict[str, str]]:
    if path is None:
        return {}
    if not path.is_file():
        raise AmrReportError(f"Variant catalogue file does not exist: {path}")
    catalogue: dict[tuple[str, str], dict[str, str]] = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_name", "variant", "evidence_level"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise AmrReportError(
                "Variant catalogue TSV must contain columns: gene_name, variant, evidence_level."
            )
        for row in reader:
            gene = (row.get("gene_name") or "").strip()
            variant = (row.get("variant") or "").strip()
            if not gene or not variant:
                continue
            catalogue[(gene, variant)] = {
                "drug_class": (row.get("drug_class") or "").strip(),
                "evidence_level": (row.get("evidence_level") or "").strip(),
                "interpretation": (row.get("interpretation") or "").strip(),
                "reference_doi": (row.get("reference_doi") or "").strip(),
            }
    return catalogue


def parse_info_ann(info_field: str) -> list[list[str]]:
    for item in info_field.split(";"):
        if item.startswith("ANN="):
            raw_ann = item[4:]
            if not raw_ann:
                return []
            return [entry.split("|") for entry in raw_ann.split(",")]
    return []


def classify_sample_gt(gt_raw: str, alt_index: int) -> str:
    tokens = [tok for tok in GT_SPLIT_RE.split(gt_raw.strip()) if tok != ""]
    if not tokens or all(tok == "." for tok in tokens):
        return "MISSING"
    target = str(alt_index)
    non_missing = [tok for tok in tokens if tok != "."]
    if target in non_missing:
        if all(tok == target for tok in non_missing):
            return "ALT"
        return "HET"
    if any(tok != "0" for tok in non_missing):
        return "OTHER_ALT"
    return "REF"


def check_b8441_locus_consistency(
    target_loci: set[str], vcf_observed_loci: set[str]
) -> None:
    target_v2 = any(B8441_V2_RE.match(t) for t in target_loci)
    target_v3 = any(B8441_V3_RE.match(t) for t in target_loci)
    vcf_v2 = any(B8441_V2_RE.match(t) for t in vcf_observed_loci)
    vcf_v3 = any(B8441_V3_RE.match(t) for t in vcf_observed_loci)

    if target_v2 and target_v3:
        raise AmrReportError(
            "Target gene configuration mixes B8441 V2 (6-digit) and V3 (5-digit) locus tags."
        )
    if target_v3 and vcf_v2 and not vcf_v3:
        raise AmrReportError(
            "B8441 reference mismatch: target gene map uses V3 (5-digit B9J08_XXXXX) locus tags, "
            "but the annotated VCF contains V2 (6-digit B9J08_XXXXXX) locus tags. "
            "Re-run with --amr_cauris_ref_version v2 or supply a matching --amr_gene_map."
        )
    if target_v2 and vcf_v3 and not vcf_v2:
        raise AmrReportError(
            "B8441 reference mismatch: target gene map uses V2 (6-digit B9J08_XXXXXX) locus tags, "
            "but the annotated VCF contains V3 (5-digit B9J08_XXXXX) locus tags. "
            "Re-run with --amr_cauris_ref_version v3 or supply a matching --amr_gene_map."
        )


def extract_mutations(
    vcf_path: Path,
    gene_map: dict[str, dict[str, str]],
    gene_list: set[str],
    catalogue: dict[tuple[str, str], dict[str, str]],
    allowed_effects: set[str],
) -> tuple[list[str], list[dict], int]:
    samples: list[str] = []
    hits: dict[tuple[str, int, str, str, str, str, str], dict] = {}
    vcf_observed_loci: set[str] = set()
    records_scanned = 0

    gene_name_to_locus = {
        meta["gene_name"]: locus for locus, meta in gene_map.items() if meta["gene_name"]
    }
    if gene_list:
        allowed_targets = set(gene_list)
        for token in list(gene_list):
            if token in gene_map:
                allowed_targets.add(gene_map[token]["gene_name"])
            if token in gene_name_to_locus:
                allowed_targets.add(gene_name_to_locus[token])
    elif gene_map:
        allowed_targets = set(gene_map.keys()) | set(gene_name_to_locus.keys())
    else:
        allowed_targets = set()

    with open_text(vcf_path) as handle:
        for raw_line in handle:
            if raw_line.startswith("##"):
                continue
            if raw_line.startswith("#CHROM"):
                cols = raw_line.rstrip("\n").split("\t")
                if len(cols) < 10:
                    raise AmrReportError("Annotated VCF contains no sample columns.")
                samples = cols[9:]
                continue
            if not raw_line.strip():
                continue
            if not samples:
                raise AmrReportError("VCF #CHROM header not found before variant records.")

            records_scanned += 1
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 9 + len(samples):
                raise AmrReportError(f"Malformed VCF record at {fields[0]}:{fields[1]}")

            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[3]
            alts = fields[4].split(",")
            info = fields[7]
            fmt_keys = fields[8].split(":")
            if "GT" not in fmt_keys:
                continue
            gt_idx = fmt_keys.index("GT")
            sample_gts = [
                (col.split(":")[gt_idx] if gt_idx < len(col.split(":")) else ".")
                for col in fields[9 : 9 + len(samples)]
            ]

            ann_entries = parse_info_ann(info)
            if not ann_entries:
                continue

            for ann in ann_entries:
                if len(ann) < 11:
                    continue
                ann_allele = ann[0]
                effect_raw = ann[1]
                impact = ann[2]
                ann_gene_name = ann[3].strip()
                ann_gene_id = ann[4].strip()
                hgvs_c = ann[9].strip()
                hgvs_p = ann[10].strip()

                if ann_gene_id:
                    vcf_observed_loci.add(ann_gene_id)
                if ann_gene_name:
                    vcf_observed_loci.add(ann_gene_name)

                effect_terms = {term.strip() for term in effect_raw.split("&") if term.strip()}
                if allowed_effects and not (effect_terms & allowed_effects):
                    continue

                if allowed_targets and (ann_gene_id not in allowed_targets and ann_gene_name not in allowed_targets):
                    continue

                if ann_allele not in alts:
                    continue
                alt_index = alts.index(ann_allele) + 1

                sample_states = {
                    sample: classify_sample_gt(gt_raw, alt_index)
                    for sample, gt_raw in zip(samples, sample_gts)
                }
                carriers = [s for s in samples if sample_states[s] in ("ALT", "HET")]
                if not carriers:
                    continue

                locus_tag = ann_gene_id or ann_gene_name
                if locus_tag in gene_map:
                    meta = gene_map[locus_tag]
                elif ann_gene_name in gene_name_to_locus:
                    locus_tag = gene_name_to_locus[ann_gene_name]
                    meta = gene_map[locus_tag]
                else:
                    meta = {
                        "gene_name": ann_gene_name or locus_tag,
                        "drug_class": "",
                        "high_impact_review": False,
                        "description": "",
                    }

                key = (chrom, pos, ref, ann_allele, locus_tag, hgvs_c, hgvs_p)
                if key in hits:
                    continue

                aa_change = hgvs_p_to_short(hgvs_p)
                cat_match = catalogue.get((meta["gene_name"], aa_change)) or catalogue.get(
                    (meta["gene_name"], hgvs_p)
                )
                is_high_impact = impact == "HIGH" or bool(effect_terms & HIGH_IMPACT_EFFECTS)

                if cat_match:
                    review_status = "catalogued_marker"
                    evidence_level = cat_match["evidence_level"]
                    interpretation = cat_match["interpretation"]
                    reference_doi = cat_match["reference_doi"]
                    drug_class = cat_match["drug_class"] or meta["drug_class"]
                elif is_high_impact:
                    review_status = "high_impact_review_required"
                    evidence_level = "uncatalogued_high_impact"
                    interpretation = "Predicted loss-of-function / high-impact change; requires expert review"
                    reference_doi = ""
                    drug_class = meta["drug_class"]
                else:
                    review_status = "observed_uncatalogued"
                    evidence_level = "uncatalogued"
                    interpretation = "Observed coding variant; do not classify as resistance without curated evidence or AST/MIC"
                    reference_doi = ""
                    drug_class = meta["drug_class"]

                hits[key] = {
                    "locus_tag": locus_tag,
                    "gene": meta["gene_name"],
                    "drug_class": drug_class,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": ann_allele,
                    "effect": effect_raw,
                    "impact": impact,
                    "hgvs_c": hgvs_c,
                    "hgvs_p": hgvs_p,
                    "aa_change": aa_change,
                    "review_status": review_status,
                    "evidence_level": evidence_level,
                    "interpretation": interpretation,
                    "reference_doi": reference_doi,
                    "mutation_label": f"{meta['gene_name']}:{aa_change or hgvs_p or hgvs_c or f'{ref}{pos}{ann_allele}'}",
                    "n_samples_alt": sum(st == "ALT" for st in sample_states.values()),
                    "n_samples_het": sum(st == "HET" for st in sample_states.values()),
                    "n_samples_missing": sum(st == "MISSING" for st in sample_states.values()),
                    "samples_carrying_alt": ", ".join(carriers),
                    "sample_states": sample_states,
                }

    if not samples:
        raise AmrReportError("VCF #CHROM header not found.")

    check_b8441_locus_consistency(set(gene_map.keys()) | gene_list, vcf_observed_loci)

    ordered_hits = sorted(
        hits.values(),
        key=lambda r: (r["gene"], r["chrom"], r["pos"], r["alt"], r["hgvs_p"], r["hgvs_c"]),
    )
    return samples, ordered_hits, records_scanned


def write_outputs(
    prefix: Path,
    vcf_path: Path,
    gene_map_path: Path | None,
    gene_list_path: Path | None,
    catalogue_path: Path | None,
    allowed_effects: list[str],
    samples: list[str],
    hits: list[dict],
    records_scanned: int,
) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    mutations_path = Path(f"{prefix}_amr_mutations.tsv")
    matrix_path = Path(f"{prefix}_amr_sample_matrix.tsv")
    manifest_path = Path(f"{prefix}_amr_manifest.json")

    mut_fields = [
        "locus_tag",
        "gene",
        "drug_class",
        "chrom",
        "pos",
        "ref",
        "alt",
        "effect",
        "impact",
        "hgvs_c",
        "hgvs_p",
        "aa_change",
        "review_status",
        "evidence_level",
        "interpretation",
        "reference_doi",
        "n_samples_alt",
        "n_samples_het",
        "n_samples_missing",
        "samples_carrying_alt",
    ]
    with mutations_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=mut_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(hits)

    matrix_fields = ["locus_tag", "gene", "mutation_label", "chrom", "pos", "ref", "alt", *samples]
    with matrix_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=matrix_fields, delimiter="\t")
        writer.writeheader()
        for hit in hits:
            row = {
                "locus_tag": hit["locus_tag"],
                "gene": hit["gene"],
                "mutation_label": hit["mutation_label"],
                "chrom": hit["chrom"],
                "pos": hit["pos"],
                "ref": hit["ref"],
                "alt": hit["alt"],
            }
            for sample in samples:
                row[sample] = hit["sample_states"][sample]
            writer.writerow(row)

    inputs_meta: dict[str, dict] = {
        "vcf": {"filename": vcf_path.name, "sha256": sha256_file(vcf_path)}
    }
    if gene_map_path is not None:
        inputs_meta["gene_map"] = {"filename": gene_map_path.name, "sha256": sha256_file(gene_map_path)}
    if gene_list_path is not None:
        inputs_meta["gene_list"] = {"filename": gene_list_path.name, "sha256": sha256_file(gene_list_path)}
    if catalogue_path is not None:
        inputs_meta["catalogue"] = {"filename": catalogue_path.name, "sha256": sha256_file(catalogue_path)}

    manifest = {
        "schema_version": "1.0",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "script": {"name": "fpg_targeted_amr.py", "version": VERSION},
        "parameters": {"effects": allowed_effects},
        "inputs": inputs_meta,
        "summary": {
            "sample_count": len(samples),
            "vcf_records_scanned": records_scanned,
            "matched_mutations": len(hits),
            "catalogued_matches": sum(h["review_status"] == "catalogued_marker" for h in hits),
            "high_impact_review_required": sum(h["review_status"] == "high_impact_review_required" for h in hits),
            "observed_uncatalogued": sum(h["review_status"] == "observed_uncatalogued" for h in hits),
            "genes_with_hits": sorted({h["gene"] for h in hits}),
        },
        "outputs": [
            {"path": mutations_path.name, "sha256": sha256_file(mutations_path)},
            {"path": matrix_path.name, "sha256": sha256_file(matrix_path)},
        ],
        "disclaimer": (
            "Genotype detection does not replace antifungal susceptibility testing (AST/MIC). "
            "Uncatalogued nonsynonymous variants in resistance-related genes must not be "
            "classified automatically as resistance determinants."
        ),
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True, help="SnpEff-annotated VCF (.vcf or .vcf.gz).")
    parser.add_argument("--output-prefix", type=Path, required=True, help="Output file prefix.")
    parser.add_argument("--gene-map", type=Path, default=None, help="TSV mapping locus_tag to gene_name.")
    parser.add_argument("--gene-list", type=Path, default=None, help="Optional newline-separated target locus tags or gene names.")
    parser.add_argument("--catalogue", type=Path, default=None, help="Optional curated variant-level AMR catalogue TSV.")
    parser.add_argument(
        "--effects",
        default=",".join(DEFAULT_EFFECTS),
        help="Comma-separated SnpEff effect terms to retain.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    gene_map = load_gene_map(args.gene_map)
    gene_list = load_gene_list(args.gene_list)
    catalogue = load_variant_catalogue(args.catalogue)
    allowed_effects = [tok.strip() for tok in args.effects.split(",") if tok.strip()]

    samples, hits, scanned = extract_mutations(
        args.vcf,
        gene_map=gene_map,
        gene_list=gene_list,
        catalogue=catalogue,
        allowed_effects=set(allowed_effects),
    )
    write_outputs(
        prefix=args.output_prefix,
        vcf_path=args.vcf,
        gene_map_path=args.gene_map,
        gene_list_path=args.gene_list,
        catalogue_path=args.catalogue,
        allowed_effects=allowed_effects,
        samples=samples,
        hits=hits,
        records_scanned=scanned,
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AmrReportError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
