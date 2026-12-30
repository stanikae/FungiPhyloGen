# Changelog

## [2.1.1] - 2026-12-30

### Added
- **Species-Agnostic Lineage / Clade Assignment (`--lineage_controls`):** Generalized `CAURIS_CLADE_ASSIGN` to run on any haploid fungal species (including *Cryptococcus* molecular types such as VNI, VNII, and VNB) whenever `--lineage_controls` (or backwards-compatible `--cauris_clade_controls`) is supplied.
- **Flexible Control TSV Header & Comparable-Site Threshold:** `scripts/fpg_cauris_clades.py` (v1.1.0) now accepts either `matrix_id\tclade` or `matrix_id\tlineage`, supports any `--profile`, and exposes `--min_comparable_fraction` (default: `1`) in Nextflow.

All notable changes to FungiPhyloGen are documented here.

## [Unreleased]

## [2.0.0] - 2026-12-30

### Added
- **Self-Contained Offline HTML Run Report (`FINAL_REPORT`):** Pure Python 3.10 standard-library report (`results/report/<prjName>_fpg_report.html`) featuring executive KPI cards, alignment/coverage depth bar chart, core SNP alignment QC, pairwise SNP distance heatmap and nearest-neighbor summary, inline SVG rectangular phylogram from IQ-TREE, targeted AMR tables/matrices, clade-grouped within-/between-clade SNP statistics, and a collapsible provenance manifest.
- **Alignment & Coverage QC (`BAM_COVERAGE_QC`, `AGGREGATE_COVERAGE_QC`):** Per-sample mapped read percentages, mean depth, and genome breadth at >=1x, >=5x, and >=10x (`results/qc/alignment_coverage/`).
- **Targeted Antifungal Resistance Screening (`TARGETED_AMR`):** Replaces legacy post-processing with an integrated Nextflow module supporting *C. auris* B8441 V2/V3 locus maps (`--amr_cauris_ref_version`), species-agnostic custom gene lists/maps (`--amr_gene_list`, `--amr_gene_map`), external mutation catalogues (`--amr_catalogue`), and high-impact variant flags.
- **Provisional *C. auris* Clade Assignment (`CAURIS_CLADE_ASSIGN`):** Nearest-control clade typing (`--cauris_clade_controls`) with automatic singleton-control exclusion, control cross-validation diagnostics, and `INFO/AF` filter warnings.
- **Unified Provenance Manifest (`COLLECT_VERSIONS`):** Emits `software_versions.yml`, `tool_versions_manifest.tsv`, and `run_provenance.json` under `results/pipeline_info/`.
- **Automated Unit Test Suite (`tests/`):** 17 Python unit tests covering VCF-to-SNP conversion, AMR screening, clade assignment, provenance aggregation, HTML reporting, and Conda/container pinning policies.

### Changed
- **Nextflow 26.x Native Parser Compatibility:** Standardized DSL2 syntax, channel handling, and explicit container/Conda pinning across all 20 workflow, module, and config files (`nextflow lint` clean).
- **Clean Sample IDs Across Downstream Artifacts (`REHEADERVCF`):** Eliminated `_sorted_marked.bam` suffixes from merged VCFs, SNP alignments, distance matrices, and trees.
- **Hardened *De Novo* Assembly (`DENOVO`):** Defaulted SPAdes to `--isolate` (configurable via `--spades_mode`), enforced memory caps, and added intermediate directory cleanup.

### Validated
- 82-sample *C. auris* V2 regression (AMR + clade assignment).
- 5-isolate *C. auris* V3 end-to-end smoke test (70/70 tasks).
- 5-isolate *C. parapsilosis* multi-species test (clean skipping of *C. auris* modules).
- 9-sample multi-clade *C. auris* end-to-end test (Clades I–V controls + clinical isolates, 111/111 tasks).

## [1.2.1] - 2026-11-26

### Changed

- Consolidated *Cryptococcus* SNP filtering into three shared profiles: `crypto` for recurrent ALT alleles (`AC >= 2`), `crypto_all` for quality-only SNP selection, and `crypto_common` for intentional common-allele selection (`AF >= 0.25`).
- Documented reference selection separately from profile selection. Recurrent filtering was evaluated on VNB and VNBII against H99 and on VGIV against IND107.
- Retained `cneoformans` as a compatibility alias for `crypto_common`, preserving its v1.2.0 filtering behaviour.

## [1.2.0] - 2026-11-23

### Added

- Added a caller-neutral Python 3.10 converter that constructs the canonical SNP alignment directly from `final.pass.vcf.gz` without applying secondary biological filtering.
- Added `fpg_snp_sites.tsv` for alignment-column provenance and split-multiallelic reconstruction metadata.
- Added `fpg_snp_alignment_qc.tsv` with alignment dimensions, source-record totals, reconstructed split positions, and per-taxon ambiguity counts.
- Added `fpg_snp_distances.tsv` and `fpg_snp_comparable_sites.tsv` to report raw pairwise SNP differences together with their comparable-site denominators.
- Added regression tests for split multiallelic reconstruction, explicit missing-genotype retention, comparable-site accounting, and rejection of non-haploid genotypes.


### Fixed

- Revised haploid population-SNP filtering to remove the cohort-depth-dependent `QUAL/INFO/DP` proxy, which was not equivalent to GATK QD after independently called sample BCFs were merged.
- Materialized cohort `AC`, `AN`, and `AF` annotations after normalization using `bcftools +fill-tags`, making population allele-frequency filtering explicit and auditable.
- Added `cauris` as the canonical *Candida auris* population-SNP profile while retaining `cauris_small` and `cauris_batch` as backward-compatible aliases.
- Removed profile-level `F_MISSING` filtering pending correction and validation of missing-genotype handling with `bcftools merge -0`.
- Retained the established species-specific population allele-frequency thresholds for haploid SNP selection.
- Corrected the `cparapsilosis` SNP-filtering profile by replacing the ambiguous unqualified `DP<10` expression with `INFO/DP<10`, removing the depth-dependent `(QUAL/MAX(AD[:1]))<=2.0` criterion, and adding an explicit `QUAL<30` exclusion threshold. This prevents `bcftools filter` failures when both `INFO/DP` and `FORMAT/DP` are defined and avoids rejecting well-supported variants solely because of high alternate-read depth.
- Validated the revised `cparapsilosis` profile using a targeted five-isolate audit and a clean nine-isolate end-to-end workflow run; soft-filter classifications reconciled exactly with the final PASS BCF in both cohorts.

### Changed

- Replaced the production invocation of the Broad-derived `vcfSnpsToFasta.py` workflow with direct processing of the normalized multi-sample PASS VCF.
- Removed downstream ambiguous-site filtering, temporary VCF decompression, `vcf_infile`, and `sample_list.txt`; all biological filtering remains authoritative in the upstream `bcftools` workflow.
- Preserved one canonical SNP alignment as the input to IQ-TREE and RapidNJ, while validating the generated SNP-distance matrix against `snp-dists` 0.8.2.

- Large workflow intermediates, including trimmed reads, alignment files, per-sample BCFs, merged BCFs, and reheadered BCFs, are now published as symbolic links to avoid unnecessary duplication of Nextflow work files.
- Corrected `samtools sort` and `samtools index` argument ordering for compatibility with current Samtools releases.
- Made SNP-distance output cleanup compatible with both BSD `sed` on macOS and GNU `sed` on Linux.
- Revised the default `cneoformans` profile for genomic epidemiology by replacing the cohort-size-dependent `INFO/AF>=0.25` requirement with `INFO/AC>=2`, requiring a high-quality alternate allele to be represented in at least two haploid isolates regardless of cohort size.
- Added `cneoformans_all` for maximum-resolution phylogenetic analysis with high-quality private SNPs retained.
- Added `cneoformans_common` to preserve the previous `INFO/AF>=0.25` common-variant behaviour for population-level analyses.
- Validated the recurrent `cneoformans` profile independently on VNB and VNBII cohorts. Production PASS/FAIL classifications, canonical SNP alignments, and pairwise SNP-distance matrices reproduced independently generated `AC>=2` expectations exactly.

### Validation

- Reconstructed 22,750 PASS SNP records from a nine-isolate *Candida parapsilosis* integration dataset into 22,109 genomic alignment positions, including 641 split multiallelic positions and zero ambiguous bases.
- Confirmed exact agreement across all 100 matrix cells between the new converter, independent `snp-dists`, and the previous production alignment's SNP-distance matrix.
