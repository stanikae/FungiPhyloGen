# FungiPhyloGen v2.0.0 — Technical & Scientific Specification

## 1. Scope & Non-Goals
- **Product role:** Reproducible, multi-species Nextflow DSL2 pipeline for short-read (Illumina paired-end) fungal genomic epidemiology (*Candida auris*, *Candida parapsilosis*, *Cryptococcus* spp., *Wickerhamomyces anomalus*).
- **Explicit v2.0.0 non-goals:**
  - No Oxford Nanopore (ONT) or PacBio long-read support.
  - No replacement of `bcftools merge -0` merge semantics (deferred to v2.1+ pending controlled callability-masking validation).
  - No built-in clade reference FASTQ bundle (user provides controls via `--cauris_clade_controls`).
  - No automated transmission-cluster assignment (matrix outputs remain compatible with external tools such as `SNP2Cluster-Py`).

## 2. Entry Point, Configuration & Runtime Contracts
- **Nextflow compatibility:** Must run natively under Nextflow DSL2 with default `v2` syntax parser (`NXF_SYNTAX_PARSER=v1` must NOT be required). No `addParams(...)`; no runtime mutation of `params.*`.
- **Standard files:** Auto-loaded `nextflow.config` and `main.nf` at repo root.
- **Execution profiles:** `standard` (local Conda), `slurm` (HPC Conda), `docker`, `apptainer`/`singularity`, and `test`.
- **Container & environment policy:** Every process specifies both a `conda` environment and a pinned immutable Biocontainer tag (never `:latest`). Legacy environments `lib/vcftools.yml` and `lib/vcfkit.yml` are removed; `lib/fpgVcf2FastaEnv.yml` requires only `python=3.10`.
- **Output naming & directories:** All run-level output prefixes use `${params.prjName}` (never `basename "$projectDir"`). Publish directories under `${params.resultsDir}` are standardized:
  - `qc/raw_fastqc`, `qc/clean_fastqc`, `qc/multiqc`, `qc/alignment_coverage`
  - `trimmed`, `reference/masked`, `reference/index`, `align`
  - `variants/raw_per_sample`, `variants/filtered_per_sample`, `variants/merged`, `variants/normalized`, `variants/soft_filtered`, `variants/final_vcf`, `variants/msa`
  - `phylogeny/iqtree`, `phylogeny/rapidnj`, `phylogeny/snpdists`
  - `annotation/snpeff`, `annotation/amr`
  - `clade_assignment`, `assemblies` (optional), `pipeline_info` (`versions.yml`, trace, report)

## 3. Input Contracts (Fail-Fast Validation)
- `--samplesheet`: CSV with exact header `sampleID,read1,read2`. Must reject empty files, missing columns, duplicate `sampleID`, reserved ID `reference`, or nonexistent FASTQ paths before submitting tasks.
- `--refseq` & `--gbk`: Reference FASTA and matching GenBank annotation from the same assembly. Must fail fast if missing or empty. Default paths point to `${projectDir}/ref/c_auris_clade-I_ref/Clade_I_B8441.{fna,gbff}`.
- `--filter_profile`: Resolved dynamically after CLI overrides. Valid keys: `general`, `cauris`, `cauris_small`, `cauris_batch`, `cauris_all`, `wanomalus_small`, `wanomalus_batch`, `cparapsilosis`, `crypto`, `crypto_all`, `crypto_common`, `cneoformans` (deprecated alias).
- Optional inputs:
  - `--cauris_clade_controls`: Tab-separated file (`matrix_id\tclade`) with >=2 distinct clades; skipped cleanly with warning if omitted.
  - `--amr_gene_list` / `--amr_gene_map`: Optional gene locus list / locus-to-gene TSV for targeted AMR reporting (defaults to bundled *C. auris* B8441 V3 map when `--run_amr` is enabled).
  - `--run_denovo`: Boolean (default `false`) enabling optional per-sample SPAdes assembly + `seqfu stats`.

## 4. Scientific & Algorithmic Contracts
1. **Repeat Masking (`GETREPEATS` -> `REPEATSBED` -> `MASKREF`):**
   - `nucmer --coords` self-alignment of `--refseq`.
   - `REPEATSBED` must exclude only exact same-contig self-diagonal hits (`!($8 == $9 && $1 == $3 && $2 == $4)`), convert 1-based MUMmer start coordinates to 0-based half-open BED (`start - 1`, ensuring `start < end`), sort (`sort -k1,1V -k2,2n`), and merge overlapping intervals via `bedtools merge` prior to `maskFastaFromBed`.
2. **Alignment & Sample Identity (`INDEXREF` -> `ALIGNBWAMEM` -> `MARKDUPS` -> `SORTMARKED` -> `SAMINDEX` -> `BAM_COVERAGE_QC`):**
   - `ALIGNBWAMEM` must receive the BWA index explicitly via staged Nextflow `path` channel (never search `$workDir`).
   - `bwa mem` must attach read groups: `-R "@RG\tID:${meta.id}\tSM:${meta.id}\tPL:ILLUMINA"`.
   - `SORTMARKED` + `SAMINDEX` emit paired `[meta, bam, bai]` consumed by `CALLVARIANTS` and `BAM_COVERAGE_QC`.
   - `BAM_COVERAGE_QC` computes and aggregates per-sample **mean depth of coverage**, **breadth of coverage** at `>=5x` and `>=10x`, and mapped-read percentage.
3. **Variant Calling, Merging & Filtering (`BCFTOOLS` subworkflow):**
   - Per-sample `bcftools mpileup -a AD,DP,SP,ADF,ADR -Q 30` -> `bcftools call -a GQ --ploidy ${params.ploidy} -m`.
   - Per-sample filter: `TYPE="snp" && QUAL>=20 && INFO/DP>=5`.
   - Cohort merge retains `bcftools merge -0` (explicit analytical assumption documented in `README.md` and provenance manifest).
   - Sample headers in `merged.bcf` / `final.pass.vcf.gz` must equal `sampleID` exactly (no `_sorted_marked.bam` suffix).
   - `bcftools norm -m -any -f <masked_ref>` piped to `bcftools +fill-tags -- -t AC,AN,AF`.
   - Soft filter via `bcftools filter -s FAIL -e '<active_filter>'`, followed by `PASS`-only extraction.
4. **Canonical SNP Alignment (`VCFSNPS2FASTA`):**
   - Sole alignment engine: `scripts/fpg_vcf_to_snp_alignment.py` (all legacy Broad/`vcf2phylip` scripts deleted).
   - Zero secondary biological filtering; reconstructs normalized split multiallelic positions into 1 column; preserves explicit missing genotypes as `N`; emits FASTA, site manifest, alignment QC, pairwise SNP distances, comparable-site counts, and SHA-256 `fpg_snp_manifest.json`.
5. **Phylogenetics (`RUNIQTREE`, `RUNRAPIDNJ`, `RUNSNPDISTS`):**
   - All consume canonical `fpg_snp_aln.fa` exclusively.
   - Support optional `--iqtree_seed` for deterministic test runs.
6. **Annotation & Integrated Targeted AMR (`RUNSNPEFF` -> `TARGETED_AMR`):**
   - `RUNSNPEFF` builds local GenBank DB from `--refseq` + `--gbk` and annotates `final.pass.vcf.gz`.
   - `TARGETED_AMR` (Python + SnpSift on PATH, no hardcoded jar version paths, no append `>>` bugs) evaluates all `ANN` entries per record (not only `ANN{0}`), supports configurable locus-to-gene TSVs, and handles haploid (`1`, `2`, ...) and diploid (`0/1`, `1/1`) ALT genotypes cleanly.
7. **Provisional Clade Assignment (`CAURIS_CLADE_ASSIGN`):**
   - Consumes `[distances, comparable, manifest]` directly from `BCFTOOLS` channel emits.
   - Verifies SHA-256 hashes against `fpg_snp_manifest.json`.
   - Fixes singleton-control self-exclusion: if a control is the sole representative of its clade, emits `candidate_clade=""`, `status="control_diagnostic"`, `reason="singleton_control_excluded"` while still reporting nearest out-of-clade neighbor.
   - Accepts `cauris`, `cauris_small`, `cauris_batch`, and `cauris_all` (adding a manifest warning whenever `INFO/AF` filtering is active on multi-clade cohorts).
8. **Optional *De Novo* Assembly (`SPADES` + `ASSEMBLY_QC`):**
   - Enabled only when `--run_denovo true`. Uses `${params.cacheDir}/fpgDenovo` (or pinned SPAdes container), writes into `${meta.id}/`, and emits `${meta.id}_scaffolds.fasta`, GFA, paths, and `seqfu stats` TSV.

## 5. Verification Gates (Required for v2.0.0 Release)
- Unit tests (`python3 -m unittest discover -s tests -v`) pass covering `fpg_vcf_to_snp_alignment.py`, `fpg_cauris_clades.py`, and `fpg_targeted_amr.py`.
- End-to-end local smoke run passes under Nextflow 26.x with **default v2 parser** (no `NXF_SYNTAX_PARSER=v1`).
- Regression check confirms v2.0.0 reproduces validated v1.2.1 `final.pass.vcf.gz` / `ERG11` calls and distance matrices (with clean `sampleID` headers and verified repeat-masking delta).
- 3-way benchmark completed on Li et al. (2023) 35-isolate *C. auris* dataset against `MycoSNP` and `CorgiSNPs`.
