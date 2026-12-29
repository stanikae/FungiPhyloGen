# FungiPhyloGen

[![DOI](https://zenodo.org/badge/547808488.svg)](https://doi.org/10.5281/zenodo.18097753)
[![Nextflow DSL2](https://img.shields.io/badge/Nextflow-DSL2-23aa62.svg)](https://www.nextflow.io/)
[![Conda](https://img.shields.io/badge/run%20with-Conda-3EB049.svg)](https://docs.conda.io/)
[![Containers](https://img.shields.io/badge/containers-Docker%20%7C%20Apptainer%20%7C%20Singularity-2496ED.svg)](https://github.com/stanikae/FungiPhyloGen#requirements)

**FungiPhyloGen (FPG) v2.0.0** is a modular [Nextflow](https://www.nextflow.io/) DSL2 workflow for short-read, paired-end fungal whole-genome sequencing (WGS) analysis. It combines read QC, reference-based variant calling, a canonical SNP alignment, phylogenetic reconstruction, targeted antifungal-resistance (AMR) variant screening, optional provisional *Candida auris* clade assignment, and a self-contained offline HTML report.

The workflow supports configurable haploid SNP-filter profiles for *C. auris*, *C. parapsilosis*, *Cryptococcus* spp., *Wickerhamomyces anomalus*, and other fungi. **Choose the reference assembly, annotation and ploidy explicitly for the organism under study.** The SNP-alignment converter currently requires haploid genotypes; setting `--ploidy 2` does **not** make the complete phylogenetic workflow diploid-compatible.

## Highlights

- **Read and mapping QC:** FastQC, Trim Galore, MultiQC, BWA-MEM, Picard duplicate marking, and SAMtools mapping/depth metrics. Coverage summaries distinguish **mean depth** from reference breadth at **≥1×, ≥5× and ≥10×**.
- **Reference repeat masking:** MUMmer self-alignment, BEDTools repeat intervals and masked reference indexing.
- **Variant calling:** Per-isolate BCFtools calling, preliminary per-sample filtering, cohort `bcftools merge -0`, sample-name normalization, split-multiallelic normalization, AC/AN/AF annotation, and configurable cohort-level PASS filtering.
- **Canonical SNP alignment:** `scripts/fpg_vcf_to_snp_alignment.py` reconstructs split records at the same genomic position, preserves explicit missing haploid genotypes as `N`, and produces alignment-site QC, raw SNP distances, comparable-site counts and a SHA-256 manifest. It applies **no secondary biological filtering**.
- **Phylogenetics:** IQ-TREE 2 maximum-likelihood inference (GTR+F+ASC+R4, 1,000 ultrafast bootstrap replicates, reference outgroup), RapidNJ, and independent `snp-dists` outputs.
- **Targeted AMR:** SnpEff annotation and allele-aware targeted reporting, built-in *C. auris* B8441 V2/V3 gene maps, custom gene lists/maps for other species, and optional evidence catalogues. Reports distinguish catalogued markers, high-impact changes requiring review, and uncatalogued observations.
- **Provisional *C. auris* clades:** Nearest-control SNP-fraction comparison with control diagnostics, comparable-site checks, singleton-control handling and warnings about cohort allele-frequency filters.
- **Optional assembly:** SPAdes `--isolate` or `--careful` mode and SeqFu assembly statistics.
- **Offline report and provenance:** One HTML report with QC, SNP heatmap/nearest neighbors, inline IQ-TREE phylogram, optional AMR and clade sections, and process tool versions. Separate machine-readable manifests capture pipeline version/commit, selected filter, reference checksums and runtime details.

## Requirements

- Nextflow **≥24.04.0** (development documentation reports testing with Nextflow **26.10.4** using the native DSL2 parser).
- A compatible Java runtime and Git.
- One execution backend: Conda (`standard` or `slurm`), Docker (`docker` or `docker_arm64`), or Apptainer/Singularity (`apptainer` or `singularity`).
- Python **3.10+** to run the standalone unit tests. Pipeline Python tasks use their configured Conda environment or container.
- Paired-end Illumina-style FASTQ files, a reference FASTA and a **matching GenBank annotation from the same assembly**.

The default Conda environment parent is `~/anaconda3/envs`; the bundled Slurm profile includes a site-specific environment path and `batch` partition. **Review and override these paths/settings for your system.** On Apple Silicon, the repository includes `setup_envs_osx.sh` for Intel-package emulation; `docker_arm64` runs amd64 images under emulation.

## Installation

```bash
git clone https://github.com/stanikae/FungiPhyloGen.git
cd FungiPhyloGen
# After the v2.0.0 release tag has been created:
# git checkout v2.0.0
nextflow -version
```

For local Conda execution, prepare the named environments and set `--condaCacheDir` to their **parent directory**:

```bash
bash setup_envs.sh            # Linux
# or: bash setup_envs_osx.sh  # macOS; consult script's Rosetta requirements
```

For container execution, use the corresponding Nextflow profile. Container image mappings are in `conf/containers.config`; verify registry availability before an offline/HPC deployment. The helper `scripts/pull_containers.sh` can pre-pull Apptainer/Singularity images.

## Quick start

### 1. Prepare a samplesheet

Create `samplesheet.csv` with the **exact** header below, unique sample IDs, and accessible paired-read paths:

```csv
sampleID,read1,read2
Sample_01,/absolute/path/Sample_01_R1.fastq.gz,/absolute/path/Sample_01_R2.fastq.gz
Sample_02,/absolute/path/Sample_02_R1.fastq.gz,/absolute/path/Sample_02_R2.fastq.gz
```

`reference` is a reserved sample ID. Keep sample identifiers stable throughout the run. All FASTQs, the reference and annotation must be accessible to the execution nodes.

### 2. *Candida auris* with B8441 V3 and optional clade controls

```bash
nextflow run main.nf \
  -profile standard \
  --samplesheet /absolute/path/samplesheet.csv \
  --refseq /absolute/path/Clade_I_B8441_V3.fna \
  --gbk /absolute/path/matching_B8441_V3.gbff \
  --resultsDir /absolute/path/results \
  --prjName cauris_run \
  --filter_profile cauris_all \
  --amr_cauris_ref_version v3 \
  --cauris_clade_controls /absolute/path/clade_controls.tsv \
  --iqtree_seed 42
```

Use `cauris_all` for exploratory multi-clade typing when retaining quality-passing minority-clade SNPs is important. The `cauris` profile instead requires cohort `INFO/AF ≥ 0.25` and may remove informative minority-clade variants. **The B8441 V3 gene map must match the supplied reference annotation**; choosing the map does not switch reference files. Omit `--cauris_clade_controls` to skip clade assignment.

### 3. Non-*C. auris* example

```bash
nextflow run main.nf \
  -profile standard \
  --samplesheet /absolute/path/samplesheet.csv \
  --refseq /absolute/path/cparapsilosis_reference.fna \
  --gbk /absolute/path/matching_annotation.gbff \
  --resultsDir /absolute/path/results \
  --prjName cpara_run \
  --filter_profile cparapsilosis
```

For non-*C. auris* profiles, targeted AMR is skipped unless `--amr_gene_list` and/or `--amr_gene_map` is supplied. Clade assignment is specific to *C. auris* profiles and requires control metadata.

### 4. Alternative execution profiles

```bash
# Docker
nextflow run main.nf -profile docker --samplesheet samplesheet.csv --refseq ref.fna --gbk ref.gbff

# Apptainer on a configured Slurm cluster
nextflow run main.nf -profile apptainer,slurm --samplesheet samplesheet.csv --refseq ref.fna --gbk ref.gbff
```

The `slurm` profile enables Conda by default; **check the combined profile configuration** before mixing it with a container profile, and override the Slurm partition and resource settings for your cluster. To resume an interrupted run, launch from the same run directory with the same work cache and add `-resume`. Published intermediate symlinks depend on retained Nextflow work files.

### Reproducible launch and monitoring

Use a separate launch directory for each dataset. This example captures the Nextflow log, trace and execution report while retaining the work directory for `-resume` and published symlinks:

```bash
REPO="$HOME/github/FungiPhyloGen"
RUN="/absolute/path/to/run"
mkdir -p "$RUN/logs"
cd "$RUN"
set -o pipefail
nextflow run "$REPO/main.nf" \
  -profile standard \
  -work-dir "$RUN/work" \
  --samplesheet "$RUN/samplesheet.csv" \
  --refseq "$RUN/ref/reference.fna" \
  --gbk "$RUN/ref/matching_annotation.gbff" \
  --resultsDir "$RUN/results" \
  --prjName FPG_Run01 \
  --filter_profile cauris \
  --iqtree_seed 42 \
  -with-trace "$RUN/logs/trace.txt" \
  -with-report "$RUN/logs/nextflow_report.html" \
  2>&1 | tee "$RUN/logs/run.log"
```

For a fresh run, use an unused results directory. For a resumed run, keep the original launch directory and work cache, append `-resume`, and review any changed inputs or settings before assuming tasks will be cached. Monitor with `tail -f "$RUN/logs/run.log"`; inspect `.nextflow.log` if Nextflow fails.

## Analysis configuration

### Main parameters

| Parameter | Default in dev snapshot | Purpose |
| --- | --- | --- |
| `--samplesheet` | `launchDir/samplesheet.csv` | Paired-end CSV input; supply explicitly. |
| `--refseq` | Repository-local B8441 reference path | Reference FASTA; supply explicitly. |
| `--gbk` | Repository-local B8441 annotation path | Matching GenBank annotation; supply explicitly. |
| `--resultsDir` | `launchDir/results` | Published output directory. |
| `--prjName` | `PRJ01` | Project-specific output prefix. |
| `--condaCacheDir` | `~/anaconda3/envs` | Parent directory of named Conda environments. |
| `--ploidy` | `1` | Ploidy used for BCFtools calling; downstream canonical alignment is haploid-only. |
| `--filter_profile` | `general` | Cohort SNP-filter profile. |
| `--skip_trimming` | `false` | Skip trimming and raw/clean FastQC/MultiQC branch. |
| `--iqtree_seed` | `null` | Optional IQ-TREE random seed; set explicitly for reproducibility. |
| `--run_amr` | `true` | Enable targeted AMR when a suitable gene list/map is available. |
| `--amr_cauris_ref_version` | `v3` | Bundled B8441 map: `v2` or `v3`. |
| `--amr_gene_list` | `null` | Newline-delimited locus tags or gene names. |
| `--amr_gene_map` | `null` | Custom tab-separated gene map. |
| `--amr_catalogue` | `null` | Optional curated variant-level evidence catalogue. |
| `--amr_effects` | Coding/high-impact effect list | Comma-separated SnpEff effects retained for targeted reporting. |
| `--cauris_clade_controls` | `null` | Control-to-clade TSV for provisional assignment. |
| `--run_denovo` | `false` | Run optional SPAdes assembly and SeqFu QC. |
| `--spades_mode` | `isolate` | `isolate` or `careful`; `meta` is not supported by current workflow validation. |
| `--spades_only_assembler` | `false` | Pass SPAdes `--only-assembler`. |
| `--spades_k` | `null` | Optional SPAdes k-mer setting. |

### Filter profiles

All profiles apply base exclusions for non-SNPs, `MQ < 40`, `QUAL < 30`, `FS > 60`, or `MQSBZ` outside `[-2, 2]`, with the additional rules below (see `nextflow.config` for authoritative expressions).

| Profile | Additional exclusion | Interpretation |
| --- | --- | --- |
| `general`, `cauris`, `cauris_small`, `cauris_batch` | `INFO/AF < 0.25` | Population-representative SNPs; the three *C. auris* names use the same rule. |
| `cauris_all` | None | Quality-only *C. auris* SNPs, including lower-frequency alleles. |
| `cparapsilosis` | `INFO/DP < 10` | *C. parapsilosis* depth requirement. |
| `wanomalus_small` | `INFO/AF < 0.75` | Conservative *W. anomalus* SNPs. |
| `wanomalus_batch` | `INFO/AF < 0.85` | Higher-frequency *W. anomalus* SNPs. |
| `crypto` | `INFO/AC < 2` | Recurrent ALT alleles in haploid cohorts. |
| `crypto_all` | None | Quality-only *Cryptococcus* SNPs, including private variants. |
| `crypto_common`, `cneoformans` | `INFO/AF < 0.25` | Common-allele rule; `cneoformans` is a legacy alias. |

Before merging, each sample is filtered to `TYPE="snp" && QUAL>=20 && INFO/DP>=5`. The cohort is normalized and `INFO/AC`, `INFO/AN`, and `INFO/AF` are populated before the selected exclusion filter is applied. The filter profile does **not** select or validate a reference genome.

## Optional input formats

### Clade controls

`--cauris_clade_controls` takes a tab-delimited file with the **exact** header `matrix_id<TAB>clade`. IDs must match taxa in the generated SNP matrix, normally the `sampleID` values from the samplesheet. At least two different clades must be represented.

```tsv
matrix_id	clade
Ctrl_I_A	Clade I
Ctrl_I_B	Clade I
Ctrl_II_A	Clade II
Ctrl_III_A	Clade III
Ctrl_IV_A	Clade IV
Ctrl_V_A	Clade V
```

These are illustrative identifiers, **not bundled control sequences**. Supply actual, independently documented control isolates in the same analysis. A clade represented by only one control cannot undergo same-clade leave-one-out checking. Assignment uses nearest-control SNP differences divided by comparable sites; tied, insufficiently comparable or otherwise unsupported samples remain unassigned. Results are **provisional**, not calibrated lineage probabilities or transmission clusters.

### Custom AMR gene map and list

The built-in B8441 V2/V3 files in `assets/amr/` use the following tab-separated fields:

```tsv
locus_tag	gene_name	drug_class	high_impact_review	description
GENE_001	ERG11	Azoles	false	Example target gene
```

The minimum required gene-map columns are `locus_tag` and `gene_name`. A gene list is a plain text file with one locus tag or gene name per line. A custom map/list can be used for other fungal species; gene annotations must correspond to the supplied GenBank assembly.

### Optional AMR catalogue

```tsv
gene_name	variant	drug_class	evidence_level	interpretation	reference_doi
ERG11	Y132F	Azoles	Example evidence level	Example interpretation	
```

The required columns are `gene_name`, `variant`, and `evidence_level`. Values above illustrate **format only**, not curated resistance assertions. Catalogue matching uses the reported amino-acid change or HGVS protein notation. Curate evidence, organism, reference numbering and interpretation before use. Without a catalogue, an observed variant is not automatically a resistance determinant.

## Outputs

Outputs are published under `--resultsDir` (some large intermediate files are symlinks into Nextflow's work directory):

```text
results/
├── qc/
│   ├── raw_fastqc/                 # when trimming/QC enabled
│   ├── clean_fastqc/               # when trimming/QC enabled
│   ├── multiqc/{raw,clean}/        # when trimming/QC enabled
│   └── alignment_coverage/        # sample and cohort coverage TSVs
├── trimmed/                       # when trimming enabled
├── reference/{masked,index}/
├── align/                         # BAMs, indexes and duplicate metrics
├── variants/
│   ├── raw_per_sample/
│   ├── filtered_per_sample/
│   ├── merged/
│   ├── reheadered/
│   ├── normalized/
│   ├── soft_filtered/
│   ├── final_vcf/                 # final.pass.vcf.gz and index
│   └── msa/                       # canonical SNP outputs
├── phylogeny/{iqtree,rapidnj,snpdists}/
├── annotation/{snpeff,amr}/
├── clade_assignment/              # optional
├── assemblies/                    # optional SPAdes and SeqFu outputs
├── pipeline_info/                 # versions and run provenance
└── report/<prjName>_fpg_report.html
```

**Key deliverables**

| File | Meaning |
| --- | --- |
| `variants/msa/fpg_snp_aln.fa` | Canonical SNP-only alignment, including `reference`. |
| `variants/msa/fpg_snp_sites.tsv` | Coordinates and source records for each alignment column. |
| `variants/msa/fpg_snp_alignment_qc.tsv` | Alignment dimensions and ambiguous-base counts. |
| `variants/msa/fpg_snp_distances.tsv` | Raw pairwise SNP differences. |
| `variants/msa/fpg_snp_comparable_sites.tsv` | Pairwise comparable A/C/G/T sites. |
| `variants/msa/fpg_snp_manifest.json` | Alignment inputs, outputs, checksums and provenance. |
| `annotation/amr/<prjName>_amr_mutations.tsv` | Targeted variant annotations and review flags, if enabled. |
| `annotation/amr/<prjName>_amr_sample_matrix.tsv` | Per-sample variant genotype states, if enabled. |
| `clade_assignment/<prjName>_cauris_clades.tsv` | Provisional clades and control diagnostics, if enabled. |
| `pipeline_info/software_versions.yml` | Aggregated process tool versions. |
| `pipeline_info/tool_versions_manifest.tsv` | Tool versions and runtime backend details. |
| `pipeline_info/run_provenance.json` | Pipeline/commit, selected filter, ploidy and reference checksums. |
| `report/<prjName>_fpg_report.html` | Portable offline HTML run summary. |

The HTML report embeds charts and a phylogram without a CDN or external JavaScript dependency. Its heatmap is omitted above 40 taxa to keep the file manageable; the full TSV matrix remains available.

## Interpretation and limitations

1. **`bcftools merge -0` is intentional in v2.0.0.** An absent per-sample variant record is represented as a reference genotype. This does **not** prove that the sample was callable at that position. Review alignment coverage and comparable-site QC; a zero-`N` alignment alone does not establish whole-genome callability. Changing merge semantics is deferred pending validation.
2. **SNP distances are conditional on reference and filtering.** They are differences across retained SNP columns, not genome-wide callable-base distances. Compare cohorts only when reference, calling and filtering methods are compatible. No automatic transmission threshold is implemented.
3. **Haploid alignment contract:** Explicit missing genotypes become `N`; unexpected diploid/heterozygous genotypes are rejected by the canonical converter. Diploid calling support should not be interpreted as validated end-to-end diploid phylogenetics.
4. **Clade calls are provisional:** The nearest-control method requires suitable control representation and comparable sites. It does not exclude clades absent from the panel. Cohort `INFO/AF` filters may obscure minority-clade markers.
5. **AMR screening is evidence-aware, not phenotypic prediction:** `catalogued_marker` reflects a match to the user-supplied catalogue; high-impact and uncatalogued variants require expert review. Genotypic findings do not replace antifungal susceptibility testing (AST/MIC).
6. **Provenance scope:** The current run manifest captures key configuration fields, reference SHA-256 checksums, Git commit, tool versions and backends. It is **not** a complete capture of every effective Nextflow parameter or executed shell command; retain launch commands, configuration files, `.nextflow.log` and trace/report files for full reproducibility.
7. **Short-read scope:** ONT/PacBio input, automatic species identification, and automated outbreak/transmission cluster classification are not implemented.

## Verification

From the repository root:

```bash
python3 -m unittest discover -s tests -v
nextflow lint main.nf main_fpg.nf nextflow.config FungiPhyloGen.config conf/modules.config conf/containers.config workflows/fpg.nf modules/*.nf
python3 scripts/verify_containers.py --config conf/containers.config
```

The repository includes tests for SNP reconstruction, missingness and matrices, AMR reporting, clade controls, provenance, offline reporting, and environment/container policies. The v2.0.0 changelog records an 82-sample *C. auris* V2 regression, five-isolate *C. auris* V3 and *C. parapsilosis* tests, and a nine-sample multi-clade *C. auris* test. **These are repository-recorded validations, not tests rerun as part of this README revision.** Before merging, run the suite and Nextflow checks against the final branch and perform an appropriate end-to-end smoke test.

See `docs/SPEC.md`, `CHANGELOG.md`, and `validation/` for technical contracts and validation context.

## Troubleshooting

- **Invalid filter profile:** Select an exact key from `params.filters` in `nextflow.config`. Execution profiles (`standard`, `slurm`, `docker`) and biological filter profiles (`cauris`, `crypto`, etc.) are different settings.
- **Missing inputs or unexpected sample IDs:** Check the exact samplesheet header, unique IDs, FASTQ paths, and the FASTA/GenBank assembly pairing. For Slurm, paths must be readable on compute nodes.
- **Conda environment not found:** Confirm that `--condaCacheDir` points to the parent of `fpgAlign`, `fpgCallVariants`, and the other named environments. The development Slurm default is site-specific.
- **Container or scheduler failure:** Check pinned image availability in `conf/containers.config`, registry/network access, cluster partition (`process.queue`), resource limits and `.nextflow.log`.
- **No final PASS SNPs:** `FILTERVCF` only emits its final VCF when at least one PASS variant remains. Review per-sample filters and the selected cohort exclusion expression rather than interpreting absent phylogeny output as a successful zero-SNP analysis.
- **Missing output symlinks:** Some intermediate outputs are published as symlinks to the Nextflow work directory. Do not delete `work/` until needed files have been archived independently.
- **AMR locus mismatch:** Check that the B8441 V2 or V3 locus map matches the annotation used for SnpEff. The workflow does not convert between locus namespaces.

## Credits and software citations

<img src="https://github.com/Terra-Informatix-Pty-Ltd/Intro-To-Linux/blob/main/Wits-Mycology-Logo_Screenshot%202025-08-10%20115556.png?raw=true" align="right" width="130" alt="Wits Mycology logo">
<img src="https://github.com/Terra-Informatix-Pty-Ltd/Intro-To-Linux/blob/main/BioInfoX-log.png?raw=true" align="right" width="130" alt="BioinfoX logo">

**FungiPhyloGen** was developed by [Stanford Kwenda](https://www.linkedin.com/in/stanford-kwenda-7bb87530/) with the contributors listed in `CITATION.cff`.

### How to cite FungiPhyloGen

If you use this pipeline in your research, please cite:

> Kwenda, S., Mwamba, T. M., Naicker, S., Maphanga, T. G., Nzimande, S. P., Jallow, S., & Govender, N. P. (2026). *FungiPhyloGen: A Nextflow pipeline for fungal genomic epidemiology* (v2.0.0). Zenodo. https://doi.org/10.5281/zenodo.18097753

The DOI above is the existing repository-linked Zenodo identifier. Confirm the final version-specific record and DOI when publishing v2.0.0.

### Software references

Please also cite the underlying software relevant to your analyses:

- **Nextflow:** Di Tommaso, P., et al. (2017). Nextflow enables reproducible computational workflows. *Nature Biotechnology*.
- **FastQC:** Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data.
- **Trim Galore:** Krueger, F. (2015). Trim Galore.
- **BWA:** Li, H., & Durbin, R. (2009). Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics*.
- **SAMtools and BCFtools:** Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*.
- **SnpEff:** Cingolani, P., et al. (2012). A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly*.
- **snp-dists:** Seemann, T. (2020). snp-dists: Pairwise SNP distance matrix from a FASTA sequence alignment.
- **IQ-TREE 2:** Minh, B. Q., et al. (2020). IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. *Molecular Biology and Evolution*.
- **RapidNJ:** Simonsen, M., et al. (2011). Rapid neighbour-joining. *WABI*.
- **MultiQC:** Ewels, P., et al. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*.
- **Picard:** Broad Institute. *Picard Toolkit*. Broad Institute, GitHub repository. https://github.com/broadinstitute/picard (software citation; see also RRID:SCR_006525).
- **MUMmer:** Kurtz, S., Phillippy, A., Delcher, A. L., et al. (2004). Versatile and open software for comparing large genomes. *Genome Biology*, 5, R12. https://doi.org/10.1186/gb-2004-5-2-r12
- **BEDTools:** Quinlan, A. R., & Hall, I. M. (2010). BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics*, 26(6), 841–842. https://doi.org/10.1093/bioinformatics/btq033
- **SPAdes:** Bankevich, A., Nurk, S., Antipov, D., et al. (2012). SPAdes: A New Genome Assembly Algorithm and Its Applications to Single-Cell Sequencing. *Journal of Computational Biology*, 19(5), 455–477. https://doi.org/10.1089/cmb.2012.0021
- **SeqFu:** Telatin, A., Fariselli, P., & Birolo, G. (2021). SeqFu: A Suite of Utilities for the Robust and Reproducible Manipulation of Sequence Files. *Bioengineering*, 8(5), 59. https://doi.org/10.3390/bioengineering8050059


## License

MIT. See [`LICENSE`](LICENSE).
