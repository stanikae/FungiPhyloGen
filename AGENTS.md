# AGENTS.md — FungiPhyloGen Engineering & Scientific Guardrails

## Repository Rules
- Pipeline engine: Nextflow DSL2 (`nextflow.enable.dsl = 2`) compatible with Nextflow >=24.04 and 26.x **default v2 syntax parser**.
- Never use deprecated `addParams(...)` or mutate `params.*` inside workflow files.
- Never hardcode local filesystem paths, Conda internal jar version paths (e.g., `picard-2.27.4-0`, `snpsift-5.1-0`), or search `$workDir` dynamically inside a process script.
- Every process must declare `tag`, `label`, `conda`, `container` (pinned version tag, never `:latest`), `set -euo pipefail` in bash scripts, and emit `versions.yml`.

## Scientific Non-Negotiables
- **Do NOT change `bcftools merge -0` or filter profile thresholds** in v2.0.0 unless explicitly instructed and accompanied by an updated validation audit.
- **Do NOT add secondary biological filtering** inside `scripts/fpg_vcf_to_snp_alignment.py`.
- **Distinguish depth of coverage from breadth of coverage** explicitly in all QC scripts, column names, and docs.
- **Never substitute or auto-switch fungal reference genomes**; fail fast on missing or mismatched `--refseq`/`--gbk`.
- **Sample identity:** `sampleID` from `samplesheet.csv` must flow unmodified into BAM `@RG SM`, BCF/VCF headers, FASTA headers, SNP matrices, trees, clade reports, and AMR tables—zero downstream `sed` suffix-stripping hacks.
- **Legacy code ban:** Do not reintroduce `vcfSnpsToFasta.py`, `vcf2phylip.py`, or `templates/broad-fungalgroup/`.

## Coding & Testing Workflow
- Work on **one atomic sprint / module group per PR or session**.
- Read `docs/SPEC.md` before modifying any file.
- Every Python script in `scripts/` must have unit tests under `tests/` using only Python 3.10 standard library (unless an approved dependency is declared in `lib/`).
- Verification gate before marking a task complete:
  1. `python3 -m unittest discover -s tests -v` passes with 0 failures.
  2. `nextflow inspect` / dry-run syntax check passes on Nextflow 26.x **without** `NXF_SYNTAX_PARSER=v1`.
  3. Summarize exact files changed, any parameter/output changes, and any impact on existing cached results.
