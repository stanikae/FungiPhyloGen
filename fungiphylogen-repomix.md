This file is a merged representation of a subset of the codebase, containing files not matching ignore patterns, combined into a single document by Repomix.

# File Summary

## Purpose
This file contains a packed representation of a subset of the repository's contents that is considered the most important context.
It is designed to be easily consumable by AI systems for analysis, code review,
or other automated processes.

## File Format
The content is organized as follows:
1. This summary section
2. Repository information
3. Directory structure
4. Repository files (if enabled)
5. Multiple file entries, each consisting of:
  a. A header with the file path (## File: path/to/file)
  b. The full contents of the file in a code block

## Usage Guidelines
- This file should be treated as read-only. Any changes should be made to the
  original repository files, not this packed version.
- When processing this file, use the file path to distinguish
  between different files in the repository.
- Be aware that this file may contain sensitive information. Handle it with
  the same level of security as you would the original repository.

## Notes
- Some files may have been excluded based on .gitignore rules and Repomix's configuration
- Binary files are not included in this packed representation. Please refer to the Repository Structure section for a complete list of file paths, including binary files
- Files matching these patterns are excluded: work/**, .nextflow*, .git/**, results/**, *.html, *.bam, *.bai, *.vcf*, *.bcf*, *.fastq*, *.fq*, *.fna, *.fa, *.gbff, *.gbk
- Files matching patterns in .gitignore are excluded
- Files matching default ignore patterns are excluded
- Files are sorted by Git change count (files with more changes are at the bottom)

# Directory Structure
````
assets/
  amr/
    cauris_b8441_v2_genes.tsv
    cauris_b8441_v3_genes.tsv
  sample_file.csv
conf/
  containers.config
  modules.config
docs/
  SPEC.md
lib/
  align.yml
  callVar.yml
  fpgDenovo.yml
  fpgSNPannotation.yml
  fpgtrimReads.yml
  fpgVcf2FastaEnv.yml
  mask.yml
  phylo.yml
modules/
  annotate.nf
  bwaAlign.nf
  callVariants.nf
  caurisClades.nf
  denovo.nf
  fastqc.nf
  indexref.nf
  multiqc.nf
  phyloTrees.nf
  report.nf
  targetedAmr.nf
  trimreads.nf
  versions.nf
scripts/
  clean_report_v2.py
  fix_fastq_names.sh
  fpg_cauris_clades.py
  fpg_collect_provenance.py
  fpg_generate_report.py
  fpg_targeted_amr.py
  fpg_targeted_gene_mutations.sh
  fpg_vcf_to_snp_alignment.py
  pull_containers.sh
  rename_sample_names.R
  verify_containers.py
tests/
  test_conda_and_containers.py
  test_fpg_cauris_clades.py
  test_fpg_collect_provenance.py
  test_fpg_generate_report.py
  test_fpg_targeted_amr.py
  test_fpg_vcf_to_snp_alignment.py
validation/
  cohort_20/
    cohort20_erg11_snpeff.tsv
    cohort20_erg11_stage_audit.tsv
    summary.md
  vcf_snp_alignment/
    expected/
      split_site_expected_comparable_sites.tsv
      split_site_expected_distances.tsv
      split_site_expected_sites.tsv
    tools/
      compare_snp_distance_matrices.py
    README.md
    split_site_regression.md
  cauris_filter_baseline.md
workflows/
  fpg.nf
.gitignore
.repomixignore
AGENTS.md
CHANGELOG.md
CITATION.cff
FungiPhyloGen.config
main_fpg.nf
main.nf
nextflow.config
README.md
setup_envs_osx.sh
setup_envs.sh
VERSION
````

# Files

## File: assets/sample_file.csv
````
sampleID,read1,read2
1306-DS,/home/stan/fungal-genomics/test-data/raw/1306-DS_S5_L001_R1_001.fastq.gz,/home/stan/fungal-genomics/test-data/raw/1306-DS_S5_L001_R2_001.fastq.gz
811-ND,/home/stan/fungal-genomics/test-data/raw/811-ND_S4_L001_R1_001.fastq.gz,/home/stan/fungal-genomics/test-data/raw/811-ND_S4_L001_R2_001.fastq.gz
````

## File: scripts/fix_fastq_names.sh
````bash
#!/bin/bash

################################################
# Small script to create comma-separated input file
# Written by Stan Kwenda - NICD-SCF
# Date: 2020-10-08

# Change log
# Modified: 2022-11-16
# 	    2023-06-17: 
#		     - Combine 1st and 2nd script (fastq renamer) into one script
#		     - Convert 1st script into a function
#		     - See below for user input
################################################

# Notes:
# pathDir ==> Absolute path to paired-end reads directory
# outFile ==> Absolute path to output file (preferably create this file in your project directory - work directory)

set -e
set -x

# Usage information
if [ $# != 2 ];
 then
        echo "Usage: `basename $0` [path to fastq files] [path for new sample index to be created by this script]"
        exit
fi


declare -x SCRIPTPATH="$( cd "$(dirname "$0")" >/dev/null 2>&1 ; pwd -P )"
echo "$SCRIPTPATH"

# create function
create_index () {
	pathDir=$1
	outFile=$2

	#  generate input file with header
	echo "sampleID,read1,read2" > $outFile

	for name in $(ls $pathDir | grep R1)
	  do
     		#nam=$(echo $name | cut -d_ -f1)
     		nam=$(echo $name | awk -F '_R{1,2}' '{print $1}')
     		paste -d "," <(echo $nam) <(find $pathDir -name "${nam}*R1*fastq*") <(find $pathDir -name "${nam}*R2*fastq*")
	done >> $outFile

}

# Execute function
create_index "$1" "$2"


# Remove underscores
Rscript $SCRIPTPATH/rename_sample_names.R "$2"


# create final sample sheet (index)
indexDir=$(dirname "$2")
newIndex="$indexDir"/samplesheet.csv
create_index "$1" "$newIndex"
````

## File: scripts/fpg_targeted_gene_mutations.sh
````bash
#!/bin/bash

snpeffVCF=$1
geneList=$2
outVCF=$3
outFile=$4


CONDA_BASE=$(conda info --base)

jar_path=$CONDA_BASE/envs/fpgTargetedGeneAnalysis/share/snpsift-5.1-0

cat $snpeffVCF | \
	java -jar $jar_path/SnpSift.jar filter --set $geneList "(ANN[*].EFFECT has 'missense_variant') && (ANN[*].GENE in SET[0]) " > $outVCF


# conda activate fpgCallVariants

SAMPLESVCF=$(bcftools query -l $outVCF | tr '\n' '|')

echo -e "CONTIG|POSITION|TYPE|QUALITY_SCORE|REF|ALT|ALLELE|ANNOTATION|PUTATIVE_IMPACT|GENENAME|GENEID|FEATURETYPE|FEATUREID|TRANSCRIPTBIOTYPE|RANK|HGVS.c|HGVS.p|cDNAposition|CDSposition|PROTEINposition|DISTANCE2FEATURE|ERRORS|$SAMPLESVCF" > filtered_header.txt

bcftools query -f '%CHROM|%POS|%TYPE|%QUAL|%REF|%ALT|%INFO/ANN{0}|[%GT|]\n' $outVCF | grep "missense_variant" >> filtered_variants.txt

#cat filtered_header.txt filtered_variants.txt > FKS1_ERG11_c_auris.txt
cat filtered_header.txt filtered_variants.txt > $outFile
````

## File: scripts/rename_sample_names.R
````r
#!/usr/bin/env Rscript

# date_var <- as.Date(date(), format = "%a %b %d %H:%M:%S %Y")

###########################################################################
# Written by: Stan Kwenda
# Date: 2023-03-27
#
# Script to to rename input fastq files 
# 1. The nf-FungiPhylogen workflow splits fastq files on the first underscore to get sampleID 
# 2. This script replaces underscores (_) with dashes (-) in sampleIDs and renames the fastq files
# 3. It is recommended to run this script before launcihing the nf-FungiPhylogen workflow to avoid 
#    getting unexpected results or errors about duplicate sampleIDs
#
# This script only takes one input file, samplesheet, created by the precursor script: createSampleInputFile.sh provided together with this script in the scripts directory 
# It's important to rerun createSampleInputFile.sh after renaming fastq files to create the final sample shaeet

###########################################################################
args <- commandArgs(TRUE)
print(args[1])

# Data load ---------------------------------------------------------------
filepath <- file.path(args[1])
outDir <- dirname(filepath)
filename <- paste0(sub('\\..*$', '',  basename(filepath)),"_new.csv")
outpath <- file.path(paste(outDir,filename,sep = "/"))


df1 <- read.csv(filepath)

# Rename sample ids -------------------------------------------------------

len <- nrow(df1)
cols <- ncol(df1)

nudf <- data.frame(matrix(NA,nrow = len, ncol = 4))
renameDF <- data.frame(matrix(NA,nrow = len, ncol = 4))


for (i in (1:len)){ #print(i)}
  oldID <- df1[i,1]
  nuID <- gsub("_","-",oldID) #str_replace_all(oldID,"_","-")
  
  
  read1 <- df1[i,2]
  r1 <- gsub("-","_",read1)
  repID <- gsub("-","_",oldID)
  rd1 <- gsub(repID,nuID,r1) #str_replace(read1,oldID,nuID)
  
  read2 <- df1[i,3]
  r2 <- gsub("-","_",read2)
  rd2 <- gsub(repID,nuID,r2) #str_replace(read2,oldID,nuID)
    
  
  nudf[i,1] <- oldID
  nudf[i,2] <- nuID
  nudf[i,3] <- rd1
  nudf[i,4] <- rd2
  
  
  renameDF[i,1] <- read1
  renameDF[i,2] <- rd1
  renameDF[i,3] <- read2
  renameDF[i,4] <- rd2
  
}

names(nudf) <- c("old_id","sampleID","read1","read2")
# head(nudf)

# Write new sample sheet to file ------------------------------------------


write.csv(nudf, file = outpath,row.names=F,quote = F)


# Rename fastq files using new ID -----------------------------------------
names(renameDF) <- c("read1","newread1","read2","newread2")
# head(renameDF)
write.csv(renameDF, file = "rename_reads_test.csv",row.names=F,quote = F)

for(j in (1:nrow(renameDF))){ #print(j)}
  
  # get path
  dir1 <- dirname(renameDF[j,1])
  if(dir.exists(dir1)){
    setwd(dir = dir1)
    # read1
    old1=basename(renameDF[j,1])
    new1=basename(renameDF[j,2])
    file.rename(old1,new1)
    # read2
    old2=basename(renameDF[j,3])
    new2=basename(renameDF[j,4])
    file.rename(old2,new2)
  }
  
  
  
  
}


# End ---------------------------------------------------------------------
````

## File: assets/amr/cauris_b8441_v2_genes.tsv
````
locus_tag	gene_name	drug_class	high_impact_review	description
B9J08_001448	ERG11	Azoles	false	Lanosterol 14-alpha-demethylase; azole target
B9J08_000964	FKS1	Echinocandins	true	1,3-beta-glucan synthase; echinocandin target
B9J08_004820	TAC1b	Azoles	false	Transcriptional regulator of azole-efflux pathways
B9J08_004061	MRR1	Azoles/Multidrug	false	Regulator of the Mrr1/Mdr1 azole-resistance pathway
B9J08_000164	CDR1	Azoles	false	ABC transporter; azole efflux pump
B9J08_004076	FUR1	Flucytosine	true	Uracil phosphoribosyltransferase; flucytosine pathway
B9J08_002435	FCY2	Flucytosine	true	Cytosine permease; flucytosine uptake
B9J08_003737	ERG3	Azoles/Polyenes	true	Sterol C-5 desaturase
B9J08_005340	ERG6	Polyenes	true	Sterol 24-C-methyltransferase
B9J08_000401	FLO8	Experimental/Multidrug	false	Transcription factor; experimental multidrug-resistance candidate
B9J08_003102	MEC3	Experimental/Polyenes	false	DNA-damage checkpoint protein
B9J08_001356	PEA2	Experimental/Other	false	Polarisome/cell-polarisation component
B9J08_003232	CIS2	Experimental/Echinocandins	false	Gamma-glutamyltransferase; experimental echinocandin-resistance candidate
````

## File: assets/amr/cauris_b8441_v3_genes.tsv
````
locus_tag	gene_name	drug_class	high_impact_review	description
B9J08_03698	ERG11	Azoles	false	Lanosterol 14-alpha-demethylase; azole target
B9J08_02922	FKS1	Echinocandins	true	1,3-beta-glucan synthase; echinocandin target
B9J08_04780	TAC1b	Azoles	false	Transcriptional regulator of azole-efflux pathways
B9J08_01918	MRR1	Azoles/Multidrug	false	Regulator of the Mrr1/Mdr1 azole-resistance pathway
B9J08_02123	CDR1	Azoles	false	ABC transporter; azole efflux pump
B9J08_01933	FUR1	Flucytosine	true	Uracil phosphoribosyltransferase; flucytosine pathway
B9J08_05445	FCY2	Flucytosine	true	Cytosine permease; flucytosine uptake
B9J08_01595	ERG3	Azoles/Polyenes	true	Sterol C-5 desaturase
B9J08_04223	ERG6	Polyenes	true	Sterol 24-C-methyltransferase
B9J08_02359	FLO8	Experimental/Multidrug	false	Transcription factor; experimental multidrug-resistance candidate
B9J08_00960	MEC3	Experimental/Polyenes	false	DNA-damage checkpoint protein
B9J08_03606	PEA2	Experimental/Other	false	Polarisome/cell-polarisation component
B9J08_01093	CIS2	Experimental/Echinocandins	false	Gamma-glutamyltransferase; experimental echinocandin-resistance candidate
````

## File: lib/align.yml
````yaml
name: fpgAlign
channels:
  - conda-forge
  - bioconda
dependencies:
  - bwa=0.7.17
  - samtools=1.16.1
  - picard=2.27.4
````

## File: lib/fpgDenovo.yml
````yaml
name: fpgDenovo
channels:
  - conda-forge
  - bioconda
dependencies:
  - spades=3.15.5
  - seqfu=1.16.0
````

## File: lib/fpgSNPannotation.yml
````yaml
name: fpgTargetedGeneAnalysis
channels:
  - conda-forge
  - bioconda
dependencies:
  - snpsift=5.1
````

## File: lib/fpgtrimReads.yml
````yaml
name: fpgtrimReads
channels:
  - conda-forge
  - bioconda
dependencies:
  - fastqc=0.11.9
  - trim-galore=0.6.7
  - multiqc=1.13
````

## File: lib/mask.yml
````yaml
name: fpgMaskRepeats
channels:
  - conda-forge
  - bioconda
dependencies:
  - mummer=3.23
  - bedtools=2.30.0
````

## File: lib/phylo.yml
````yaml
name: fpgPhylogen
channels:
  - conda-forge
  - bioconda
dependencies:
  - iqtree=2.2.0.3
  - rapidnj=2.3.2
  - snp-dists=0.8.2
````

## File: modules/caurisClades.nf
````
process CAURIS_CLADE_ASSIGN {
    tag "${filter_profile}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path distances
    path comparable
    path manifest
    path controls, stageAs: 'clade_controls.tsv'
    path classifier, stageAs: 'fpg_cauris_clades.py'
    val filter_profile
    val effective_filter

    output:
    path "${params.prjName}_cauris_clades.tsv",           emit: tsv
    path "${params.prjName}_cauris_clades_manifest.json", emit: manifest
    path "versions.yml",                                  emit: versions

    script:
    def escaped_filter = effective_filter.replace("'", "'\"'\"'")
    def runtime_env    = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 fpg_cauris_clades.py \\
        --distances "${distances}" \\
        --comparable "${comparable}" \\
        --manifest "${manifest}" \\
        --controls clade_controls.tsv \\
        --profile "${filter_profile}" \\
        --effective-filter '${escaped_filter}' \\
        --output-prefix "${params.prjName}_cauris_clades"

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    CLADE_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' fpg_cauris_clades.py)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_cauris_clades: "\${CLADE_VER}"
    END_VERSIONS
    """
}
````

## File: modules/targetedAmr.nf
````
process TARGETED_AMR {
    tag "${params.prjName}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path ann_vcf
    path amr_script
    path gene_map
    path gene_list
    path catalogue

    output:
    path "${params.prjName}_amr_mutations.tsv",     emit: mutations
    path "${params.prjName}_amr_sample_matrix.tsv", emit: matrix
    path "${params.prjName}_amr_manifest.json",     emit: manifest
    path "versions.yml",                            emit: versions

    script:
    def map_arg     = gene_map  ? "--gene-map \"${gene_map}\""   : ''
    def list_arg    = gene_list ? "--gene-list \"${gene_list}\"" : ''
    def cat_arg     = catalogue ? "--catalogue \"${catalogue}\"" : ''
    def eff_arg     = params.amr_effects ? "--effects \"${params.amr_effects}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 "${amr_script}" \\
        --vcf "${ann_vcf}" \\
        --output-prefix "${params.prjName}" \\
        ${map_arg} \\
        ${list_arg} \\
        ${cat_arg} \\
        ${eff_arg}

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    AMR_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' "${amr_script}")
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_targeted_amr: "\${AMR_VER}"
    END_VERSIONS
    """
}
````

## File: modules/versions.nf
````
process COLLECT_VERSIONS {
    tag "provenance"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path version_files, stageAs: 'versions_*.yml'
    path provenance_script
    path version_file
    path refseq
    path gbk
    val git_commit
    val active_filter

    output:
    path "software_versions.yml",      emit: yml
    path "tool_versions_manifest.tsv", emit: tsv
    path "run_provenance.json",        emit: json

    script:
    def escaped_filter = active_filter.replace("'", "'\"'\"'")
    def engine = workflow.containerEngine ?: 'none'
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 "${provenance_script}" \\
        --version-files versions_*.yml \\
        --output-dir . \\
        --pipeline-version-file "${version_file}" \\
        --git-commit "${git_commit}" \\
        --nextflow-version "${workflow.nextflow.version}" \\
        --execution-profile "${workflow.profile}" \\
        --container-engine "${engine}" \\
        --project-name "${params.prjName}" \\
        --filter-profile "${params.filter_profile}" \\
        --effective-filter '${escaped_filter}' \\
        --ploidy "${params.ploidy}" \\
        --refseq "${refseq}" \\
        --gbk "${gbk}"
    """
}
````

## File: scripts/clean_report_v2.py
````python
import pandas as pd
import sys
import os

# Usage: python clean_report_final.py targeted_final.csv > summary_report.csv

# 1. Exact Gene Mapping Provided by User
gene_map = {
    "B9J08_01595": "ERG3",
    "B9J08_03698": "ERG11",
    "B9J08_02359": "FLO8",
    "B9J08_00960": "MEC3",
    "B9J08_04780": "TAC1b",
    "B9J08_02922": "FKS1",
    "B9J08_03606": "PEA2",
    "B9J08_01093": "CIS2",
    "B9J08_01933": "FUR1",
    "B9J08_02123": "CDR1",
    "B9J08_01918": "MRR1",
    "B9J08_05449": "rpsU"
}

def clean_snp_report(file_path):
    # Read the pipe-delimited file
    try:
        df = pd.read_csv(file_path, sep='|')
    except Exception as e:
        sys.exit(f"Error reading file: {e}")

    # Remove empty trailing column (common with pipe delimiters)
    df = df.dropna(axis=1, how='all')

    # Clean Column Headers (Remove _sorted_marked.bam)
    df.columns = [c.replace('_sorted_marked.bam', '').strip() for c in df.columns]

    # Map Locus Tags to Gene Names
    # If a tag is NOT in the map, it remains as the original ID
    df['GENENAME'] = df['GENEID'].map(gene_map).fillna(df['GENEID'])

    # Define metadata vs sample columns
    # Based on standard output, samples start after 'ERRORS' column
    try:
        start_idx = df.columns.get_loc("ERRORS") + 1
    except KeyError:
        # Fallback if ERRORS column missing
        start_idx = 22 
    
    sample_cols = df.columns[start_idx:]

    # Prepare output list
    results = []

    for _, row in df.iterrows():
        gene = row['GENENAME']
        locus = row['GENEID'] # Original locus tag
        mutation = row['HGVS.p'] if pd.notna(row['HGVS.p']) and str(row['HGVS.p']).strip() != '' else row['HGVS.c']
        dna_change = row['HGVS.c']
        impact = row['PUTATIVE_IMPACT']
        
        # Find which samples have '1' (Present)
        present_in = []
        for sample in sample_cols:
            val = row[sample]
            # Check for 1 (integer or string representation)
            if val == 1 or val == '1':
                present_in.append(sample)
        
        # Only add if at least one sample has mutation
        if present_in:
            results.append({
                "Locus_tag": locus,  # First column as requested
                "Gene": gene,        # Second column
                "Protein Change": mutation,
                "DNA Change": dna_change,
                "Impact": impact,
                "Samples": ", ".join(present_in)
            })

    # Create cleaned DataFrame
    clean_df = pd.DataFrame(results)
    
    # Sort by Gene for readability
    if not clean_df.empty:
        clean_df = clean_df.sort_values(by="Gene")
        # Use to_csv instead of to_markdown to avoid dependencies
        print(clean_df.to_csv(index=False))
    else:
        print("No mutations found in target genes.")

if __name__ == "__main__":
    if len(sys.argv) > 1:
        clean_snp_report(sys.argv[1])
    else:
        print("Usage: python clean_report_final.py <input_file>")
````

## File: scripts/fpg_cauris_clades.py
````python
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

VERSION = "1.0.0"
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
        if next(reader, None) != ["matrix_id", "clade"]:
            raise ValueError("control TSV header must be: matrix_id, clade (tab-separated)")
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
            "minority-clade markers in imbalanced cohorts; consider --filter_profile "
            "cauris_all for multi-clade typing"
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
    parser.add_argument("--profile", choices=ELIGIBLE_PROFILES, required=True)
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
````

## File: scripts/fpg_collect_provenance.py
````python
#!/usr/bin/env python3
"""Aggregate per-process tool versions into software_versions.yml,
tool_versions_manifest.tsv, and run_provenance.json.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = "1.0"


class ProvenanceError(RuntimeError):
    """Raised when version YAML inputs are malformed or conflicting."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def strip_quotes(value: str) -> str:
    text = value.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1]
    return text


def parse_version_file(path: Path) -> dict[str, dict[str, str]]:
    parsed: dict[str, dict[str, str]] = {}
    current_process: str | None = None
    for line_num, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if not raw.startswith((" ", "\t")):
            if not stripped.endswith(":"):
                raise ProvenanceError(
                    f"{path}:{line_num}: expected process heading ending with ':'"
                )
            current_process = strip_quotes(stripped[:-1])
            if not current_process:
                raise ProvenanceError(f"{path}:{line_num}: empty process name")
            parsed.setdefault(current_process, {})
        else:
            if current_process is None:
                raise ProvenanceError(
                    f"{path}:{line_num}: indented tool entry without process heading"
                )
            if ":" not in stripped:
                raise ProvenanceError(
                    f"{path}:{line_num}: expected 'key: value' entry"
                )
            key, val = stripped.split(":", 1)
            tool = strip_quotes(key)
            version = strip_quotes(val)
            if not tool:
                raise ProvenanceError(f"{path}:{line_num}: empty tool key")
            parsed[current_process][tool] = version
    return parsed


def split_runtime(runtime_value: str | None) -> tuple[str, str]:
    if not runtime_value:
        return "unknown", "unknown"
    if ":" in runtime_value:
        backend, detail = runtime_value.split(":", 1)
        return backend.strip() or "unknown", detail.strip() or "unknown"
    return runtime_value.strip(), "unknown"


def merge_version_files(paths: list[Path]) -> dict[str, dict]:
    merged: dict[str, dict] = {}
    for path in sorted(paths):
        entries = parse_version_file(path)
        for process_name, kv in entries.items():
            runtime_raw = kv.get("_runtime")
            backend, env_or_image = split_runtime(runtime_raw)
            record = merged.setdefault(
                process_name,
                {
                    "backend": backend,
                    "environment_or_image": env_or_image,
                    "tools": {},
                },
            )
            if record["backend"] == "unknown" and backend != "unknown":
                record["backend"] = backend
                record["environment_or_image"] = env_or_image
            for tool, version in kv.items():
                if tool == "_runtime":
                    continue
                existing = record["tools"].get(tool)
                if existing is not None and existing != version:
                    raise ProvenanceError(
                        f"Conflicting versions for {process_name} / {tool}: "
                        f"{existing!r} vs {version!r}"
                    )
                record["tools"][tool] = version
    if not merged:
        raise ProvenanceError("No process tool versions were found in the input files.")
    return merged


def write_software_versions_yml(path: Path, merged: dict[str, dict]) -> None:
    lines: list[str] = []
    for process_name in sorted(merged):
        tools = merged[process_name]["tools"]
        if not tools:
            continue
        lines.append(f'"{process_name}":')
        for tool in sorted(tools):
            version = tools[tool].replace('"', '\\"')
            lines.append(f'    {tool}: "{version}"')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_manifest_tsv(path: Path, merged: dict[str, dict]) -> None:
    fields = ["process", "tool", "version", "backend", "environment_or_image"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for process_name in sorted(merged):
            rec = merged[process_name]
            for tool in sorted(rec["tools"]):
                writer.writerow(
                    {
                        "process": process_name,
                        "tool": tool,
                        "version": rec["tools"][tool],
                        "backend": rec["backend"],
                        "environment_or_image": rec["environment_or_image"],
                    }
                )


def file_metadata(path: Path | None) -> dict | None:
    if path is None:
        return None
    if not path.is_file():
        raise ProvenanceError(f"Referenced input file does not exist: {path}")
    return {
        "filename": path.name,
        "size_bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def read_pipeline_version(path: Path | None) -> str:
    if path is None:
        return "unknown"
    if not path.is_file():
        raise ProvenanceError(f"Pipeline version file not found: {path}")
    version = path.read_text(encoding="utf-8").strip()
    if not version:
        raise ProvenanceError(f"Pipeline version file is empty: {path}")
    return version


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--version-files", nargs="+", type=Path, required=True,
        help="Per-process versions.yml files to aggregate.",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    parser.add_argument("--pipeline-version-file", type=Path)
    parser.add_argument("--git-commit", default="unknown")
    parser.add_argument("--nextflow-version", default="unknown")
    parser.add_argument("--execution-profile", default="unknown")
    parser.add_argument("--container-engine", default="none")
    parser.add_argument("--project-name", default="unknown")
    parser.add_argument("--filter-profile", default="unknown")
    parser.add_argument("--effective-filter", default="unknown")
    parser.add_argument("--ploidy", type=int, default=1)
    parser.add_argument("--refseq", type=Path)
    parser.add_argument("--gbk", type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    merged = merge_version_files(args.version_files)
    pipeline_version = read_pipeline_version(args.pipeline_version_file)

    yml_path = args.output_dir / "software_versions.yml"
    tsv_path = args.output_dir / "tool_versions_manifest.tsv"
    json_path = args.output_dir / "run_provenance.json"

    write_software_versions_yml(yml_path, merged)
    write_manifest_tsv(tsv_path, merged)

    provenance = {
        "schema_version": SCHEMA_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "fungiphylogen": {
            "version": pipeline_version,
            "git_commit": args.git_commit,
        },
        "nextflow": {
            "version": args.nextflow_version,
            "profile": args.execution_profile,
            "container_engine": args.container_engine,
        },
        "collector_runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "run_configuration": {
            "project_name": args.project_name,
            "filter_profile": args.filter_profile,
            "effective_filter": args.effective_filter,
            "ploidy": args.ploidy,
            "merge_semantics": (
                "bcftools merge -0 (sparse per-sample records absent from a "
                "sample BCF are encoded as REF; see docs/SPEC.md)"
            ),
        },
        "references": {
            "refseq": file_metadata(args.refseq),
            "gbk": file_metadata(args.gbk),
        },
        "processes": {k: merged[k] for k in sorted(merged)},
    }
    json_path.write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ProvenanceError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
````

## File: scripts/fpg_targeted_amr.py
````python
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
````

## File: scripts/fpg_vcf_to_snp_alignment.py
````python
#!/usr/bin/env python3
"""Construct a canonical haploid SNP alignment from a FungiPhyloGen PASS VCF.

The input is expected to be the normalized, multi-sample, SNP-only
final.pass.vcf.gz produced by FungiPhyloGen.

This program does not apply biological variant-quality filters. It translates
the authoritative PASS VCF into:

- a canonical SNP FASTA alignment;
- a retained-site manifest;
- alignment QC;
- a raw SNP-difference matrix;
- a pairwise comparable-site matrix.

Normalized records sharing CHROM, POS and REF are reconstructed as one
biological nucleotide position.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from collections import Counter
from pathlib import Path
from typing import Iterator, TextIO

CANONICAL_BASES = frozenset("ACGT")
MISSING_GENOTYPES = frozenset({".", "./.", ".|."})
CONVERTER_VERSION = "1.2.0"


class AlignmentError(RuntimeError):
    """Raised when the input violates the FungiPhyloGen VCF contract."""


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Construct a canonical haploid SNP alignment and pairwise SNP "
            "distance matrices from a FungiPhyloGen final PASS VCF."
        )
    )
    parser.add_argument(
        "--vcf", required=True, type=Path,
        help="Input final.pass.vcf.gz or uncompressed VCF."
    )
    parser.add_argument(
        "--output-prefix", required=True, type=Path,
        help="Output prefix, for example results/fpg_snp."
    )
    parser.add_argument(
        "--line-width", type=int, default=80,
        help="FASTA line width. Default: 80."
    )
    parser.add_argument(
        "--pipeline-version-file", type=Path,
        help="File containing the FungiPhyloGen version, normally VERSION."
    )
    parser.add_argument(
        "--git-commit", default="unknown",
        help="FungiPhyloGen Git commit tested by the workflow."
    )
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    if not path.is_file():
        raise AlignmentError(f"Input VCF does not exist: {path}")
    if path.stat().st_size == 0:
        raise AlignmentError(f"Input VCF is empty: {path}")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def parse_header(path: Path) -> tuple[list[str], list[str]]:
    samples: list[str] = []
    contigs: list[str] = []
    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith("##contig=<ID="):
                token = line.split("##contig=<ID=", 1)[1]
                contig = token.split(",", 1)[0].split(">", 1)[0]
                contigs.append(contig)
            elif line.startswith("#CHROM"):
                fields = line.split("\t")
                if len(fields) < 10:
                    raise AlignmentError("The input VCF contains no sample columns.")
                samples = fields[9:]
                break
    if not samples:
        raise AlignmentError("The VCF #CHROM header was not found.")
    duplicates = sorted(name for name, count in Counter(samples).items() if count > 1)
    if duplicates:
        raise AlignmentError("Duplicate sample identifiers: " + ", ".join(duplicates))
    if "reference" in samples:
        raise AlignmentError("Sample name 'reference' is reserved.")
    return samples, contigs


def iter_records(path: Path, sample_count: int) -> Iterator[dict]:
    with open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            if raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            expected = 9 + sample_count
            if len(fields) < expected:
                raise AlignmentError(
                    f"Line {line_number}: expected at least {expected} fields, found {len(fields)}."
                )
            chrom, pos_text, _rid, ref, alt_text, qual, filt, info, fmt = fields[:9]
            sample_fields = fields[9:expected]
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise AlignmentError(
                    f"Line {line_number}: invalid POS value {pos_text!r}."
                ) from exc
            if filt != "PASS":
                raise AlignmentError(
                    f"{chrom}:{pos}: expected FILTER=PASS, found {filt!r}."
                )
            ref = ref.upper()
            alts = [allele.upper() for allele in alt_text.split(",")]
            if len(ref) != 1 or ref not in CANONICAL_BASES:
                raise AlignmentError(
                    f"{chrom}:{pos}: REF must be one of A,C,G,T; found {ref!r}."
                )
            if not alts or any(len(a) != 1 or a not in CANONICAL_BASES for a in alts):
                raise AlignmentError(
                    f"{chrom}:{pos}: every ALT must be one of A,C,G,T; found {alt_text!r}."
                )
            if ref in alts:
                raise AlignmentError(f"{chrom}:{pos}: REF also occurs in ALT.")
            if len(set(alts)) != len(alts):
                raise AlignmentError(f"{chrom}:{pos}: duplicate ALT alleles were found.")
            format_keys = fmt.split(":")
            if "GT" not in format_keys:
                raise AlignmentError(f"{chrom}:{pos}: FORMAT does not contain GT.")
            gt_index = format_keys.index("GT")
            genotypes: list[str] = []
            for sample_number, sample_field in enumerate(sample_fields, start=1):
                values = sample_field.split(":")
                if gt_index >= len(values):
                    raise AlignmentError(
                        f"{chrom}:{pos}: sample column {sample_number} has no GT value."
                    )
                genotypes.append(values[gt_index])
            yield {
                "chrom": chrom, "pos": pos, "ref": ref, "alts": alts,
                "qual": qual, "info": info, "genotypes": genotypes,
                "line_number": line_number,
            }


def decode_haploid_record(record: dict, samples: list[str]) -> list[str]:
    alleles = [record["ref"], *record["alts"]]
    decoded: list[str] = []
    for sample_name, genotype in zip(samples, record["genotypes"]):
        if genotype in MISSING_GENOTYPES:
            decoded.append("N")
            continue
        if "/" in genotype or "|" in genotype:
            raise AlignmentError(
                f"{record['chrom']}:{record['pos']}: sample {sample_name!r} "
                f"has non-haploid genotype {genotype!r}."
            )
        try:
            allele_index = int(genotype)
        except ValueError as exc:
            raise AlignmentError(
                f"{record['chrom']}:{record['pos']}: sample {sample_name!r} "
                f"has invalid genotype {genotype!r}."
            ) from exc
        if allele_index < 0 or allele_index >= len(alleles):
            raise AlignmentError(
                f"{record['chrom']}:{record['pos']}: sample {sample_name!r} "
                f"has allele index {allele_index}, but {len(alleles)} alleles are defined."
            )
        decoded.append(alleles[allele_index])
    return decoded


def reconstruct_position(records: list[dict], samples: list[str]) -> tuple[str, list[str], list[str]]:
    first = records[0]
    chrom, pos, ref = first["chrom"], first["pos"], first["ref"]
    seen_alts: set[str] = set()
    observed_alts: list[str] = []
    sample_alleles = [ref] * len(samples)
    sample_missing = [False] * len(samples)
    sample_alt_seen = [False] * len(samples)

    for record in records:
        if record["chrom"] != chrom or record["pos"] != pos:
            raise AlignmentError("Internal position-grouping error.")
        if record["ref"] != ref:
            raise AlignmentError(
                f"{chrom}:{pos}: split records have conflicting REF alleles."
            )
        for alt in record["alts"]:
            if alt in seen_alts:
                raise AlignmentError(
                    f"{chrom}:{pos}: ALT {alt!r} occurs in more than one split record."
                )
            seen_alts.add(alt)
            observed_alts.append(alt)

        decoded = decode_haploid_record(record, samples)
        for index, allele in enumerate(decoded):
            if allele == "N":
                sample_missing[index] = True
            elif allele != ref:
                if sample_alt_seen[index] and sample_alleles[index] != allele:
                    raise AlignmentError(
                        f"{chrom}:{pos}: sample {samples[index]!r} carries conflicting "
                        f"alternate alleles {sample_alleles[index]!r} and {allele!r}."
                    )
                sample_alleles[index] = allele
                sample_alt_seen[index] = True

    for index, is_missing in enumerate(sample_missing):
        if is_missing:
            sample_alleles[index] = "N"

    if not any(allele not in {ref, "N"} for allele in sample_alleles):
        raise AlignmentError(
            f"{chrom}:{pos}: PASS record group is invariant after reconstruction."
        )
    return ref, sample_alleles, observed_alts


def construct_alignment(path: Path, samples: list[str]) -> tuple[list[str], dict[str, list[str]], list[dict]]:
    sequences: dict[str, list[str]] = {
        "reference": [], **{sample: [] for sample in samples}
    }
    retained_sites: list[dict] = []
    current_key: tuple[str, int] | None = None
    current_records: list[dict] = []
    seen_keys: set[tuple[str, int]] = set()

    def flush_group() -> None:
        if not current_records:
            return
        ref, sample_alleles, observed_alts = reconstruct_position(current_records, samples)
        first = current_records[0]
        sequences["reference"].append(ref)
        for sample, allele in zip(samples, sample_alleles):
            sequences[sample].append(allele)
        retained_sites.append({
            "alignment_column": len(retained_sites) + 1,
            "chrom": first["chrom"], "pos": first["pos"], "ref": ref,
            "observed_alt_alleles": ",".join(observed_alts),
            "source_record_count": len(current_records),
            "ambiguous_sample_count": sum(a == "N" for a in sample_alleles),
        })

    for record in iter_records(path, len(samples)):
        key = (record["chrom"], record["pos"])
        if current_key is None:
            current_key = key
            seen_keys.add(key)
        if key != current_key:
            flush_group()
            if key in seen_keys:
                raise AlignmentError(
                    f"{record['chrom']}:{record['pos']}: records for the same position "
                    "are not contiguous; VCF is not correctly sorted."
                )
            seen_keys.add(key)
            current_key = key
            current_records = []
        current_records.append(record)
    flush_group()

    if not retained_sites:
        raise AlignmentError("No variable PASS SNP positions were found.")
    expected_length = len(retained_sites)
    for taxon, sequence in sequences.items():
        if len(sequence) != expected_length:
            raise AlignmentError(
                f"Internal alignment error: {taxon!r} has length {len(sequence)}, "
                f"expected {expected_length}."
            )
    return ["reference", *samples], sequences, retained_sites


def write_fasta(path: Path, taxa: list[str], sequences: dict[str, list[str]], line_width: int) -> None:
    if line_width < 1:
        raise AlignmentError("--line-width must be at least 1.")
    with path.open("w", encoding="utf-8") as handle:
        for taxon in taxa:
            sequence = "".join(sequences[taxon])
            handle.write(f">{taxon}\n")
            for start in range(0, len(sequence), line_width):
                handle.write(sequence[start:start + line_width] + "\n")


def write_sites(path: Path, retained_sites: list[dict]) -> None:
    columns = [
        "alignment_column", "chrom", "pos", "ref", "observed_alt_alleles",
        "source_record_count", "ambiguous_sample_count",
    ]
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for site in retained_sites:
            handle.write("\t".join(str(site[column]) for column in columns) + "\n")


def pairwise_matrices(taxa: list[str], sequences: dict[str, list[str]]) -> tuple[list[list[int]], list[list[int]]]:
    strings = {taxon: "".join(sequences[taxon]) for taxon in taxa}
    size = len(taxa)
    differences = [[0] * size for _ in range(size)]
    comparable = [[0] * size for _ in range(size)]
    for left_index in range(size):
        left = strings[taxa[left_index]]
        for right_index in range(left_index, size):
            right = strings[taxa[right_index]]
            difference_count = 0
            comparable_count = 0
            for left_base, right_base in zip(left, right):
                if "N" in (left_base, right_base):
                    continue
                comparable_count += 1
                if left_base != right_base:
                    difference_count += 1
            differences[left_index][right_index] = difference_count
            differences[right_index][left_index] = difference_count
            comparable[left_index][right_index] = comparable_count
            comparable[right_index][left_index] = comparable_count
    return differences, comparable


def write_matrix(path: Path, taxa: list[str], matrix: list[list[int]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.write("Taxon\t" + "\t".join(taxa) + "\n")
        for taxon, row in zip(taxa, matrix):
            handle.write(taxon + "\t" + "\t".join(map(str, row)) + "\n")


def write_qc(path: Path, input_vcf: Path, taxa: list[str], sequences: dict[str, list[str]], retained_sites: list[dict]) -> None:
    unique_positions = len(retained_sites)
    source_records = sum(site["source_record_count"] for site in retained_sites)
    split_positions = sum(site["source_record_count"] > 1 for site in retained_sites)
    with path.open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"input_vcf\t{input_vcf}\n")
        handle.write(f"sample_count\t{len(taxa) - 1}\n")
        handle.write(f"alignment_taxa\t{len(taxa)}\n")
        handle.write(f"alignment_columns\t{unique_positions}\n")
        handle.write(f"source_vcf_records\t{source_records}\n")
        handle.write(f"split_multiallelic_positions\t{split_positions}\n")
        for taxon in taxa:
            ambiguous = sum(base == "N" for base in sequences[taxon])
            handle.write(f"ambiguous_bases[{taxon}]\t{ambiguous}\n")



def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_pipeline_version(path: Path | None) -> str:
    if path is None:
        return "unknown"
    if not path.is_file():
        raise AlignmentError(f"Pipeline version file does not exist: {path}")
    version = path.read_text(encoding="utf-8").strip()
    if not version:
        raise AlignmentError(f"Pipeline version file is empty: {path}")
    return version


def write_manifest(
    path: Path,
    args: argparse.Namespace,
    pipeline_version: str,
    taxa: list[str],
    retained_sites: list[dict],
    output_paths: list[Path],
) -> None:
    source_records = sum(site["source_record_count"] for site in retained_sites)
    split_positions = sum(site["source_record_count"] > 1 for site in retained_sites)
    manifest = {
        "schema_version": "1.0",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "fungiphylogen": {
            "version": pipeline_version,
            "git_commit": args.git_commit,
        },
        "converter": {
            "name": "fpg_vcf_to_snp_alignment.py",
            "version": CONVERTER_VERSION,
        },
        "runtime": {
            "python": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "platform": platform.platform(),
        },
        "command": [sys.executable, *sys.argv],
        "input": {
            "path": str(args.vcf),
            "size_bytes": args.vcf.stat().st_size,
            "sha256": sha256_file(args.vcf),
        },
        "parameters": {
            "line_width": args.line_width,
            "secondary_biological_filtering": False,
            "missing_genotype_character": "N",
        },
        "alignment": {
            "sample_count": len(taxa) - 1,
            "taxon_count_including_reference": len(taxa),
            "columns": len(retained_sites),
            "source_vcf_records": source_records,
            "split_multiallelic_positions": split_positions,
        },
        "outputs": [
            {
                "path": str(output),
                "size_bytes": output.stat().st_size,
                "sha256": sha256_file(output),
            }
            for output in output_paths
        ],
    }
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")

def main() -> int:
    args = parse_arguments()
    prefix = args.output_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    samples, _contigs = parse_header(args.vcf)
    taxa, sequences, retained_sites = construct_alignment(args.vcf, samples)

    fasta_path = Path(f"{prefix}_aln.fa")
    sites_path = Path(f"{prefix}_sites.tsv")
    qc_path = Path(f"{prefix}_alignment_qc.tsv")
    distances_path = Path(f"{prefix}_distances.tsv")
    comparable_path = Path(f"{prefix}_comparable_sites.tsv")
    manifest_path = Path(f"{prefix}_manifest.json")
    pipeline_version = read_pipeline_version(args.pipeline_version_file)

    write_fasta(fasta_path, taxa, sequences, args.line_width)
    write_sites(sites_path, retained_sites)
    write_qc(qc_path, args.vcf, taxa, sequences, retained_sites)
    differences, comparable = pairwise_matrices(taxa, sequences)
    write_matrix(distances_path, taxa, differences)
    write_matrix(comparable_path, taxa, comparable)
    write_manifest(
        manifest_path,
        args,
        pipeline_version,
        taxa,
        retained_sites,
        [fasta_path, sites_path, qc_path, distances_path, comparable_path],
    )

    print(f"Alignment: {fasta_path}")
    print(f"Sites: {sites_path}")
    print(f"QC: {qc_path}")
    print(f"SNP distances: {distances_path}")
    print(f"Comparable sites: {comparable_path}")
    print(f"Manifest: {manifest_path}")
    print(f"Samples: {len(samples)}")
    print(f"Alignment columns: {len(retained_sites)}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AlignmentError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
````

## File: scripts/pull_containers.sh
````bash
#!/usr/bin/env bash
set -euo pipefail

# Pre-pull all FungiPhyloGen containers as Apptainer/Singularity .sif images
# into a shared cache directory for offline HPC/SLURM compute nodes.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
CONFIG="${REPO_DIR}/conf/containers.config"
CACHE_DIR="${1:-${NXF_APPTAINER_CACHEDIR:-${NXF_SINGULARITY_CACHEDIR:-${REPO_DIR}/containers}}}"

if command -v apptainer >/dev/null 2>&1; then
    RUNTIME="apptainer"
elif command -v singularity >/dev/null 2>&1; then
    RUNTIME="singularity"
else
    echo "ERROR: Neither 'apptainer' nor 'singularity' was found in PATH." >&2
    exit 1
fi

mkdir -p "${CACHE_DIR}"
echo "Using runtime : ${RUNTIME}"
echo "Cache dir     : ${CACHE_DIR}"

IMAGES=$(awk -F"['\"]" '/container[[:space:]]*=/ {print $2}' "${CONFIG}" | sort -u)

for img in ${IMAGES}; do
    sif_name="$(echo "${img}" | tr '/:' '-').img"
    target="${CACHE_DIR}/${sif_name}"
    if [[ -f "${target}" ]]; then
        echo "[SKIP] ${sif_name} already cached"
    else
        echo "[PULL] docker://${img} -> ${target}"
        "${RUNTIME}" pull "${target}" "docker://${img}"
    fi
done

echo "Done. Export NXF_APPTAINER_CACHEDIR='${CACHE_DIR}' (or NXF_SINGULARITY_CACHEDIR) before launching Nextflow."
````

## File: scripts/verify_containers.py
````python
#!/usr/bin/env python3
"""Verify that every container tag in conf/containers.config exists on Quay.io or Docker Hub."""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

CONTAINER_RE = re.compile(r"container\s*=\s*['\"]([^'\"]+)['\"]")


def parse_containers(config_path: Path) -> list[str]:
    text = config_path.read_text(encoding="utf-8")
    seen: list[str] = []
    for match in CONTAINER_RE.finditer(text):
        img = match.group(1).strip()
        if img not in seen:
            seen.append(img)
    return seen


def http_get_json(url: str, timeout: int = 15) -> tuple[int, dict | None]:
    req = urllib.request.Request(url, headers={"User-Agent": "FungiPhyloGen-verifier/2.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, None


def check_quay(repo: str, tag: str) -> tuple[bool, list[str]]:
    url = f"https://quay.io/api/v1/repository/{repo}/tag/?specificTag={tag}&onlyActiveTags=true"
    status, data = http_get_json(url)
    if status == 200 and data and data.get("tags"):
        return True, []
    prefix = tag.split("--", 1)[0]
    suggest_url = f"https://quay.io/api/v1/repository/{repo}/tag/?filter_tag_name=like:{prefix}&onlyActiveTags=true&limit=10"
    s_status, s_data = http_get_json(suggest_url)
    suggestions = [t["name"] for t in s_data.get("tags", [])] if (s_status == 200 and s_data) else []
    return False, suggestions


def check_dockerhub(repo: str, tag: str) -> tuple[bool, list[str]]:
    if "/" not in repo:
        repo = f"library/{repo}"
    url = f"https://hub.docker.com/v2/repositories/{repo}/tags/{tag}/"
    status, _ = http_get_json(url)
    if status == 200:
        return True, []
    prefix = tag.split("-", 1)[0]
    suggest_url = f"https://hub.docker.com/v2/repositories/{repo}/tags/?name={prefix}&page_size=10"
    s_status, s_data = http_get_json(suggest_url)
    suggestions = [t["name"] for t in s_data.get("results", [])] if (s_status == 200 and s_data) else []
    return False, suggestions


def verify_image(image: str) -> tuple[bool, list[str]]:
    if ":" not in image:
        return False, ["missing explicit version tag"]
    name, tag = image.rsplit(":", 1)
    if name.startswith("quay.io/"):
        return check_quay(name.removeprefix("quay.io/"), tag)
    if name.startswith("docker.io/"):
        return check_dockerhub(name.removeprefix("docker.io/"), tag)
    return check_dockerhub(name, tag)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("conf/containers.config"),
        help="Path to containers.config",
    )
    args = parser.parse_args()

    images = parse_containers(args.config)
    if not images:
        print(f"ERROR: No container definitions found in {args.config}", file=sys.stderr)
        return 2

    failures = 0
    for image in images:
        ok, suggestions = verify_image(image)
        if ok:
            print(f"[OK]   {image}")
        else:
            failures += 1
            print(f"[FAIL] {image}")
            if suggestions:
                print(f"       Available matching tags: {', '.join(suggestions[:8])}")

    print(f"\nChecked {len(images)} unique images: {len(images) - failures} OK, {failures} failed.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
````

## File: tests/test_conda_and_containers.py
````python
#!/usr/bin/env python3
"""Policy tests for Conda YAML channel ordering and pinned container coverage."""

from __future__ import annotations

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB_DIR = ROOT / "lib"
MODULES_DIR = ROOT / "modules"
CONTAINERS_CONFIG = ROOT / "conf" / "containers.config"

PROCESS_NAME_RE = re.compile(r"^\s*process\s+([A-Za-z0-9_]+)\s*\{", re.MULTILINE)
INCLUDE_ALIAS_RE = re.compile(r"include\s*\{\s*([A-Za-z0-9_]+)\s+as\s+([A-Za-z0-9_]+)\s*\}")
WITH_NAME_RE = re.compile(r"withName:\s*['\"]([^'\"]+)['\"]")
CONTAINER_RE = re.compile(r"container\s*=\s*['\"]([^'\"]+)['\"]")


def parse_channels(yml_path: Path) -> list[str]:
    channels: list[str] = []
    in_channels = False
    for raw in yml_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line == "channels:":
            in_channels = True
            continue
        if in_channels:
            if line.startswith("- "):
                channels.append(line[2:].strip())
            else:
                break
    return channels


class CondaAndContainerPolicyTests(unittest.TestCase):
    def test_conda_yml_channel_priority_and_no_defaults(self):
        yml_files = sorted(LIB_DIR.glob("*.yml"))
        self.assertGreaterEqual(len(yml_files), 7)
        for yml in yml_files:
            channels = parse_channels(yml)
            self.assertGreaterEqual(len(channels), 1, f"{yml.name} has no channels")
            self.assertNotIn("defaults", channels, f"{yml.name} must not use 'defaults'")
            self.assertNotIn("anaconda", channels, f"{yml.name} must not use 'anaconda'")
            self.assertEqual(
                channels[0],
                "conda-forge",
                f"{yml.name} must list 'conda-forge' first (found {channels})",
            )
            if "bioconda" in channels:
                self.assertEqual(
                    channels.index("bioconda"),
                    1,
                    f"{yml.name} must list 'bioconda' immediately after 'conda-forge'",
                )

    def test_all_containers_are_explicitly_pinned(self):
        text = CONTAINERS_CONFIG.read_text(encoding="utf-8")
        images = CONTAINER_RE.findall(text)
        self.assertGreaterEqual(len(images), 14)
        for image in images:
            self.assertIn(":", image, f"Container image lacks version tag: {image}")
            tag = image.rsplit(":", 1)[1]
            self.assertNotEqual(tag.lower(), "latest", f"Floating :latest tag forbidden: {image}")
            self.assertTrue(tag, f"Empty tag in container image: {image}")

    def test_every_workflow_process_has_container_selector(self):
        cfg_text = CONTAINERS_CONFIG.read_text(encoding="utf-8")
        patterns = [re.compile(p) for p in WITH_NAME_RE.findall(cfg_text)]

        # Map aliased process names (e.g., fqc -> FASTQCRAW, FASTQCCLEAN)
        wf_text = (ROOT / "workflows" / "fpg.nf").read_text(encoding="utf-8")
        aliases: dict[str, list[str]] = {}
        for orig, alias in INCLUDE_ALIAS_RE.findall(wf_text):
            aliases.setdefault(orig, []).append(alias)

        for mod_file in sorted(MODULES_DIR.glob("*.nf")):
            for proc in PROCESS_NAME_RE.findall(mod_file.read_text(encoding="utf-8")):
                names_to_check = aliases.get(proc, [proc])
                for name in names_to_check:
                    fq = f"FUNGIPHYLOGEN:{name}"
                    matched = any(pat.search(fq) for pat in patterns)
                    self.assertTrue(
                        matched,
                        f"Process '{name}' (from {mod_file.name}) has no matching container in conf/containers.config",
                    )


if __name__ == "__main__":
    unittest.main(verbosity=2)
````

## File: tests/test_fpg_cauris_clades.py
````python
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
````

## File: tests/test_fpg_collect_provenance.py
````python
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
````

## File: tests/test_fpg_generate_report.py
````python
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
````

## File: tests/test_fpg_targeted_amr.py
````python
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
````

## File: validation/cohort_20/cohort20_erg11_snpeff.tsv
````
stage	CHROM	POS	REF	ALT	QUAL	FILTER	INFO
snpeff	CM076440.1	1475923	A	G	225.417	PASS	VDB=0.975354;SGB=-0.693147;MQSBZ=0;FS=0;MQ0F=0;MQ=60;DP=2131;DP4=0,0,996,873;AN=20;AC=20;ANN=G|missense_variant|MODERATE|B9J08_03698|B9J08_03698|transcript|B9J08_03698|protein_coding|1/1|c.374T>C|p.Val125Ala|374/1575|374/1575|125/524||,G|upstream_gene_variant|MODIFIER|B9J08_03695|B9J08_03695|transcript|B9J08_03695|protein_coding||c.-4291T>C|||||4291|,G|upstream_gene_variant|MODIFIER|B9J08_03696|B9J08_03696|transcript|B9J08_03696|protein_coding||c.-2719T>C|||||2719|,G|upstream_gene_variant|MODIFIER|B9J08_03697|B9J08_03697|transcript|B9J08_03697|protein_coding||c.-1352T>C|||||1352|,G|downstream_gene_variant|MODIFIER|B9J08_03699|B9J08_03699|transcript|B9J08_03699|protein_coding||c.*1079T>C|||||1079|,G|downstream_gene_variant|MODIFIER|B9J08_03700|B9J08_03700|transcript|B9J08_03700|protein_coding||c.*3701T>C|||||3701|
````

## File: validation/cohort_20/cohort20_erg11_stage_audit.tsv
````
stage	CHROM	POS	REF	ALT	QUAL	FILTER	INFO_DP	AC	AN	QD
normalized	CM076440.1	1475923	A	G	225.417	PASS	2131	20	20	0,105584
soft_filtered	CM076440.1	1475923	A	G	225.417	PASS	2131	20	20	0,105584
final_pass_bcf	CM076440.1	1475923	A	G	225.417	PASS	2131	20	20	0,105584
final_pass_vcf	CM076440.1	1475923	A	G	225.417	PASS	2131	20	20	0,105584
````

## File: validation/cohort_20/summary.md
````markdown
# C. auris 20-sample baseline result

- Cohort size: 20
- Profile: cauris_small
- Reference: B8441 V3
- Site: CM076440.1:1475923 A>G
- ERG11 locus: B9J08_03698
- Coding consequence: c.374T>C
- Protein consequence: p.Val125Ala
- QUAL: 225.417
- INFO/DP: 2131
- QUAL/INFO/DP: 0.105584
- AC/AN: 20/20
- Final result: PASS
- SnpEff annotation: missense_variant, MODERATE
- Workflow revision: 820f05824d

The variant survived normalization, cauris_small filtering, PASS-only extraction and SnpEff annotation.
````

## File: validation/vcf_snp_alignment/expected/split_site_expected_comparable_sites.tsv
````
Taxon	reference	S1	S2	S3	S4
reference	2	2	2	2	2
S1	2	2	2	2	2
S2	2	2	2	2	2
S3	2	2	2	2	2
S4	2	2	2	2	2
````

## File: validation/vcf_snp_alignment/expected/split_site_expected_distances.tsv
````
Taxon	reference	S1	S2	S3	S4
reference	0	1	2	2	1
S1	1	0	1	1	1
S2	2	1	0	0	2
S3	2	1	0	0	2
S4	1	1	2	2	0
````

## File: validation/vcf_snp_alignment/expected/split_site_expected_sites.tsv
````
alignment_column	chrom	pos	ref	observed_alt_alleles	source_record_count
1	chr1	100	G	A	1
2	chr1	200	A	C,T	2
````

## File: validation/vcf_snp_alignment/tools/compare_snp_distance_matrices.py
````python
#!/usr/bin/env python3
"""Compare two tab-delimited SNP distance matrices by taxon name."""

from pathlib import Path
import argparse
import sys


def read_matrix(path: Path):
    rows = [
        line.rstrip("\n").split("\t")
        for line in path.open(encoding="utf-8")
        if line.strip()
    ]
    if len(rows) < 2:
        raise ValueError(f"Matrix is empty or incomplete: {path}")

    taxa = rows[0][1:]
    matrix = {}
    for row in rows[1:]:
        if len(row) != len(taxa) + 1:
            raise ValueError(
                f"Malformed row in {path}: expected {len(taxa)+1} columns, "
                f"found {len(row)}"
            )
        matrix[row[0]] = dict(zip(taxa, map(int, row[1:])))

    if set(matrix) != set(taxa):
        raise ValueError(
            f"Row and column taxa differ in {path}: "
            f"rows-only={sorted(set(matrix)-set(taxa))}, "
            f"columns-only={sorted(set(taxa)-set(matrix))}"
        )
    return taxa, matrix


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--left-label", default="left")
    parser.add_argument("--right-label", default="right")
    args = parser.parse_args()

    left_taxa, left = read_matrix(args.left)
    right_taxa, right = read_matrix(args.right)

    left_set = set(left_taxa)
    right_set = set(right_taxa)
    print(f"{args.left_label} taxa: {len(left_set)}")
    print(f"{args.right_label} taxa: {len(right_set)}")
    print(f"{args.left_label}-only taxa: {sorted(left_set-right_set)}")
    print(f"{args.right_label}-only taxa: {sorted(right_set-left_set)}")

    if left_set != right_set:
        print("FAIL: taxon sets differ.", file=sys.stderr)
        return 1

    mismatches = []
    for a in left_taxa:
        for b in left_taxa:
            lv = left[a][b]
            rv = right[a][b]
            if lv != rv:
                mismatches.append((a, b, lv, rv))

    print(f"Matrix cells: {len(left_taxa) ** 2}")
    print(f"Distance mismatches: {len(mismatches)}")
    for a, b, lv, rv in mismatches[:20]:
        print(f"{a}\t{b}\t{args.left_label}={lv}\t{args.right_label}={rv}")

    if mismatches:
        print("DIFFERENCE: matrices are not equivalent.", file=sys.stderr)
        return 1

    print("PASS: matrices are exactly equivalent by taxon name.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
````

## File: validation/vcf_snp_alignment/split_site_regression.md
````markdown
# Split-site regression test

## Purpose

Verify that normalized biallelic records sharing the same chromosome,
position and reference allele are reconstructed as one biological nucleotide
position.

## Fixture

The fixture contains:

- one ordinary SNP at `chr1:100`;
- two normalized records at `chr1:200` representing `A>C` and `A>T`.

At `chr1:200`, samples S1-S3 carry C and sample S4 carries T.

## Required behaviour

The converter must:

1. group both `chr1:200` records into one genomic position;
2. reconstruct one haploid nucleotide per sample;
3. emit one alignment column for `chr1:200`;
4. preserve the alternate alleles C and T;
5. produce a two-column alignment overall;
6. count one difference between C and T at `chr1:200`.

## Confirmed current behaviour

The Broad-derived converter produced the expected canonical alignment:

- reference: `GA`
- S1: `GC`
- S2: `AC`
- S3: `AC`
- S4: `GT`

The current and canonical SNP-distance matrices were identical.

The split-site reconstruction behaviour therefore passes and must be
preserved by any replacement implementation.

## Alignment filtering policy

The replacement converter will not implement an ambiguous-sample threshold.
All biological variant filtering is completed upstream by the bcftools
workflow. Explicit missing genotypes will be represented as `N`, retained in
the alignment and reported through alignment and pairwise-comparability QC.
````

## File: validation/cauris_filter_baseline.md
````markdown
# C. auris filter-validation baseline

## Repository baseline

- Production commit: 38d4380509bbb7c0f41266917623fd5dcfea293a
- Validation branch: fix/cauris-filter-validation
- Historical development revision: 78bda17ecb
- Validation date: 2026-11-20

## Validated ERG11 feature

- Reference assembly: B8441 V3
- ERG11 locus: B9J08_03698
- Previous V2 locus: B9J08_001448
- Validated site: CM076440.1:1475923 A>G
- Expected consequence: c.374T>C, p.Val125Ala

## Historical run finding

The ERG11 variant was present through merging, reheadering, normalization and soft filtering, but was labelled LowQD and removed during PASS-only selection.

- QUAL: 284.59
- Cohort INFO/DP: 9125
- QUAL/INFO/DP: 0.0311233
- QD cutoff: 0.035
- Final PASS VCF: variant absent
- SnpEff and targeted report: variant unavailable

## Current production behaviour

The production workflow resolves and applies filtering as follows:

    params.filter_profile
    -> params.filters[params.filter_profile]
    -> params.active_filter
    -> bcftools filter -e
    -> FAIL assignment
    -> bcftools view -f PASS

Complementary tests confirmed that bcftools correctly evaluates INFO/AF and F_MISSING from genotype data.

Both current cauris_small and cauris_batch profiles classify the validated ERG11 site as FAIL because both retain the cohort-level QUAL/INFO/DP threshold.

## Required end-to-end validation

Before changing the production profiles, run independent end-to-end validation for:

- 20 samples using cauris_small
- 30 samples as the proposed profile boundary
- 82 samples using cauris_batch

Each run must begin from aligned BAMs or per-sample raw BCFs and continue through calling, merging, normalization, production filtering, annotation, targeted reporting, SNP distances and phylogenetic reconstruction.
````

## File: .repomixignore
````
# macOS & runtime artifacts
.DS_Store
work/
results/
logs/
.nextflow*
*.html
*.trace.txt

# Reference genomes & sequencing/variant data
ref/
*.fna
*.fa
*.fasta
*.gbff
*.gbk
*.fastq
*.fastq.gz
*.fq
*.fq.gz
*.bam
*.bai
*.cram
*.vcf
*.vcf.gz
*.tbi
*.bcf
*.csi
*.png
*.jpg
*.pdf
````

## File: AGENTS.md
````markdown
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
````

## File: CITATION.cff
````
cff-version: 1.2.0
title: "FungiPhyloGen: A Nextflow pipeline for fungal genomic epidemiology"
message: "If you use this software, please cite it using the metadata from this file."
type: software
authors:
  - family-names: "Kwenda"
    given-names: "Stanford"
    orcid: "https://orcid.org/0000-0002-9008-4898"
    affiliation: "Wits Mycology Division, South Africa"
  - family-names: "Mwamba"
    given-names: "Tshiama Miriam"
    orcid: "https://orcid.org/0000-0001-9258-0273"
  - family-names: "Naicker"
    given-names: "Serisha"
    orcid: "https://orcid.org/0000-0002-4445-1482"
  - family-names: "Maphanga"
    given-names: "Tsidiso G."
    orcid: "https://orcid.org/0000-0002-6117-4309"
  - family-names: "Nzimande"
    given-names: "Silondiwe P."
    orcid: "https://orcid.org/0000-0003-2618-8630"
  - family-names: "Jallow"
    given-names: "Sabelle"
    orcid: "https://orcid.org/0000-0002-4436-5517"
  - family-names: "Govender"
    given-names: "Nelesh P."
    orcid: "https://orcid.org/0000-0001-7869-9462"
version: 1.0.0
date-released: 2025-12-30
license: MIT
repository-code: "https://github.com/stanikae/FungiPhyloGen"
keywords:
  - bioinformatics
  - genomics
  - epidemiology
  - fungi
  - candida-auris
  - nextflow
  - phylogeny
````

## File: main.nf
````
#!/usr/bin/env nextflow

include { FUNGIPHYLOGEN } from './workflows/fpg'

workflow {
    FUNGIPHYLOGEN()
}
````

## File: conf/containers.config
````
/*
 * -------------------------------------------------
 * Pinned Container Images (Docker / Apptainer / Singularity)
 * -------------------------------------------------
 * All tags are immutable versioned releases (never :latest).
 * Verified against Quay.io and Docker Hub via scripts/verify_containers.py.
 */

process {
    withName: '.*:(FASTQCRAW|FASTQCCLEAN)' {
        container = 'quay.io/biocontainers/fastqc:0.11.9--hdfd78af_1'
    }
    withName: '.*:trimReads' {
        container = 'quay.io/biocontainers/trim-galore:0.6.7--hdfd78af_0'
    }
    withName: '.*:(MULTIQCRAW|MULTIQCCLEAN)' {
        container = 'quay.io/biocontainers/multiqc:1.13--pyhdfd78af_0'
    }
    withName: '.*:GETREPEATS' {
        container = 'quay.io/biocontainers/mummer:3.23--pl526_7'
    }
    withName: '.*:(REPEATSBED|MASKREF)' {
        container = 'quay.io/biocontainers/bedtools:2.30.0--h468198e_3'
    }
    withName: '.*:(INDEXREF|ALIGNBWAMEM)' {
        // Mulled Biocontainer: bwa 0.7.17-r1188 + samtools 1.16.1
        container = 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    }
    withName: '.*:MARKDUPS' {
        container = 'quay.io/biocontainers/picard:2.27.4--hdfd78af_0'
    }
    withName: '.*:(SORTMARKED|SAMINDEX|BAM_COVERAGE_QC)' {
        container = 'quay.io/biocontainers/samtools:1.16.1--h6899075_1'
    }
    withName: '.*:(CALLVARIANTS|FILTERSAMPLE|BCFMERGE|REHEADERVCF|BCFNORM|SOFTFILTERVCF|FILTERVCF)' {
        container = 'quay.io/biocontainers/bcftools:1.16--hfe4b78e_1'
    }
    withName: '.*:RUNSNPEFF' {
        container = 'quay.io/biocontainers/snpeff:5.1--hdfd78af_2'
    }
    withName: '.*:RUNIQTREE' {
        container = 'docker.io/staphb/iqtree2:2.2.2.7'
    }
    withName: '.*:RUNRAPIDNJ' {
        container = 'quay.io/biocontainers/rapidnj:2.3.2--h4ac6f70_4'
    }
    withName: '.*:RUNSNPDISTS' {
        container = 'docker.io/staphb/snp-dists:0.8.2'
    }
    withName: '.*:SPADES' {
        container = 'quay.io/biocontainers/spades:3.15.5--h95f258a_1'
    }
    withName: '.*:ASSEMBLY_QC' {
        container = 'quay.io/biocontainers/seqfu:1.28.0--h41da26b_0'
    }
    withName: '.*:(AGGREGATE_COVERAGE_QC|VCFSNPS2FASTA|COLLECT_VERSIONS|CAURIS_CLADE_ASSIGN|TARGETED_AMR|FINAL_REPORT)' {
        container = 'docker.io/library/python:3.10.16-slim'
    }
}
````

## File: docs/SPEC.md
````markdown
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
- **Standard files:** Auto-loaded `nextflow.config`, `conf/modules.config`, `conf/containers.config` (Sprint 4), and `main.nf` at repo root (with thin backward-compatible shims `FungiPhyloGen.config` and `main_fpg.nf`).
- **Execution profiles:** `standard` (local Conda), `slurm` (HPC Conda), `docker`, `docker_arm64`, `apptainer`, and `singularity`.
- **Container & environment policy:** Hardened Conda YAMLs (`conda-forge` > `bioconda`, no `anaconda`/`defaults`, no unused bloat) paired with verified, pinned immutable container tags in `conf/containers.config` (Sprint 4).
- **Provenance & tool versions:** Every computational process probes its live tool binaries and emits `versions.yml`. `COLLECT_VERSIONS` aggregates all executed processes into `pipeline_info/software_versions.yml`, `pipeline_info/tool_versions_manifest.tsv`, and `pipeline_info/run_provenance.json`.
- **Output naming & directories:** All run-level output prefixes use `${params.prjName}` (never `basename "$projectDir"`). Publish directories under `${params.resultsDir}`:
  - `qc/raw_fastqc`, `qc/clean_fastqc`, `qc/multiqc/raw`, `qc/multiqc/clean`, `qc/alignment_coverage`
  - `trimmed`, `reference/masked`, `reference/index`, `align`
  - `variants/raw_per_sample`, `variants/filtered_per_sample`, `variants/merged`, `variants/reheadered`, `variants/normalized`, `variants/soft_filtered`, `variants/final_vcf`, `variants/msa`
  - `phylogeny/iqtree`, `phylogeny/rapidnj`, `phylogeny/snpdists`
  - `annotation/snpeff`, `annotation/amr`
  - `clade_assignment`, `assemblies` (optional), `pipeline_info`

## 3. Input Contracts (Fail-Fast Validation)
- `--samplesheet`: CSV with exact header `sampleID,read1,read2`. Must reject empty files, missing columns, duplicate `sampleID`, reserved ID `reference`, or nonexistent FASTQ paths before submitting tasks.
- `--refseq` & `--gbk`: Reference FASTA and matching GenBank annotation from the same assembly. Must fail fast if missing or empty. Default paths point to `${projectDir}/ref/c_auris_clade-I_ref/Clade_I_B8441.{fna,gbff}`.
- `--filter_profile`: Resolved dynamically after CLI overrides. Valid keys: `general`, `cauris`, `cauris_small`, `cauris_batch`, `cauris_all`, `wanomalus_small`, `wanomalus_batch`, `cparapsilosis`, `crypto`, `crypto_all`, `crypto_common`, `cneoformans` (deprecated alias).
- Optional inputs:
  - `--cauris_clade_controls`: Tab-separated file (`matrix_id\tclade`) with >=2 distinct clades; skipped cleanly with warning if omitted.
  - `--amr_gene_list` / `--amr_gene_map`: Optional gene locus list / locus-to-gene TSV for targeted AMR reporting (defaults to bundled *C. auris* B8441 V3 map when `--run_amr` is enabled).
  - `--run_denovo`: Boolean (default `false`) enabling optional per-sample SPAdes assembly + `seqfu stats`.

## 4. Scientific & Algorithmic Contracts
1. **Repeat Masking (`GETREPEATS` -> `REPEATSBED` -> `MASKREF`):** `nucmer --coords` + `show-coords -r -T -H`; exclude only exact same-contig diagonal self-hits (`!($8 == $9 && $1 == $3 && $2 == $4)`); convert 1-based starts to 0-based BED; `LC_ALL=C sort`; `bedtools merge` prior to `maskFastaFromBed`.
2. **Alignment & Coverage QC (`INDEXREF` -> `ALIGNBWAMEM` -> `MARKDUPS` -> `SORTMARKED` -> `SAMINDEX` -> `BAM_COVERAGE_QC` -> `AGGREGATE_COVERAGE_QC`):** Staged BWA index channel (never scan `$workDir`); `-R "@RG\tID:${meta.id}\tSM:${meta.id}\tLB:${meta.id}\tPL:ILLUMINA"`; per-sample and cohort mean depth of coverage, breadth of coverage (`>=1x`, `>=5x`, `>=10x`), and mapped-read percentage.
3. **Variant Calling, Merging & Filtering (`BCFTOOLS`):** Per-sample `bcftools mpileup -a AD,DP,SP,ADF,ADR -Q 30` -> `bcftools call -a GQ --ploidy ${params.ploidy} -m`; per-sample filter `TYPE="snp" && QUAL>=20 && INFO/DP>=5`; cohort `bcftools merge -0` retained and documented; clean `sampleID` headers; `bcftools norm -m -any` + `bcftools +fill-tags -t AC,AN,AF`; profile-driven soft filter + PASS extraction.
4. **Canonical SNP Alignment (`VCFSNPS2FASTA`):** Sole alignment engine `scripts/fpg_vcf_to_snp_alignment.py` with zero secondary biological filtering, split-multiallelic reconstruction, comparable-site counts, and SHA-256 manifest.
5. **Phylogenetics (`RUNIQTREE`, `RUNRAPIDNJ`, `RUNSNPDISTS`):** All consume `fpg_snp_aln.fa` exclusively; optional `--iqtree_seed`.
6. **Annotation & Integrated Targeted AMR (`RUNSNPEFF` -> `TARGETED_AMR`):** Local GenBank SnpEff DB + multi-transcript `ANN` targeted AMR reporter (Sprint 5).
7. **Provisional Clade Assignment (`CAURIS_CLADE_ASSIGN`):** Hardened nearest-control lineage module with SHA-256 verification and singleton-control handling (Sprint 5).
8. **Optional *De Novo* Assembly (`SPADES` + `ASSEMBLY_QC`):** Enabled via `--run_denovo true` (Sprint 5).

## 5. Verification Gates (Required for v2.0.0 Release)
- Unit tests (`python3 -m unittest discover -s tests -v`) pass for `fpg_vcf_to_snp_alignment.py`, `fpg_collect_provenance.py`, `fpg_cauris_clades.py`, and `fpg_targeted_amr.py`.
- Native Nextflow 26.x default v2 parser check passes without `NXF_SYNTAX_PARSER=v1`.
- Container registry check (`scripts/verify_containers.sh`) passes for all pinned tags; Conda vs. container parity verified on 7-isolate smoke dataset.
- 3-way benchmark completed on Li et al. (2023) 35-isolate *C. auris* dataset against `MycoSNP` and `CorgiSNPs`.
````

## File: lib/callVar.yml
````yaml
name: fpgCallVariants
channels:
  - conda-forge
  - bioconda
dependencies:
  - samtools=1.16.1
  - bcftools=1.16
  - snpeff=5.1
````

## File: lib/fpgVcf2FastaEnv.yml
````yaml
name: fpgVcf2FastaEnv
channels:
  - conda-forge
dependencies:
  - python=3.10
````

## File: modules/annotate.nf
````
process RUNSNPEFF {
    tag "snpeff"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path vcf
    path ref
    path gbk

    output:
    path "snpeff/snpeff_ann.vcf", emit: ann
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p snpeff/ref/genomes/ref

    SNPEFF_BIN=\$(command -v snpEff)
    SNPEFF_PREFIX=\$(cd "\$(dirname "\$SNPEFF_BIN")/.." && pwd)
    CONFIG_SRC=\$(find "\$SNPEFF_PREFIX/share" -name "snpEff.config" 2>/dev/null | awk 'NR==1 {v=\$0} END {print v}')

    cp "$ref" snpeff/ref/genomes/ref/ref.fa
    cp "$gbk" snpeff/ref/genomes/ref/genes.gbk

    if [[ -n "\$CONFIG_SRC" && -f "\$CONFIG_SRC" ]]; then
        cp "\$CONFIG_SRC" snpeff/ref/snpEff.config
    else
        printf "data.dir = ./genomes\\n" > snpeff/ref/snpEff.config
    fi

    if [[ "$vcf" == *.gz ]]; then
        gzip -dc "$vcf" > snpeff/ref/fpg.vcf
    else
        cp "$vcf" snpeff/ref/fpg.vcf
    fi

    printf "\\nref.genome : FPG Reference\\n" >> snpeff/ref/snpEff.config

    (
        cd snpeff/ref
        snpEff build -genbank -dataDir genomes -c snpEff.config ref
        snpEff ann ref \\
            -noLog -nodownload -onlyProtein \\
            -dataDir genomes \\
            -c snpEff.config \\
            fpg.vcf > ../snpeff_ann.vcf
    )

    SNPEFF_VER=\$( (snpEff -version 2>&1 || true) | awk '/SnpEff/ {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        snpeff: "\${SNPEFF_VER}"
    END_VERSIONS
    """
}

workflow WFANNOTATESNP {
    take:
    ch_vcf
    ch_ref
    ch_gbk

    main:
    RUNSNPEFF(ch_vcf, ch_ref, ch_gbk)

    emit:
    eff      = RUNSNPEFF.out.ann
    versions = RUNSNPEFF.out.versions
}
````

## File: modules/multiqc.nf
````
process mqc {
    tag "${prefix}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    path multiqc_files
    val prefix

    output:
    path "*.html", emit: report
    path "*_data", emit: data, optional: true
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    multiqc . \\
        --force \\
        --no-data-dir \\
        --filename "${prefix}_multiqc_report.html"

    MQC_VER=\$( (multiqc --version 2>&1 || true) | awk '{v=\$NF} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        multiqc: "\${MQC_VER}"
    END_VERSIONS
    """
}
````

## File: modules/report.nf
````
process FINAL_REPORT {
    tag "${params.prjName}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path report_script, stageAs: 'fpg_generate_report.py'
    path coverage_qc
    path alignment_qc
    path distances_tsv
    path snp_manifest
    path treefile
    path versions_tsv
    path provenance_json
    path amr_mutations
    path amr_matrix
    path amr_manifest
    path clades_tsv
    path clade_manifest

    output:
    path "${params.prjName}_fpg_report.html", emit: html
    path "versions.yml",                      emit: versions

    script:
    def tree_arg    = treefile      ? "--treefile \"${treefile}\"" : ''
    def amr_args    = amr_mutations ? "--amr-mutations \"${amr_mutations}\" --amr-matrix \"${amr_matrix}\" --amr-manifest \"${amr_manifest}\"" : ''
    def clade_args  = clades_tsv    ? "--clades-tsv \"${clades_tsv}\" --clade-manifest \"${clade_manifest}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 fpg_generate_report.py \\
        --project-name "${params.prjName}" \\
        --output "${params.prjName}_fpg_report.html" \\
        --profile "${workflow.profile}" \\
        --filter-profile "${params.filter_profile}" \\
        --ploidy "${params.ploidy}" \\
        --coverage-qc "${coverage_qc}" \\
        --alignment-qc "${alignment_qc}" \\
        --distances-tsv "${distances_tsv}" \\
        --snp-manifest "${snp_manifest}" \\
        --versions-tsv "${versions_tsv}" \\
        --provenance-json "${provenance_json}" \\
        ${tree_arg} \\
        ${amr_args} \\
        ${clade_args}

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    REP_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' fpg_generate_report.py)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_generate_report: "\${REP_VER}"
    END_VERSIONS
    """
}
````

## File: scripts/fpg_generate_report.py
````python
#!/usr/bin/env python3
"""Generate a self-contained, offline HTML run report for FungiPhyloGen v2.0.0.

Uses only the Python standard library (zero external packages, zero CDN calls).
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import html
import json
from pathlib import Path
import statistics
from typing import Any

VERSION = "1.1.0"

CLADE_PALETTE = [
    "#00A3B4",  # Teal
    "#F07A28",  # Orange
    "#7C3AED",  # Purple
    "#22C55E",  # Green
    "#1E3A5F",  # Slate navy
    "#E11D48",  # Rose
]


def read_tsv(path: Path | None) -> tuple[list[str], list[dict[str, str]]]:
    if path is None or not path.is_file():
        return [], []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return [], []
        return list(reader.fieldnames), list(reader)


def read_json(path: Path | None) -> dict:
    if path is None or not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def esc(value: object) -> str:
    return html.escape("" if value is None else str(value), quote=True)


def parse_float(value: object, default: float = 0.0) -> float:
    try:
        return float(str(value).strip().replace(",", "."))
    except (ValueError, TypeError):
        return default


def parse_int(value: object, default: int = 0) -> int:
    try:
        return int(float(str(value).strip().replace(",", ".")))
    except (ValueError, TypeError):
        return default


def load_distance_matrix(path: Path | None) -> tuple[list[str], dict[str, dict[str, int]]]:
    if path is None or not path.is_file():
        return [], {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if len(rows) < 2:
        return [], {}
    taxa = [t.strip() for t in rows[0][1:]]
    data: dict[str, dict[str, int]] = {}
    for row in rows[1:]:
        if not row:
            continue
        r_name = row[0].strip()
        data[r_name] = {taxa[j]: parse_int(row[j + 1]) for j in range(min(len(taxa), len(row) - 1))}
    return taxa, data


def depth_badge(mean_depth: float) -> str:
    if mean_depth >= 30:
        return '<span class="pill pill-green">Good</span>'
    if mean_depth >= 15:
        return '<span class="pill pill-amber">Low</span>'
    return '<span class="pill pill-red">Very Low</span>'


def amr_status_badge(status: str) -> str:
    mapping = {
        "catalogued_marker": ("pill-orange", "Catalogued marker"),
        "high_impact_review_required": ("pill-red", "High-impact review"),
        "observed_uncatalogued": ("pill-slate", "Uncatalogued"),
    }
    cls, label = mapping.get(status, ("pill-slate", status or "unknown"))
    return f'<span class="pill {cls}">{esc(label)}</span>'


def clade_status_badge(status: str, reason: str) -> str:
    if status == "provisional":
        return '<span class="pill pill-teal">Provisional</span>'
    if reason.startswith("singleton_control_excluded"):
        return '<span class="pill pill-amber">Singleton control</span>'
    if status == "control_diagnostic":
        return '<span class="pill pill-purple">Control diagnostic</span>'
    return f'<span class="pill pill-slate">{esc(status or "unassigned")}</span>'


def render_table(headers: list[str], rows: list[list[str]], table_id: str, sortable: bool = True) -> str:
    if not rows:
        return '<p class="muted">No records.</p>'
    cls = "data-table sortable" if sortable else "data-table"
    parts = [f'<div class="table-wrap"><table id="{esc(table_id)}" class="{cls}"><thead><tr>']
    for idx, h in enumerate(headers):
        click = f' onclick="sortTable(\'{esc(table_id)}\', {idx})"' if sortable else ""
        parts.append(f"<th{click}>{esc(h)}</th>")
    parts.append("</tr></thead><tbody>")
    for r in rows:
        parts.append("<tr>" + "".join(f"<td>{cell}</td>" for cell in r) + "</tr>")
    parts.append("</tbody></table></div>")
    return "".join(parts)


def build_depth_svg(cov_rows: list[dict[str, str]]) -> str:
    if not cov_rows:
        return ""
    sample_key = next((k for k in ("sampleID", "sample_id") if k in cov_rows[0]), next(iter(cov_rows[0].keys())))
    depth_key = next(
        (k for k in ("mean_depth_x", "mean_depth", "meandepth", "avg_depth") if k in cov_rows[0]),
        None,
    )
    if depth_key is None:
        return ""

    items = [(r.get(sample_key, ""), parse_float(r.get(depth_key, 0))) for r in cov_rows]
    items.sort(key=lambda x: x[1])
    max_d = max((d for _, d in items), default=1.0) or 1.0

    bar_h, gap = 20, 6
    label_w, chart_w, right_pad = 210, 460, 65
    width = label_w + chart_w + right_pad
    height = len(items) * (bar_h + gap) + 34

    bars = []
    for idx, (sid, depth) in enumerate(items):
        y = 10 + idx * (bar_h + gap)
        bw = max(2, int((depth / max_d) * chart_w))
        color = "#22C55E" if depth >= 30 else ("#F07A28" if depth >= 15 else "#DC2626")
        short_id = sid if len(sid) <= 28 else sid[:25] + "..."
        bars.append(
            f'<text x="{label_w - 8}" y="{y + 14}" text-anchor="end" class="svg-label">{esc(short_id)}</text>'
            f'<rect x="{label_w}" y="{y}" width="{bw}" height="{bar_h}" rx="3" fill="{color}" />'
            f'<text x="{label_w + bw + 6}" y="{y + 14}" class="svg-val">{depth:.1f}x</text>'
        )

    guide = ""
    if 30.0 <= max_d:
        gx = label_w + int((30.0 / max_d) * chart_w)
        guide = (
            f'<line x1="{gx}" y1="4" x2="{gx}" y2="{height - 20}" '
            f'stroke="#1E3A5F" stroke-dasharray="4,3" stroke-width="1" opacity="0.6" />'
            f'<text x="{gx}" y="{height - 6}" text-anchor="middle" class="svg-guide">30x</text>'
        )

    return (
        f'<div class="svg-wrap">'
        f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">'
        f'{"".join(bars)}{guide}</svg></div>'
    )


def build_distance_section(taxa: list[str], dist: dict[str, dict[str, int]], dist_name: str, max_taxa: int = 40) -> str:
    if len(taxa) < 2:
        return '<p class="muted">SNP distance matrix not provided or has fewer than 2 taxa.</p>'

    upper_vals = [dist[a][b] for i, a in enumerate(taxa) for b in taxa[i + 1 :]]
    min_d, med_d, max_d = min(upper_vals), statistics.median(upper_vals), max(upper_vals)
    summary_html = (
        f'<div class="mini-kpis">'
        f'<div><span>Taxa (incl. reference)</span><strong>{len(taxa)}</strong></div>'
        f'<div><span>Min pairwise SNPs</span><strong>{min_d:,}</strong></div>'
        f'<div><span>Median pairwise SNPs</span><strong>{med_d:,.1f}</strong></div>'
        f'<div><span>Max pairwise SNPs</span><strong>{max_d:,}</strong></div>'
        f'</div>'
    )

    bio_taxa = [t for t in taxa if t != "reference"]
    nn_html = ""
    if len(bio_taxa) >= 2:
        nn_rows = []
        for a in bio_taxa:
            best_d, best_b = min((dist[a][b], b) for b in bio_taxa if b != a)
            ref_d = dist[a].get("reference", "")
            nn_rows.append((
                best_d,
                [esc(a), esc(best_b), f"{best_d:,}", f"{ref_d:,}" if isinstance(ref_d, int) else ""],
            ))
        nn_rows.sort(key=lambda x: x[0])
        nn_html = (
            "<h3>Nearest-Neighbor Summary (Biological Isolates)</h3>"
            + render_table(
                ["Isolate", "Nearest isolate", "SNPs to nearest", "SNPs to reference"],
                [r for _, r in nn_rows],
                "nn-table",
            )
        )

    if len(taxa) > max_taxa:
        return (
            summary_html
            + f'<p class="muted">Pairwise heatmap omitted for cohorts &gt; {max_taxa} taxa '
            f'to keep the HTML lightweight. Full matrix: <code>{esc(dist_name)}</code>.</p>'
            + nn_html
        )

    cell_html = ['<div class="table-wrap"><table class="heatmap"><thead><tr><th></th>']
    for t in taxa:
        label = t if len(t) <= 14 else t[:12] + "…"
        cell_html.append(f'<th title="{esc(t)}">{esc(label)}</th>')
    cell_html.append("</tr></thead><tbody>")

    denom = max_d if max_d > 0 else 1
    for i, a in enumerate(taxa):
        cell_html.append(f'<tr><th class="hm-row" title="{esc(a)}">{esc(a)}</th>')
        for j, b in enumerate(taxa):
            val = dist[a][b]
            if i == j:
                bg, fg = "#F1F5F9", "#94A3B8"
            else:
                ratio = min(1.0, val / denom)
                r = int(13 * ratio)
                g = int(163 + (27 - 163) * ratio)
                b_c = int(180 + (42 - 180) * ratio)
                bg = f"rgba({r},{g},{b_c},{0.15 + 0.72 * ratio:.2f})"
                fg = "#FFFFFF" if ratio > 0.55 else "#0D1B2A"
            cell_html.append(
                f'<td style="background:{bg};color:{fg}" title="{esc(a)} vs {esc(b)}: {val} SNPs">{val}</td>'
            )
        cell_html.append("</tr>")
    cell_html.append("</tbody></table></div>")
    return summary_html + "".join(cell_html) + nn_html


def parse_newick(text: str) -> dict[str, Any] | None:
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    if not s:
        return None
    pos, n = 0, len(s)

    def skip_ws() -> None:
        nonlocal pos
        while pos < n and s[pos].isspace():
            pos += 1

    def read_label() -> str:
        nonlocal pos
        skip_ws()
        if pos >= n:
            return ""
        if s[pos] in ("'", '"'):
            q = s[pos]
            pos += 1
            start = pos
            while pos < n and s[pos] != q:
                pos += 1
            val = s[start:pos]
            if pos < n:
                pos += 1
            return val
        start = pos
        while pos < n and s[pos] not in ",():;":
            pos += 1
        return s[start:pos].strip()

    def parse_node() -> dict[str, Any]:
        nonlocal pos
        skip_ws()
        children: list[dict[str, Any]] = []
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                children.append(parse_node())
                skip_ws()
                if pos < n and s[pos] == ",":
                    pos += 1
                elif pos < n and s[pos] == ")":
                    pos += 1
                    break
                else:
                    break
        name = read_label()
        length = 0.0
        skip_ws()
        if pos < n and s[pos] == ":":
            pos += 1
            length = max(0.0, parse_float(read_label(), 0.0))
        return {"name": name, "length": length, "children": children}

    return parse_node()


def build_tree_svg(tree_path: Path | None, clade_map: dict[str, str]) -> str:
    if tree_path is None or not tree_path.is_file():
        return '<p class="muted">IQ-TREE Newick treefile not provided for this report.</p>'
    root = parse_newick(tree_path.read_text(encoding="utf-8", errors="replace"))
    if not root:
        return '<p class="muted">Could not parse Newick treefile.</p>'

    leaves: list[dict[str, Any]] = []
    has_lengths = False

    def walk(node: dict[str, Any]) -> None:
        nonlocal has_lengths
        if node["length"] > 0:
            has_lengths = True
        if not node["children"]:
            leaves.append(node)
        else:
            for ch in node["children"]:
                walk(ch)

    walk(root)
    if len(leaves) < 2:
        return '<p class="muted">Tree has fewer than 2 tips.</p>'

    row_h = 20 if len(leaves) <= 45 else 15
    top_pad, left_pad, tree_w, label_w, bottom_pad = 18, 24, 520, 260, 42
    width = left_pad + tree_w + label_w
    height = top_pad + len(leaves) * row_h + bottom_pad

    def assign_x(node: dict[str, Any], cur: float) -> float:
        node["x_raw"] = cur
        if not node["children"]:
            return cur
        return max(assign_x(ch, cur + (ch["length"] if has_lengths else 1.0)) for ch in node["children"])

    max_x = assign_x(root, 0.0) or 1.0
    leaf_idx = 0

    def assign_y(node: dict[str, Any]) -> float:
        nonlocal leaf_idx
        if not node["children"]:
            node["y"] = top_pad + leaf_idx * row_h
            leaf_idx += 1
            return node["y"]
        ys = [assign_y(ch) for ch in node["children"]]
        node["y"] = (ys[0] + ys[-1]) / 2.0
        return node["y"]

    assign_y(root)
    unique_clades = sorted({c for c in clade_map.values() if c})
    clade_colors = {c: CLADE_PALETTE[i % len(CLADE_PALETTE)] for i, c in enumerate(unique_clades)}
    elems: list[str] = []

    def draw(node: dict[str, Any]) -> None:
        nx = left_pad + (node["x_raw"] / max_x) * tree_w
        ny = node["y"]
        if node["children"]:
            ys = [ch["y"] for ch in node["children"]]
            elems.append(f'<line x1="{nx:.1f}" y1="{ys[0]:.1f}" x2="{nx:.1f}" y2="{ys[-1]:.1f}" stroke="#1E3A5F" stroke-width="1.5" />')
            for ch in node["children"]:
                cx = left_pad + (ch["x_raw"] / max_x) * tree_w
                cy = ch["y"]
                elems.append(f'<line x1="{nx:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" stroke="#1E3A5F" stroke-width="1.5" />')
                draw(ch)
            if node["name"] and len(leaves) <= 60:
                elems.append(f'<text x="{nx - 4:.1f}" y="{ny - 3:.1f}" text-anchor="end" class="tree-support">{esc(node["name"])}</text>')
        else:
            name = node["name"]
            clade = clade_map.get(name, "")
            dot_color = "#64748B" if name == "reference" else clade_colors.get(clade, "#00A3B4")
            short_name = name if len(name) <= 36 else name[:33] + "..."
            suffix = f" ({clade})" if clade else ""
            elems.append(
                f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="3.2" fill="{dot_color}" />'
                f'<text x="{nx + 7:.1f}" y="{ny + 3.5:.1f}" class="tree-tip">{esc(short_name)}{esc(suffix)}</text>'
            )

    draw(root)
    scale_y = height - 18
    if has_lengths:
        bar_val = max_x / 5.0
        bar_px = (bar_val / max_x) * tree_w
        elems.append(
            f'<line x1="{left_pad}" y1="{scale_y}" x2="{left_pad + bar_px:.1f}" y2="{scale_y}" stroke="#0D1B2A" stroke-width="2" />'
            f'<text x="{left_pad + bar_px / 2:.1f}" y="{scale_y + 13}" text-anchor="middle" class="svg-guide">{bar_val:.4g} subst/site</text>'
        )

    legend = ""
    if unique_clades:
        items = "".join(f'<span class="legend-item"><i style="background:{clade_colors[c]}"></i>{esc(c)}</span>' for c in unique_clades)
        legend = f'<div class="tree-legend">{items}</div>'

    return f'{legend}<div class="svg-wrap"><svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">{"".join(elems)}</svg></div>'


def build_clade_snp_stats(
    clade_rows: list[dict[str, str]],
    dist: dict[str, dict[str, int]],
) -> tuple[str, dict[str, str]]:
    groups: dict[str, list[str]] = {}
    ctrl_counts: dict[str, int] = {}
    nonctrl_counts: dict[str, int] = {}
    clade_map: dict[str, str] = {}

    for r in clade_rows:
        sid = r.get("matrix_id", "").strip()
        if not sid or sid == "reference":
            continue
        known = r.get("known_control_clade", "").strip()
        status = r.get("status", "").strip()
        cand = r.get("candidate_clade", "").strip()
        if known:
            clade = known
            ctrl_counts[clade] = ctrl_counts.get(clade, 0) + 1
        elif status == "provisional" and cand:
            clade = cand
            nonctrl_counts[clade] = nonctrl_counts.get(clade, 0) + 1
        else:
            continue
        groups.setdefault(clade, []).append(sid)
        clade_map[sid] = clade

    if not groups:
        return "", clade_map

    sorted_clades = sorted(groups.keys())
    count_rows = [
        [esc(c), str(len(groups[c])), str(ctrl_counts.get(c, 0)), str(nonctrl_counts.get(c, 0))]
        for c in sorted_clades
    ]

    within_rows = []
    for c in sorted_clades:
        members = [m for m in groups[c] if m in dist]
        vals = [dist[members[i]][members[j]] for i in range(len(members)) for j in range(i + 1, len(members)) if members[j] in dist[members[i]]]
        if vals:
            within_rows.append([esc(c), str(len(members)), f"{len(vals):,}", f"{min(vals):,}", f"{statistics.median(vals):,.1f}", f"{max(vals):,}"])
        else:
            within_rows.append([esc(c), str(len(members)), "0", "—", "—", "—"])

    between_rows = []
    for idx_a, ca in enumerate(sorted_clades):
        ma = [m for m in groups[ca] if m in dist]
        for cb in sorted_clades[idx_a + 1 :]:
            mb = [m for m in groups[cb] if m in dist]
            vals = [dist[a][b] for a in ma for b in mb if b in dist[a]]
            if vals:
                between_rows.append([esc(ca), esc(cb), f"{len(vals):,}", f"{min(vals):,}", f"{statistics.median(vals):,.1f}", f"{max(vals):,}"])

    stats_html = (
        "<h3>Clade Group Counts (Controls Grouped by Documented Clade)</h3>"
        + render_table(["Clade", "Total taxa", "Known controls", "Non-control samples"], count_rows, "clade-counts-table")
        + "<h3>Within-Clade Pairwise SNP Statistics</h3>"
        + render_table(["Clade", "Taxa", "Pairs", "Min SNPs", "Median SNPs", "Max SNPs"], within_rows, "within-clade-table")
    )
    if between_rows:
        stats_html += (
            "<h3>Between-Clade Pairwise SNP Statistics</h3>"
            + render_table(["Clade A", "Clade B", "Pairs", "Min SNPs", "Median SNPs", "Max SNPs"], between_rows, "between-clade-table")
        )
    return stats_html, clade_map


def build_html(args: argparse.Namespace) -> str:
    prov = read_json(args.provenance_json)
    snp_manifest = read_json(args.snp_manifest)
    amr_manifest = read_json(args.amr_manifest)
    clade_manifest = read_json(args.clade_manifest)

    cov_headers, cov_rows = read_tsv(args.coverage_qc)
    _aln_headers, aln_qc_rows = read_tsv(args.alignment_qc)
    ver_headers, ver_rows = read_tsv(args.versions_tsv)
    _amr_headers, amr_rows = read_tsv(args.amr_mutations)
    amr_mat_headers, amr_mat_rows = read_tsv(args.amr_matrix)
    _clade_headers, clade_rows = read_tsv(args.clades_tsv)

    taxa, dist = load_distance_matrix(args.distances_tsv)
    clade_stats_html, clade_map = build_clade_snp_stats(clade_rows, dist) if clade_rows else ("", {})

    fpg_meta = prov.get("fungiphylogen") or prov.get("pipeline") or {}
    fpg_ver = fpg_meta.get("version") or snp_manifest.get("fungiphylogen", {}).get("version", "2.0.0-dev")
    git_commit = fpg_meta.get("git_commit") or snp_manifest.get("fungiphylogen", {}).get("git_commit", "unknown")
    filter_expr = prov.get("effective_filter") or prov.get("filter_expression") or "see run_provenance.json"
    exec_profile = prov.get("nextflow", {}).get("profile") or prov.get("profile") or args.profile or "standard"
    filter_profile = prov.get("filter_profile") or args.filter_profile or "general"

    n_samples = len(cov_rows) or snp_manifest.get("alignment", {}).get("sample_count", 0)
    depth_key = next((k for k in ("mean_depth_x", "mean_depth", "meandepth", "avg_depth") if k in (cov_headers or [])), None)
    depths = [parse_float(r.get(depth_key, 0)) for r in cov_rows] if depth_key else []
    med_depth = f"{statistics.median(depths):.1f}x" if depths else "N/A"
    min_depth = f"{min(depths):.1f}x" if depths else "N/A"
    snp_cols = snp_manifest.get("alignment", {}).get("columns", "N/A")
    split_sites = snp_manifest.get("alignment", {}).get("split_multiallelic_positions", 0)

    amr_summary = amr_manifest.get("summary", {})
    amr_total = len(amr_rows) if args.amr_mutations else None
    amr_cat = amr_summary.get("catalogued_matches", 0)
    amr_hi = amr_summary.get("high_impact_review_required", 0)

    clade_counts: dict[str, int] = {}
    for r in clade_rows:
        if r.get("status") == "provisional" and r.get("candidate_clade"):
            c = r["candidate_clade"]
            clade_counts[c] = clade_counts.get(c, 0) + 1
    clade_kpi = (
        ", ".join(f"{k}: {v}" for k, v in sorted(clade_counts.items()))
        if clade_counts
        else ("Skipped" if not clade_rows else "Diagnostics only")
    )

    cov_table_rows = []
    for r in cov_rows:
        sid = r.get("sampleID") or r.get("sample_id") or r.get(cov_headers[0], "")
        md = parse_float(r.get(depth_key, 0)) if depth_key else 0.0
        cov_table_rows.append([esc(sid), depth_badge(md)] + [esc(r.get(h, "")) for h in cov_headers[1:]])
    cov_disp_headers = ["Sample ID", "Status"] + [h.replace("_", " ").title() for h in cov_headers[1:]] if cov_headers else []

    amb_rows = []
    for r in aln_qc_rows:
        metric = r.get("metric", "")
        if metric.startswith("ambiguous_bases["):
            amb_rows.append([esc(metric[len("ambiguous_bases[") : -1]), f"{parse_int(r.get('value', 0)):,}"])

    amr_section_html = ""
    if args.amr_mutations and args.amr_mutations.is_file():
        mut_rows = [
            [
                esc(r.get("gene", "")),
                f'<code>{esc(r.get("locus_tag", ""))}</code>',
                esc(r.get("drug_class", "")),
                f'<code>{esc(r.get("aa_change") or r.get("hgvs_p", ""))}</code>',
                f'<code>{esc(r.get("hgvs_c", ""))}</code>',
                amr_status_badge(r.get("review_status", "")),
                esc(r.get("evidence_level", "")),
                esc(r.get("n_samples_alt", "0")),
                esc(r.get("n_samples_het", "0")),
                esc(r.get("samples_carrying_alt", "")),
            ]
            for r in amr_rows
        ]
        disclaimer = amr_manifest.get("disclaimer", "Genotype detection does not replace antifungal susceptibility testing (AST/MIC).")
        mat_html = ""
        if amr_mat_headers and amr_mat_rows:
            sample_cols = amr_mat_headers[7:]
            m_rows = []
            for r in amr_mat_rows:
                cells = [f'<code>{esc(r.get("mutation_label", ""))}</code>']
                for sc in sample_cols:
                    st = r.get(sc, "")
                    cls = {"ALT": "gt-alt", "HET": "gt-het", "MISSING": "gt-miss", "OTHER_ALT": "gt-other"}.get(st, "gt-ref")
                    cells.append(f'<span class="gt {cls}">{esc(st)}</span>')
                m_rows.append(cells)
            mat_html = "<h3>Sample × Mutation Matrix</h3>" + render_table(["Mutation", *sample_cols], m_rows, "amr-matrix-table", sortable=False)
        amr_section_html = f"""
        <section class="card">
          <h2>5. Targeted Antifungal Resistance (<code>TARGETED_AMR</code>)</h2>
          <div class="callout callout-amber">{esc(disclaimer)}</div>
          <div class="mini-kpis">
            <div><span>Matched variants</span><strong>{len(amr_rows)}</strong></div>
            <div><span>Catalogued markers</span><strong>{amr_cat}</strong></div>
            <div><span>High-impact review</span><strong>{amr_hi}</strong></div>
            <div><span>Uncatalogued</span><strong>{amr_summary.get("observed_uncatalogued", len(amr_rows))}</strong></div>
          </div>
          {render_table(["Gene", "Locus tag", "Drug class", "AA change", "HGVS.c", "Status", "Evidence", "ALT", "HET", "Carriers"], mut_rows, "amr-table")}
          {mat_html}
        </section>"""

    clade_section_html = ""
    if args.clades_tsv and args.clades_tsv.is_file() and clade_rows:
        af_warn = ""
        if clade_manifest.get("af_filter_warning"):
            af_warn = '<div class="callout callout-amber"><strong>Note:</strong> Cohort allele-frequency filtering (<code>INFO/AF</code>) was active and may remove minority-clade markers in imbalanced cohorts. Consider <code>--filter_profile cauris_all</code>.</div>'
        c_rows = [
            [
                esc(r.get("matrix_id", "")), esc(r.get("known_control_clade", "")),
                clade_status_badge(r.get("status", ""), r.get("reason", "")),
                esc(r.get("candidate_clade", "")), esc(r.get("nearest_control", "")),
                esc(r.get("snps", "")), esc(r.get("runner_up_clade", "")),
                esc(r.get("runner_up_snps", "")), f'<code>{esc(r.get("reason", ""))}</code>',
            ]
            for r in clade_rows
        ]
        clade_section_html = f"""
        <section class="card">
          <h2>6. Provisional <em>C. auris</em> Clade Assignment &amp; Cluster SNP Statistics</h2>
          {af_warn}
          {clade_stats_html}
          <h3>Per-Sample Assignment &amp; Control Diagnostics</h3>
          <div class="callout" style="font-size:0.82rem"><strong>Status definitions:</strong> <strong>Provisional</strong> = non-control isolate assigned to its nearest control clade; <strong>Control diagnostic</strong> = documented control cross-checked against a same-clade peer control; <strong>Singleton control</strong> = sole control for its clade (excluded from self-selection by design, retained in its documented clade for statistics); <strong>Unassigned</strong> = insufficient comparable sites or cross-clade tie.</div>
          {render_table(["Sample ID", "Known control", "Status", "Candidate clade", "Nearest control", "SNPs", "Runner-up", "Runner-up SNPs", "Reason"], c_rows, "clade-table")}
        </section>"""

    v_rows = [[esc(r.get(h, "")) for h in ver_headers] for r in ver_rows] if ver_headers else []
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    short_commit = git_commit[:10] if git_commit and git_commit != "unknown" else "unknown"

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(args.project_name)} — FungiPhyloGen v{esc(fpg_ver)} Report</title>
<style>
  :root {{ --navy:#0D1B2A; --slate:#1E3A5F; --orange:#F07A28; --teal:#00A3B4; --green:#22C55E; --purple:#7C3AED; --bg:#F8FAFC; --border:#E2E8F0; --text:#0F172A; --muted:#64748B; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; background:var(--bg); color:var(--text); line-height:1.45; }}
  header {{ background:var(--navy); color:#FFF; padding:24px 32px; border-bottom:4px solid var(--orange); }}
  header h1 {{ margin:0 0 6px; font-size:1.55rem; }}
  header .meta {{ color:#CBD5E1; font-size:0.88rem; display:flex; flex-wrap:wrap; gap:16px; }}
  header code {{ background:rgba(255,255,255,0.12); padding:1px 6px; border-radius:4px; color:#F8FAFC; }}
  main {{ max-width:1220px; margin:22px auto; padding:0 20px 40px; }}
  .kpi-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(190px,1fr)); gap:14px; margin-bottom:18px; }}
  .kpi {{ background:#FFF; border:1px solid var(--border); border-top:3px solid var(--teal); border-radius:8px; padding:14px 16px; }}
  .kpi.orange {{ border-top-color:var(--orange); }} .kpi.purple {{ border-top-color:var(--purple); }} .kpi.navy {{ border-top-color:var(--slate); }}
  .kpi .label {{ font-size:0.78rem; text-transform:uppercase; letter-spacing:0.04em; color:var(--muted); }}
  .kpi .value {{ font-size:1.4rem; font-weight:700; color:var(--navy); margin-top:4px; }}
  .kpi .sub {{ font-size:0.8rem; color:var(--muted); margin-top:2px; }}
  .card {{ background:#FFF; border:1px solid var(--border); border-radius:8px; padding:20px 22px; margin-bottom:18px; }}
  h2 {{ margin:0 0 12px; font-size:1.12rem; color:var(--navy); border-bottom:1px solid var(--border); padding-bottom:8px; }}
  h3 {{ margin:16px 0 8px; font-size:0.96rem; color:var(--slate); }}
  .callout {{ padding:10px 14px; border-radius:6px; font-size:0.88rem; margin-bottom:14px; border-left:4px solid var(--teal); background:#F0FDFA; color:#134E4A; }}
  .callout-amber {{ border-left-color:var(--orange); background:#FFF7ED; color:#7C2D12; }}
  .mini-kpis {{ display:flex; flex-wrap:wrap; gap:18px; margin-bottom:12px; }}
  .mini-kpis > div {{ background:#F8FAFC; border:1px solid var(--border); border-radius:6px; padding:8px 14px; }}
  .mini-kpis span {{ display:block; font-size:0.75rem; color:var(--muted); }}
  .mini-kpis strong {{ font-size:1.05rem; color:var(--navy); }}
  .table-wrap {{ overflow-x:auto; }}
  table.data-table {{ width:100%; border-collapse:collapse; font-size:0.85rem; }}
  table.data-table th {{ background:var(--navy); color:#FFF; text-align:left; padding:8px 10px; white-space:nowrap; }}
  table.sortable th {{ cursor:pointer; }} table.sortable th:hover {{ background:var(--slate); }}
  table.data-table td {{ padding:7px 10px; border-bottom:1px solid var(--border); vertical-align:top; }}
  table.data-table tbody tr:nth-child(even) {{ background:#F8FAFC; }}
  table.heatmap {{ border-collapse:collapse; font-size:0.76rem; margin-top:8px; }}
  table.heatmap th, table.heatmap td {{ border:1px solid #FFF; padding:5px 7px; text-align:center; white-space:nowrap; }}
  table.heatmap th {{ background:#F1F5F9; color:var(--navy); }} table.heatmap th.hm-row {{ text-align:left; }}
  .pill {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.74rem; font-weight:600; white-space:nowrap; }}
  .pill-green {{ background:#DCFCE7; color:#166534; }} .pill-amber {{ background:#FEF3C7; color:#92400E; }}
  .pill-orange {{ background:#FFEDD5; color:#9A3412; }} .pill-red {{ background:#FEE2E2; color:#991B1B; }}
  .pill-teal {{ background:#CCFBF1; color:#115E59; }} .pill-purple {{ background:#EDE9FE; color:#5B21B6; }} .pill-slate {{ background:#E2E8F0; color:#334155; }}
  .gt {{ display:inline-block; padding:1px 6px; border-radius:4px; font-size:0.72rem; font-weight:600; }}
  .gt-alt {{ background:#F07A28; color:#FFF; }} .gt-het {{ background:#7C3AED; color:#FFF; }} .gt-miss {{ background:#CBD5E1; color:#334155; }} .gt-other {{ background:#00A3B4; color:#FFF; }} .gt-ref {{ background:#F1F5F9; color:#64748B; }}
  .svg-wrap {{ margin:12px 0; overflow-x:auto; }}
  .svg-label {{ font-size:11px; fill:#0F172A; font-family:monospace; }}
  .svg-val {{ font-size:11px; fill:#334155; font-weight:600; }}
  .svg-guide {{ font-size:10px; fill:#1E3A5F; font-weight:600; }}
  .tree-tip {{ font-size:11px; fill:#0F172A; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }}
  .tree-support {{ font-size:9px; fill:#64748B; }}
  .tree-legend {{ display:flex; flex-wrap:wrap; gap:12px; margin-bottom:8px; font-size:0.82rem; }}
  .legend-item {{ display:inline-flex; align-items:center; gap:6px; }}
  .legend-item i {{ display:inline-block; width:10px; height:10px; border-radius:50%; }}
  .muted {{ color:var(--muted); font-size:0.88rem; }}
  code {{ font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.84em; background:#F1F5F9; padding:1px 5px; border-radius:3px; }}
  details summary {{ cursor:pointer; font-weight:600; color:var(--slate); padding:6px 0; }}
  footer {{ text-align:center; color:var(--muted); font-size:0.8rem; padding-top:10px; }}
</style>
</head>
<body>
<header>
  <h1>FungiPhyloGen v{esc(fpg_ver)} — Run Summary Report</h1>
  <div class="meta">
    <span>Project: <strong>{esc(args.project_name)}</strong></span>
    <span>Profile: <code>{esc(exec_profile)}</code></span>
    <span>Filter profile: <code>{esc(filter_profile)}</code></span>
    <span>Commit: <code>{esc(short_commit)}</code></span>
    <span>Generated: {esc(generated_utc)}</span>
  </div>
</header>
<main>
  <div class="kpi-grid">
    <div class="kpi navy"><div class="label">Samples</div><div class="value">{esc(n_samples)}</div><div class="sub">Ploidy: {esc(args.ploidy)}</div></div>
    <div class="kpi"><div class="label">Median Depth</div><div class="value">{esc(med_depth)}</div><div class="sub">Min: {esc(min_depth)}</div></div>
    <div class="kpi navy"><div class="label">Core SNP Columns</div><div class="value">{esc(f"{snp_cols:,}" if isinstance(snp_cols, int) else snp_cols)}</div><div class="sub">Split multiallelic: {esc(split_sites)}</div></div>
    <div class="kpi orange"><div class="label">AMR Variants</div><div class="value">{esc("Skipped" if amr_total is None else amr_total)}</div><div class="sub">{esc(f"Catalogued: {amr_cat} · High-impact: {amr_hi}" if amr_total is not None else "Not run for this profile")}</div></div>
    <div class="kpi purple"><div class="label">Provisional Clades</div><div class="value" style="font-size:1.05rem">{esc(clade_kpi)}</div><div class="sub">Nearest-control panel</div></div>
  </div>
  <div class="callout">
    <strong>Active filter expression:</strong> <code>{esc(filter_expr)}</code><br>
    <span class="muted">Note: Variant merging uses <code>bcftools merge -0</code>; absent sample records are converted to reference genotypes prior to filtering.</span>
  </div>
  <section class="card"><h2>1. Alignment &amp; Coverage QC</h2>{build_depth_svg(cov_rows)}{render_table(cov_disp_headers, cov_table_rows, "cov-table")}</section>
  <section class="card"><h2>2. Core SNP Alignment QC</h2><div class="mini-kpis"><div><span>Alignment columns</span><strong>{esc(snp_cols)}</strong></div><div><span>Source VCF records</span><strong>{esc(snp_manifest.get("alignment", {}).get("source_vcf_records", "N/A"))}</strong></div><div><span>Split multiallelic positions</span><strong>{esc(split_sites)}</strong></div></div>{render_table(["Taxon", "Ambiguous bases (N)"], amb_rows, "amb-table")}</section>
  <section class="card"><h2>3. Pairwise SNP Distances &amp; Nearest Neighbors</h2>{build_distance_section(taxa, dist, args.distances_tsv.name if args.distances_tsv else "fpg_snp_distances.tsv")}</section>
  <section class="card"><h2>4. Maximum-Likelihood Phylogeny (IQ-TREE)</h2>{build_tree_svg(args.treefile, clade_map)}<p class="muted">Full tree &amp; QC artifacts: <code>phylogeny/iqtree/</code>, <code>phylogeny/rapidnj/</code>, <code>qc/multiqc/</code>, and <code>variants/msa/fpg_snp_aln.fa</code>.</p></section>
  {amr_section_html}
  {clade_section_html}
  <section class="card"><h2>7. Provenance &amp; Tool Versions</h2><details open><summary>Tool versions manifest ({len(ver_rows)} entries)</summary>{render_table([h.replace("_", " ").title() for h in ver_headers], v_rows, "ver-table")}</details></section>
  <footer>Generated by <code>fpg_generate_report.py</code> v{VERSION} (offline, zero external dependencies).</footer>
</main>
<script>
function sortTable(id, col) {{
  const table = document.getElementById(id), tbody = table.tBodies[0], rows = Array.from(tbody.rows);
  const asc = table.dataset.sortCol === String(col) && table.dataset.sortDir === "asc" ? false : true;
  rows.sort((a, b) => {{
    const x = a.cells[col].innerText.trim(), y = b.cells[col].innerText.trim();
    const nx = parseFloat(x.replace(/[,x%]/g, "")), ny = parseFloat(y.replace(/[,x%]/g, ""));
    return (!Number.isNaN(nx) && !Number.isNaN(ny)) ? (asc ? nx - ny : ny - nx) : (asc ? x.localeCompare(y) : y.localeCompare(x));
  }});
  rows.forEach(r => tbody.appendChild(r));
  table.dataset.sortCol = String(col); table.dataset.sortDir = asc ? "asc" : "desc";
}}
</script>
</body></html>"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-name", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", default="standard")
    parser.add_argument("--filter-profile", default="general")
    parser.add_argument("--ploidy", default="1")
    parser.add_argument("--coverage-qc", type=Path, default=None)
    parser.add_argument("--alignment-qc", type=Path, default=None)
    parser.add_argument("--distances-tsv", type=Path, default=None)
    parser.add_argument("--snp-manifest", type=Path, default=None)
    parser.add_argument("--treefile", type=Path, default=None)
    parser.add_argument("--versions-tsv", type=Path, default=None)
    parser.add_argument("--provenance-json", type=Path, default=None)
    parser.add_argument("--amr-mutations", type=Path, default=None)
    parser.add_argument("--amr-matrix", type=Path, default=None)
    parser.add_argument("--amr-manifest", type=Path, default=None)
    parser.add_argument("--clades-tsv", type=Path, default=None)
    parser.add_argument("--clade-manifest", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(build_html(args), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
````

## File: tests/test_fpg_vcf_to_snp_alignment.py
````python
#!/usr/bin/env python3
"""Regression tests for the FungiPhyloGen VCF-to-SNP alignment converter."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONVERTER = ROOT / "scripts" / "fpg_vcf_to_snp_alignment.py"
FIXTURES = ROOT / "validation" / "vcf_snp_alignment" / "fixtures"
EXPECTED = ROOT / "validation" / "vcf_snp_alignment" / "expected"


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def read_matrix(path: Path) -> tuple[list[str], dict[str, dict[str, int]]]:
    with path.open(encoding="utf-8") as handle:
        rows = [
            line.rstrip("\n").split("\t")
            for line in handle
            if line.strip()
        ]
    taxa = rows[0][1:]
    matrix = {
        row[0]: dict(zip(taxa, map(int, row[1:])))
        for row in rows[1:]
    }
    return taxa, matrix


class ConverterTests(unittest.TestCase):
    maxDiff = None

    def run_converter(
        self,
        fixture: str,
        prefix: Path,
        expect_success: bool = True,
        extra_args: list[str] | None = None,
    ) -> subprocess.CompletedProcess[str]:
        command = [
            sys.executable,
            str(CONVERTER),
            "--vcf",
            str(FIXTURES / fixture),
            "--output-prefix",
            str(prefix),
        ]
        if extra_args:
            command.extend(extra_args)

        result = subprocess.run(
            command,
            text=True,
            capture_output=True,
            check=False,
        )

        if expect_success and result.returncode != 0:
            self.fail(
                f"converter failed\nSTDOUT:\n{result.stdout}"
                f"\nSTDERR:\n{result.stderr}"
            )
        if not expect_success and result.returncode == 0:
            self.fail("converter unexpectedly succeeded")
        return result

    def test_split_site_reconstruction_and_distances(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "fpg_snp"
            self.run_converter("split_site_test.vcf", prefix)

            self.assertEqual(
                read_text(Path(f"{prefix}_aln.fa")),
                read_text(EXPECTED / "split_site_expected.fa"),
            )
            self.assertEqual(
                read_text(Path(f"{prefix}_distances.tsv")),
                read_text(EXPECTED / "split_site_expected_distances.tsv"),
            )
            self.assertEqual(
                read_text(Path(f"{prefix}_comparable_sites.tsv")),
                read_text(
                    EXPECTED /
                    "split_site_expected_comparable_sites.tsv"
                ),
            )
            sites = read_text(Path(f"{prefix}_sites.tsv"))
            self.assertIn("2\tchr1\t200\tA\tC,T\t2\t0\n", sites)

    def test_missing_call_is_retained_as_n(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "fpg_snp"
            self.run_converter("missing_call_test.vcf", prefix)

            fasta = read_text(Path(f"{prefix}_aln.fa"))
            self.assertIn(">S3\nNTG\n", fasta)

            qc = read_text(Path(f"{prefix}_alignment_qc.tsv"))
            self.assertIn("alignment_columns\t3\n", qc)
            self.assertIn("ambiguous_bases[S3]\t1\n", qc)

            taxa, matrix = read_matrix(
                Path(f"{prefix}_comparable_sites.tsv")
            )
            self.assertEqual(
                taxa,
                ["reference", "S1", "S2", "S3", "S4"],
            )
            self.assertEqual(matrix["reference"]["S3"], 2)
            self.assertEqual(matrix["S2"]["S3"], 2)
            self.assertEqual(matrix["reference"]["S2"], 3)

    def test_non_haploid_genotype_fails_without_partial_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "fpg_snp"
            result = self.run_converter(
                "haploid_test.vcf",
                prefix,
                expect_success=False,
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("non-haploid genotype '0/1'", result.stderr)
            self.assertFalse(Path(f"{prefix}_aln.fa").exists())
            self.assertFalse(Path(f"{prefix}_distances.tsv").exists())

    def test_no_secondary_filter_options(self):
        result = subprocess.run(
            [sys.executable, str(CONVERTER), "--help"],
            text=True,
            capture_output=True,
            check=True,
        )
        for forbidden in (
            "max_amb",
            "QUAL",
            "MQ",
            "FS",
            "INFO/DP",
            "INFO/AF",
            "INFO/AC",
        ):
            self.assertNotIn(forbidden, result.stdout)

    def test_manifest_records_version_commit_and_checksums(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "fpg_snp"
            self.run_converter(
                "split_site_test.vcf",
                prefix,
                extra_args=[
                    "--pipeline-version-file",
                    str(ROOT / "VERSION"),
                    "--git-commit",
                    "test-commit",
                ],
            )

            manifest_path = Path(f"{prefix}_manifest.json")
            self.assertTrue(manifest_path.is_file())
            manifest = json.loads(
                manifest_path.read_text(encoding="utf-8")
            )

            self.assertEqual(
                manifest["fungiphylogen"]["version"],
                Path("VERSION").read_text(encoding="utf-8").strip(),
            )
            self.assertEqual(
                manifest["fungiphylogen"]["git_commit"],
                "test-commit",
            )
            self.assertEqual(
                manifest["converter"]["version"],
                "1.2.0",
            )
            self.assertFalse(
                manifest["parameters"][
                    "secondary_biological_filtering"
                ]
            )
            self.assertEqual(manifest["alignment"]["columns"], 2)
            self.assertEqual(
                manifest["alignment"]["source_vcf_records"],
                3,
            )
            self.assertEqual(
                manifest["alignment"][
                    "split_multiallelic_positions"
                ],
                1,
            )
            self.assertEqual(len(manifest["input"]["sha256"]), 64)
            self.assertEqual(len(manifest["outputs"]), 5)

            for output in manifest["outputs"]:
                self.assertEqual(len(output["sha256"]), 64)


if __name__ == "__main__":
    unittest.main(verbosity=2)
````

## File: validation/vcf_snp_alignment/README.md
````markdown
# VCF-to-SNP alignment compatibility audit

## Scope

This audit evaluates the Broad-derived `vcfSnpsToFasta.py` converter against
the normalized, multi-sample, haploid `final.pass.vcf.gz` produced by
FungiPhyloGen's bcftools workflow.

## Confirmed baseline behaviour

The controlled fixture contains:

- an explicit haploid reference genotype;
- an explicit haploid alternate genotype;
- an explicit missing genotype;
- a multiallelic SNP with haploid allele indices 1 and 2;
- a heterozygous genotype in a haploid callset;
- an invariant reference-only site.

The existing converter:

- represents explicit missing genotypes as `N`;
- represents heterozygous genotypes as `N`;
- decodes haploid multiallelic allele indices 1 and 2;
- excludes invariant reference-only sites;
- produces equal-length sequences.

## Confirmed defect

`--max_amb_samples 0` produces the same alignment as
`--max_amb_samples 1`.

The zero threshold is not applied because the script tests the integer option
by truth value. Zero is false, so the default ambiguity allowance remains in
effect.

For FungiPhyloGen cohorts containing fewer than 10 samples, the workflow
calculates a 10% ambiguity allowance of zero. The current implementation
therefore does not enforce the intended ambiguity threshold for those
cohorts.

## Replacement requirements

The FungiPhyloGen-specific converter must:

1. consume `final.pass.vcf.gz` directly;
2. preserve all sites from the final PASS VCF without applying an additional ambiguity threshold;
3. preserve explicit `GT=0` as REF;
4. convert explicit missing genotypes to `N`;
5. handle unexpected heterozygous calls explicitly;
6. validate haploid allele indices;
7. reject duplicate sample identifiers;
8. reject malformed and duplicate sites;
9. emit deterministic, equal-length SNP-only sequences;
10. report retained and excluded sites;
11. report ambiguity per sample;
12. produce pairwise comparable-site counts alongside SNP differences.

## Production nine-isolate input audit

The validated nine-isolate `final.pass.vcf.gz` contains:

- 22,750 PASS SNP records;
- 103,524 haploid alternate genotypes (`GT=1`);
- 101,226 haploid reference genotypes (`GT=0`);
- no explicit missing genotypes;
- no diploid or phased genotypes;
- no invalid allele indices;
- 641 duplicated `CHROM:POS` keys.

All 641 duplicated keys contain two normalized biallelic records representing
one biological multiallelic nucleotide position. The normalized VCF therefore
contains 22,109 unique genomic positions.

A controlled split-site regression fixture confirmed that the current
Broad-derived converter correctly reconstructs normalized records sharing the
same chromosome and position as one biological alignment column.

The current converter produced the expected canonical FASTA and pairwise SNP
distance matrix. Split multiallelic positions are therefore not double-counted
by the current implementation.

Any replacement converter must preserve this validated reconstruction
behaviour and emit one alignment column per unique genomic position.

## Removal status (v2.0.0)

Legacy converters (`templates/vcfSnpsToFasta.py`, `templates/vcf2phylip.py`, and `templates/broad-fungalgroup/`) and the `VCF2PHYLIP` workflow process were permanently removed in `v2.0.0`. This audit is retained for provenance.
````

## File: main_fpg.nf
````
#!/usr/bin/env nextflow

// Backward-compatible entry point (primary entry point is now main.nf)
include { FUNGIPHYLOGEN } from './workflows/fpg'

workflow {
    FUNGIPHYLOGEN()
}
````

## File: setup_envs_osx.sh
````bash
#!/usr/bin/env bash
set -u

ENV_FILES=(
    "lib/align.yml"
    "lib/fpgVcf2FastaEnv.yml"
    "lib/callVar.yml"
    "lib/phylo.yml"
    "lib/fpgDenovo.yml"
    "lib/fpgSNPannotation.yml"
    "lib/mask.yml"
    "lib/fpgtrimReads.yml"
)

echo "=========================================="
echo "Starting Conda Environment Setup for FungiPhyloGen (macOS)"
echo "=========================================="

if ! command -v conda &> /dev/null; then
    echo "Error: Conda is not installed or not in your PATH."
    exit 1
fi

CONDA_BASE="$(conda info --base)"

if [[ "$(uname -m)" == "arm64" ]] && ! arch -x86_64 /usr/bin/true 2>/dev/null; then
    echo "Error: Rosetta 2 is required for osx-64 bioinformatics packages on Apple Silicon."
    echo "Run: softwareupdate --install-rosetta --agree-to-license"
    exit 1
fi

for env_file in "${ENV_FILES[@]}"; do
    if [ -f "$env_file" ]; then
        env_name=$(awk '/^name:/ {print $2; exit}' "$env_file" | tr -d '\r')
        echo "Processing $env_file (Env Name: $env_name)..."

        if conda info --envs | awk '{print $1}' | grep -Fxq "$env_name"; then
            echo "  [SKIP] Environment '$env_name' already exists."
        else
            echo "  [CREATE] Creating environment '$env_name' using osx-64 emulation..."
            if CONDA_SUBDIR=osx-64 CONDA_CHANNEL_PRIORITY=flexible \
                conda env create --file "$env_file" --solver=libmamba; then
                conda config --file "${CONDA_BASE}/envs/${env_name}/.condarc" --set subdir osx-64
                echo "  [SUCCESS] $env_name created successfully."
            else
                echo "  [ERROR] Failed to create $env_name."
            fi
        fi
    else
        echo "  [WARNING] File $env_file not found. Skipping."
    fi
    echo "------------------------------------------"
done

echo "All tasks finished."
````

## File: setup_envs.sh
````bash
#!/usr/bin/env bash
set -u

ENV_FILES=(
    "lib/align.yml"
    "lib/fpgVcf2FastaEnv.yml"
    "lib/callVar.yml"
    "lib/phylo.yml"
    "lib/fpgDenovo.yml"
    "lib/fpgSNPannotation.yml"
    "lib/mask.yml"
    "lib/fpgtrimReads.yml"
)

echo "=========================================="
echo "Starting Conda Environment Setup"
echo "=========================================="

if ! command -v conda &> /dev/null; then
    echo "Error: Conda is not installed or not in your PATH."
    exit 1
fi

for env_file in "${ENV_FILES[@]}"; do
    if [ -f "$env_file" ]; then
        env_name=$(awk '/^name:/ {print $2; exit}' "$env_file" | tr -d '\r')
        echo "Processing $env_file (Env Name: $env_name)..."

        if conda info --envs | awk '{print $1}' | grep -Fxq "$env_name"; then
            echo "  [SKIP] Environment '$env_name' already exists."
        else
            echo "  [CREATE] Creating environment '$env_name'..."
            if conda env create --file "$env_file" --solver=libmamba -y; then
                echo "  [SUCCESS] $env_name created successfully."
            else
                echo "  [ERROR] Failed to create $env_name."
            fi
        fi
    else
        echo "  [WARNING] File $env_file not found. Skipping."
    fi
    echo "------------------------------------------"
done

echo "All tasks finished."
````

## File: conf/modules.config
````
/*
 * -------------------------------------------------
 * Centralized publishDir & module output layout
 * -------------------------------------------------
 */

process {
    withName: '.*:FASTQCRAW' {
        publishDir = [
            path: { "${params.resultsDir}/qc/raw_fastqc" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:FASTQCCLEAN' {
        publishDir = [
            path: { "${params.resultsDir}/qc/clean_fastqc" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:MULTIQCRAW' {
        publishDir = [
            path: { "${params.resultsDir}/qc/multiqc/raw" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:MULTIQCCLEAN' {
        publishDir = [
            path: { "${params.resultsDir}/qc/multiqc/clean" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:trimReads' {
        publishDir = [
            path: { "${params.resultsDir}/trimmed" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:MASKREF' {
        publishDir = [
            path: { "${params.resultsDir}/reference/masked" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:INDEXREF' {
        publishDir = [
            path: { "${params.resultsDir}/reference/index" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:(ALIGNBWAMEM|MARKDUPS|SORTMARKED|SAMINDEX)' {
        publishDir = [
            path: { "${params.resultsDir}/align" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:(BAM_COVERAGE_QC|AGGREGATE_COVERAGE_QC)' {
        publishDir = [
            path: { "${params.resultsDir}/qc/alignment_coverage" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:CALLVARIANTS' {
        publishDir = [
            path: { "${params.resultsDir}/variants/raw_per_sample" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:FILTERSAMPLE' {
        publishDir = [
            path: { "${params.resultsDir}/variants/filtered_per_sample" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:BCFMERGE' {
        publishDir = [
            path: { "${params.resultsDir}/variants/merged" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:REHEADERVCF' {
        publishDir = [
            path: { "${params.resultsDir}/variants/reheadered" },
            mode: 'symlink',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:BCFNORM' {
        publishDir = [
            path: { "${params.resultsDir}/variants/normalized" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:SOFTFILTERVCF' {
        publishDir = [
            path: { "${params.resultsDir}/variants/soft_filtered" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:FILTERVCF' {
        publishDir = [
            path: { "${params.resultsDir}/variants/final_vcf" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:VCFSNPS2FASTA' {
        publishDir = [
            path: { "${params.resultsDir}/variants/msa" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:RUNIQTREE' {
        publishDir = [
            path: { "${params.resultsDir}/phylogeny/iqtree" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:RUNRAPIDNJ' {
        publishDir = [
            path: { "${params.resultsDir}/phylogeny/rapidnj" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:RUNSNPDISTS' {
        publishDir = [
            path: { "${params.resultsDir}/phylogeny/snpdists" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:RUNSNPEFF' {
        publishDir = [
            path: { "${params.resultsDir}/annotation/snpeff" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:TARGETED_AMR' {
        publishDir = [
            path: { "${params.resultsDir}/annotation/amr" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:CAURIS_CLADE_ASSIGN' {
        publishDir = [
            path: { "${params.resultsDir}/clade_assignment" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:SPADES' {
        errorStrategy = { task.exitStatus in [137, 140, 143] && task.attempt <= 2 ? 'retry' : 'ignore' }
        publishDir = [
            path: { "${params.resultsDir}/assemblies" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:ASSEMBLY_QC' {
        publishDir = [
            path: { "${params.resultsDir}/assemblies" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
    withName: '.*:COLLECT_VERSIONS' {
        publishDir = [
            path: { "${params.resultsDir}/pipeline_info" },
            mode: 'copy'
        ]
    }

    withName: '.*:FINAL_REPORT' {
        publishDir = [
            path: { "${params.resultsDir}/report" },
            mode: 'copy',
            saveAs: { filename -> filename == 'versions.yml' ? null : filename }
        ]
    }
}
````

## File: modules/denovo.nf
````
process SPADES {
    tag "${meta.id}"
    label 'process_long'

    conda "${params.condaCacheDir}/fpgDenovo"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_scaffolds.fasta"), emit: scaf
    path "${meta.id}_assembly_graph_with_scaffolds.gfa", emit: scaf_gfa
    path "${meta.id}_scaffolds.paths",                   emit: scaf_path
    path "versions.yml",                                 emit: versions

    script:
    def mem_gb        = task.memory ? Math.max(4, task.memory.toGiga() as int) : 8
    def mode_flag     = params.spades_mode == 'careful' ? '--careful' : '--isolate'
    def only_asm_flag = params.spades_only_assembler ? '--only-assembler' : ''
    def k_flag        = params.spades_k ? "-k ${params.spades_k}" : ''
    def runtime_env   = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    spades.py \\
        -o "${meta.id}" \\
        ${mode_flag} \\
        ${only_asm_flag} \\
        ${k_flag} \\
        -1 "${reads[0]}" \\
        -2 "${reads[1]}" \\
        -t ${task.cpus} \\
        -m ${mem_gb} \\
        --cov-cutoff auto

    cp "${meta.id}/scaffolds.fasta" "${meta.id}_scaffolds.fasta"
    cp "${meta.id}/assembly_graph_with_scaffolds.gfa" "${meta.id}_assembly_graph_with_scaffolds.gfa"
    cp "${meta.id}/scaffolds.paths" "${meta.id}_scaffolds.paths"

    rm -rf "${meta.id}/K"* "${meta.id}/corrected" "${meta.id}/tmp" "${meta.id}/misc"

    SPADES_VER=\$( (spades.py --version 2>&1 || true) | awk '{v=\$NF} END {gsub(/^v/, "", v); print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        spades: "\${SPADES_VER}"
    END_VERSIONS
    """
}

process ASSEMBLY_QC {
    tag "assembly_qc"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgDenovo"

    input:
    path scaffolds

    output:
    path "${params.prjName}_assembly_stats.tsv", emit: stats
    path "versions.yml",                         emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    seqfu stats ${scaffolds} > "${params.prjName}_assembly_stats.tsv"

    SEQFU_VER=\$( (seqfu version 2>&1 || true) | awk 'NR==1 {v=\$NF} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        seqfu: "\${SEQFU_VER}"
    END_VERSIONS
    """
}

workflow DENOVO {
    take:
    ch_reads

    main:
    SPADES(ch_reads)
    ASSEMBLY_QC(SPADES.out.scaf.map { _meta, fasta -> fasta }.collect())

    ch_versions = SPADES.out.versions.first().mix(ASSEMBLY_QC.out.versions)

    emit:
    scaf      = SPADES.out.scaf
    scaf_gfa  = SPADES.out.scaf_gfa
    scaf_path = SPADES.out.scaf_path
    stats     = ASSEMBLY_QC.out.stats
    versions  = ch_versions
}
````

## File: modules/fastqc.nf
````
process fqc {
    tag "${meta.id}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    tuple val(meta), path(reads)
    path contaminants
    path adapters

    output:
    path "*.html", emit: html
    path "*.zip",  emit: zip
    path "versions.yml", emit: versions

    script:
    def cont_arg    = contaminants ? "--contaminants \"${contaminants}\"" : ''
    def adp_arg     = adapters ? "--adapters \"${adapters}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    fastqc \\
        --outdir . \\
        ${cont_arg} \\
        ${adp_arg} \\
        --threads ${task.cpus} \\
        ${reads}

    FASTQC_VER=\$( (fastqc --version 2>&1 || true) | awk '{gsub(/^FastQC v/, ""); v=\$1} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        fastqc: "\${FASTQC_VER}"
    END_VERSIONS
    """
}
````

## File: modules/indexref.nf
````
process GETREPEATS {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path ref

    output:
    path 'out.delta',      emit: delta
    path 'out.coords.tsv', emit: coords_tsv
    path 'versions.yml',   emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    nucmer --coords "$ref" "$ref"
    show-coords -r -T -H out.delta > out.coords.tsv

    MUMMER_VER=\$( (nucmer --version 2>&1 || true) | awk '/version/ {v=\$NF} END {print (v ? v : "3.23")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        mummer: "\${MUMMER_VER}"
    END_VERSIONS
    """
}

process REPEATSBED {
    tag "repeats_bed"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path coords_tsv

    output:
    path 'repeats.bed',  emit: rpts_bed
    path 'versions.yml', emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    awk -F'\\t' 'BEGIN { OFS="\\t" }
        !(\$8 == \$9 && \$1 == \$3 && \$2 == \$4) {
            s = (\$1 < \$2 ? \$1 : \$2) - 1
            e = (\$1 < \$2 ? \$2 : \$1)
            if (s < 0) s = 0
            if (e > s) print \$8, s, e
        }' "$coords_tsv" \\
      | LC_ALL=C sort -k1,1 -k2,2n \\
      > repeats.raw.bed

    if [[ -s repeats.raw.bed ]]; then
        bedtools merge -i repeats.raw.bed > repeats.bed
    else
        : > repeats.bed
    fi

    BT_VER=\$( (bedtools --version 2>&1 || true) | awk 'NR==1 {gsub(/^v/, "", \$2); v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bedtools: "\${BT_VER}"
    END_VERSIONS
    """
}

process MASKREF {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path ref
    path bed

    output:
    path "${ref.simpleName}_masked.fasta", emit: masked_fa
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    maskFastaFromBed -fi "$ref" -bed "$bed" -fo "${ref.simpleName}_masked.fasta"

    BT_VER=\$( (bedtools --version 2>&1 || true) | awk 'NR==1 {gsub(/^v/, "", \$2); v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bedtools: "\${BT_VER}"
    END_VERSIONS
    """
}

process INDEXREF {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    path ref

    output:
    path "bwa", emit: indx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p bwa
    bwa index -p "bwa/${ref.simpleName}" "$ref"

    BWA_VER=\$( (bwa 2>&1 || true) | awk '/^Version:/ {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bwa: "\${BWA_VER}"
    END_VERSIONS
    """
}
````

## File: modules/trimreads.nf
````
process trimReads {
    tag "${meta.id}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_{1,2}.trimmed.fq.gz"), emit: rds
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    trim_galore -q 30 \\
        --length 50 --trim-n -o "." --gzip \\
        --cores ${task.cpus} --paired "${reads[0]}" "${reads[1]}" \\
        --no_report_file --basename "${meta.id}"

    mv "${meta.id}_val_1.fq.gz" "${meta.id}_1.trimmed.fq.gz"
    mv "${meta.id}_val_2.fq.gz" "${meta.id}_2.trimmed.fq.gz"

    TG_VER=\$( (trim_galore --version 2>&1 || true) | awk '/version/ {v=\$2} END {print (v ? v : "unknown")}' )
    CUT_VER=\$( (cutadapt --version 2>&1 || true) | awk 'NR==1 {v=\$1} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        trim_galore: "\${TG_VER}"
        cutadapt: "\${CUT_VER}"
    END_VERSIONS
    """
}

workflow trim {
    take:
    ch_input

    main:
    trimReads(ch_input)

    emit:
    rds      = trimReads.out.rds
    versions = trimReads.out.versions
}
````

## File: nextflow.config
````
/*
 * -------------------------------------------------
 * FungiPhyloGen v2.0.0 Nextflow Configuration
 * -------------------------------------------------
 */

manifest {
    name            = 'stanikae/FungiPhyloGen'
    author          = 'Stanford Kwenda'
    homePage        = 'https://github.com/stanikae/FungiPhyloGen'
    description     = 'Reproducible Nextflow DSL2 pipeline for fungal genomic epidemiology'
    mainScript      = 'main.nf'
    nextflowVersion = '>=24.04.0'
    version         = '2.0.0-dev'
}

params {
    // Input / Output
    inputDir    = "${launchDir}"
    resultsDir  = "${launchDir}/results"
    samplesheet = "${launchDir}/samplesheet.csv"

    // Default reference pair (override explicitly for other species/assemblies)
    refseq      = "${projectDir}/ref/c_auris_clade-I_ref/Clade_I_B8441.fna"
    gbk         = "${projectDir}/ref/c_auris_clade-I_ref/Clade_I_B8441.gbff"

    // Optional FastQC custom lists (null = use FastQC built-in defaults)
    fastqc_contaminants = null
    fastqc_adapters     = null

    // Analysis Logic & Filter Profiles
    ploidy         = 1
    prjName        = "PRJ01"
    filter_profile = "general"
    skip_trimming  = false
    iqtree_seed    = null

    // Optional v2.0 feature toggles
    cauris_clade_controls  = null
    run_amr                = true
    amr_cauris_ref_version = "v3"
    amr_gene_list          = null
    amr_gene_map           = null
    amr_catalogue          = null
    amr_effects            = "missense_variant,stop_gained,start_lost,stop_lost,frameshift_variant,inframe_deletion,inframe_insertion,splice_donor_variant,splice_acceptor_variant"

    // Optional de novo assembly (SPAdes hardened for fungal genomes)
    run_denovo             = false
    spades_mode            = "isolate"
    spades_only_assembler  = false
    spades_k               = null

    // Haploid population-SNP filter profiles (resolved dynamically at runtime)
    filters = [
        'general'         : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25',
        'cauris'          : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25',
        'cauris_small'    : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25',
        'cauris_batch'    : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25',
        'cauris_all'      : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0)',
        'wanomalus_small' : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.75',
        'wanomalus_batch' : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.85',
        'cparapsilosis'   : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/DP<10',
        'crypto'          : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AC<2',
        'crypto_all'      : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0)',
        'crypto_common'   : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25',
        'cneoformans'     : 'TYPE!="snp" || MQ<40 || QUAL<30 || FS>60 || (MQSBZ < -2.0 || MQSBZ > 2.0) || INFO/AF<0.25'
    ]

    // Conda environment parent directory (used when conda.enabled = true)
    condaCacheDir = "${env('HOME')}/anaconda3/envs"
}

process {
    resourceLimits = [
        cpus: 4,
        memory: 12.GB,
        time: 240.h
    ]

    cpus   = { 1    * task.attempt }
    memory = { 6.GB * task.attempt }
    time   = { 4.h  * task.attempt }

    errorStrategy = { task.exitStatus in [143,137,104,134,139] ? 'retry' : 'finish' }
    maxRetries    = 3

    withLabel: process_low {
        cpus   = { 2     * task.attempt }
        memory = { 6.GB  * task.attempt }
        time   = { 4.h   * task.attempt }
    }

    withLabel: process_medium {
        cpus   = { 6     * task.attempt }
        memory = { 32.GB * task.attempt }
        time   = { 8.h   * task.attempt }
    }

    withLabel: process_high {
        cpus   = { 12    * task.attempt }
        memory = { 64.GB * task.attempt }
        time   = { 24.h  * task.attempt }
    }

    withLabel: process_long {
        cpus   = { 12    * task.attempt }
        memory = { 64.GB * task.attempt }
        time   = { 48.h  * task.attempt }
    }
}

profiles {
    standard {
        process.executor    = 'local'
        conda.enabled       = true
        docker.enabled      = false
        singularity.enabled = false
        apptainer.enabled   = false
        process.resourceLimits = [
            cpus: 4,
            memory: 8.GB,
            time: 240.h
        ]
    }

    slurm {
        process.executor         = 'slurm'
        process.queue            = 'batch'
        executor.queueSize       = 30
        executor.submitRateLimit = '3 sec'
        conda.enabled            = true
        params.condaCacheDir     = '/spaces/stanford/anaconda3/envs'
        process.resourceLimits   = [
            cpus: 32,
            memory: 128.GB,
            time: 240.h
        ]
    }

    docker {
        docker.enabled      = true
        conda.enabled       = false
        singularity.enabled = false
        apptainer.enabled   = false
    }

    docker_arm64 {
        docker.enabled      = true
        docker.runOptions   = '--platform linux/amd64'
        conda.enabled       = false
        singularity.enabled = false
        apptainer.enabled   = false
    }

    apptainer {
        apptainer.enabled    = true
        apptainer.autoMounts = true
        conda.enabled        = false
        docker.enabled       = false
        singularity.enabled  = false
    }

    singularity {
        singularity.enabled    = true
        singularity.autoMounts = true
        conda.enabled          = false
        docker.enabled         = false
        apptainer.enabled      = false
    }
}

includeConfig 'conf/modules.config'
includeConfig 'conf/containers.config'
````

## File: VERSION
````
2.0.0-dev
````

## File: modules/bwaAlign.nf
````
process ALIGNBWAMEM {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    path bwa_index
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("bwa/${meta.id}.bam"), emit: aln_bam
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p bwa

    INDEX_BWT=\$(find -L "${bwa_index}" -maxdepth 1 -name "*.bwt" | awk 'NR==1 {v=\$0} END {print v}')
    if [[ -z "\$INDEX_BWT" ]]; then
        echo "ERROR: No BWA index (.bwt) found in staged directory: ${bwa_index}" >&2
        exit 1
    fi
    INDEX_PREFIX="\${INDEX_BWT%.bwt}"

    bwa mem -M -t ${task.cpus} \\
        -R "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tLB:${meta.id}\\tPL:ILLUMINA" \\
        "\$INDEX_PREFIX" \\
        "${reads[0]}" "${reads[1]}" \\
      | samtools sort --threads ${task.cpus} --output-fmt BAM -o "bwa/${meta.id}.bam" -

    BWA_VER=\$( (bwa 2>&1 || true) | awk '/^Version:/ {v=\$2} END {print (v ? v : "unknown")}' )
    SAM_VER=\$( (samtools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bwa: "\${BWA_VER}"
        samtools: "\${SAM_VER}"
    END_VERSIONS
    """
}

process MARKDUPS {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_marked.bam"), emit: marked
    path "${meta.id}_metrics.txt", emit: dups_metric
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    picard MarkDuplicates \\
        --INPUT "$bam" \\
        --OUTPUT "${meta.id}_marked.bam" \\
        --METRICS_FILE "${meta.id}_metrics.txt" \\
        --ASSUME_SORTED true \\
        --VALIDATION_STRINGENCY SILENT

    PICARD_VER=\$( (picard MarkDuplicates --version 2>&1 || true) | awk -F'Version:' 'NF>1 {v=\$2} END {gsub(/[[:space:]]+/, "", v); print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        picard: "\${PICARD_VER}"
    END_VERSIONS
    """
}

process SORTMARKED {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_sorted_marked.bam"), emit: sorted
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    samtools sort --threads ${task.cpus} --output-fmt BAM -o "${meta.id}_sorted_marked.bam" "$bam"

    SAM_VER=\$( (samtools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        samtools: "\${SAM_VER}"
    END_VERSIONS
    """
}

process SAMINDEX {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_sorted_marked.bam.bai"), emit: bai
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    samtools index -@ ${task.cpus} "$bam" "${meta.id}_sorted_marked.bam.bai"

    SAM_VER=\$( (samtools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        samtools: "\${SAM_VER}"
    END_VERSIONS
    """
}

process BAM_COVERAGE_QC {
    tag "${meta.id}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path "${meta.id}_coverage_qc.tsv", emit: qc
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    FLAGSTAT=\$(samtools flagstat -@ ${task.cpus} "$bam" | awk '
        NR==1 { total=\$1 }
        /^[0-9]+ \\+ [0-9]+ mapped \\(/ { mapped=\$1 }
        END {
            if (mapped == "") mapped = 0
            pct = (total > 0) ? (100.0 * mapped / total) : 0
            printf "%d\\t%d\\t%.2f", total, mapped, pct
        }')

    DEPTH_STATS=\$(samtools depth -aa "$bam" | awk '
        BEGIN { total=0; sum_dp=0; ge1=0; ge5=0; ge10=0 }
        {
            total++
            sum_dp += \$3
            if (\$3 >= 1)  ge1++
            if (\$3 >= 5)  ge5++
            if (\$3 >= 10) ge10++
        }
        END {
            mean_dp = (total > 0) ? (sum_dp / total) : 0
            b1  = (total > 0) ? (100.0 * ge1  / total) : 0
            b5  = (total > 0) ? (100.0 * ge5  / total) : 0
            b10 = (total > 0) ? (100.0 * ge10 / total) : 0
            printf "%d\\t%.2f\\t%d\\t%.2f\\t%d\\t%.2f\\t%d\\t%.2f", total, mean_dp, ge1, b1, ge5, b5, ge10, b10
        }')

    {
        printf "sampleID\\ttotal_reads\\tmapped_reads\\tmapped_pct\\treference_bp\\tmean_depth_x\\tbases_ge_1x\\tbreadth_ge_1x_pct\\tbases_ge_5x\\tbreadth_ge_5x_pct\\tbases_ge_10x\\tbreadth_ge_10x_pct\\n"
        printf "%s\\t%s\\t%s\\n" "${meta.id}" "\$FLAGSTAT" "\$DEPTH_STATS"
    } > "${meta.id}_coverage_qc.tsv"

    SAM_VER=\$( (samtools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        samtools: "\${SAM_VER}"
    END_VERSIONS
    """
}

process AGGREGATE_COVERAGE_QC {
    tag "coverage_summary"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path qc_files

    output:
    path "${params.prjName}_alignment_coverage_qc.tsv", emit: summary

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    first_file=\$(ls -1 *_coverage_qc.tsv | awk 'NR==1 {v=\$0} END {print v}')
    head -n 1 "\$first_file" > "${params.prjName}_alignment_coverage_qc.tsv"
    for f in *_coverage_qc.tsv; do
        tail -n +2 "\$f"
    done | LC_ALL=C sort -k1,1 >> "${params.prjName}_alignment_coverage_qc.tsv"
    """
}
````

## File: modules/phyloTrees.nf
````
process RUNIQTREE {
    tag "${params.prjName}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "*.contree",  emit: con
    path "*.treefile", emit: tre
    path "*.iqtree",   emit: iq_log
    path "*.mldist",   emit: mldist
    path "*.bionj",    emit: bionj
    path "*.log",      emit: log
    path "*.gz",       emit: zp
    path "versions.yml", emit: versions

    script:
    def seed_arg    = params.iqtree_seed != null ? "-seed ${params.iqtree_seed}" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    IQTREE_BIN=\$(command -v iqtree2 || command -v iqtree)

    "\$IQTREE_BIN" -s "$msa" --prefix "${params.prjName}" -T AUTO -m GTR+F+ASC+R4 -o "reference" -B 1000 --threads-max ${task.cpus} ${seed_arg}

    IQ_VER=\$( ("\$IQTREE_BIN" --version 2>&1 || true) | awk '/version/ {for (i=1;i<=NF;i++) if (\$i=="version" && v=="") v=\$(i+1)} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        iqtree: "\${IQ_VER}"
    END_VERSIONS
    """
}

process RUNRAPIDNJ {
    tag "${params.prjName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "*.dist", emit: dist
    path "*.nwk",  emit: nwk
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    rapidnj -i fa -c ${task.cpus} -b 1000 -o m -x "${params.prjName}.rapidnj.1000bootstraps.dist" "$msa"
    rapidnj -i fa -c ${task.cpus} -b 1000 -o t -x "${params.prjName}.rapidnj.1000bootstraps.nwk" "$msa"

    RNJ_VER=\$( (rapidnj 2>&1 || true) | awk '{for (i=1;i<=NF;i++) if (\$i ~ /^[0-9]+\\.[0-9]+(\\.[0-9]+)?\$/ && v=="") v=\$i} END {print (v ? v : "2.3.2")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        rapidnj: "\${RNJ_VER}"
    END_VERSIONS
    """
}

process RUNSNPDISTS {
    tag "${params.prjName}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "snpdists/${params.prjName}.snpdist.csv",       emit: dist
    path "snpdists/${params.prjName}.snpdistmolten.csv", emit: molt
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p snpdists

    snp-dists -j ${task.cpus} -c "$msa" > "snpdists/${params.prjName}.snpdist.csv"
    snp-dists -j ${task.cpus} -a -m -c "$msa" > "snpdists/${params.prjName}.snpdistmolten.csv"

    SD_VER=\$( (snp-dists -v 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        snp-dists: "\${SD_VER}"
    END_VERSIONS
    """
}

workflow WFIQTREE {
    take:
    aln

    main:
    RUNIQTREE(aln)
    RUNSNPDISTS(aln)

    ch_versions = RUNIQTREE.out.versions.mix(RUNSNPDISTS.out.versions)

    emit:
    con_tre   = RUNIQTREE.out.con
    iq_tre    = RUNIQTREE.out.tre
    iq_log    = RUNIQTREE.out.iq_log
    iq_mldist = RUNIQTREE.out.mldist
    iq_bionj  = RUNIQTREE.out.bionj
    log_file  = RUNIQTREE.out.log
    snp_dist  = RUNSNPDISTS.out.dist
    snp_molt  = RUNSNPDISTS.out.molt
    versions  = ch_versions
}
````

## File: .gitignore
````
__pycache__/
**/__pycache__/
*.py[cod]
.DS_Store
**/.DS_Store
.nextflow/
.nextflow.log*
work/
results/
logs/
containers/
resolved_config*.txt
fpg_repomix.md
````

## File: CHANGELOG.md
````markdown
# Changelog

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
````

## File: workflows/fpg.nf
````
include { fqc as FASTQCRAW }               from '../modules/fastqc.nf'
include { fqc as FASTQCCLEAN }             from '../modules/fastqc.nf'
include { mqc as MULTIQCRAW }              from '../modules/multiqc.nf'
include { mqc as MULTIQCCLEAN }            from '../modules/multiqc.nf'
include { trim }                           from '../modules/trimreads.nf'
include { GETREPEATS; REPEATSBED; MASKREF; INDEXREF } from '../modules/indexref.nf'
include { ALIGNBWAMEM; MARKDUPS; SORTMARKED; SAMINDEX; BAM_COVERAGE_QC; AGGREGATE_COVERAGE_QC } from '../modules/bwaAlign.nf'
include { BCFTOOLS }                       from '../modules/callVariants.nf'
include { WFIQTREE; RUNRAPIDNJ }           from '../modules/phyloTrees.nf'
include { WFANNOTATESNP }                  from '../modules/annotate.nf'
include { TARGETED_AMR }                   from '../modules/targetedAmr.nf'
include { CAURIS_CLADE_ASSIGN }            from '../modules/caurisClades.nf'
include { DENOVO }                         from '../modules/denovo.nf'
include { COLLECT_VERSIONS }               from '../modules/versions.nf'
include { FINAL_REPORT }                   from '../modules/report.nf'

def resolveGitCommit(repoDir) {
    if (workflow.commitId) {
        return workflow.commitId
    }
    try {
        def proc = ['git', '-C', repoDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        if (proc.exitValue() == 0) {
            def sha = proc.text.trim()
            if (sha) return sha
        }
    } catch (_ignored) {
    }
    return 'unknown'
}

workflow FUNGIPHYLOGEN {

    // 1. Dynamic filter profile & parameter validation
    def active_filter = params.filters[params.filter_profile]
    if (!active_filter) {
        error """
        ================================================================
        CRITICAL ERROR: Invalid Filter Profile '${params.filter_profile}'
        ================================================================
        Available Profiles:
          - ${params.filters.keySet().join('\n          - ')}
        """.stripIndent()
    }

    if (!(params.amr_cauris_ref_version in ['v2', 'v3'])) {
        error "Invalid --amr_cauris_ref_version '${params.amr_cauris_ref_version}'. Allowed values: 'v2', 'v3'."
    }

    if (!(params.spades_mode in ['isolate', 'careful'])) {
        error "Invalid --spades_mode '${params.spades_mode}'. Allowed values: 'isolate', 'careful'."
    }

    if (!params.samplesheet) {
        error "Input samplesheet not specified. Provide --samplesheet <file.csv>"
    }

    def refseq_file = file(params.refseq, checkIfExists: true)
    def gbk_file    = file(params.gbk, checkIfExists: true)
    def sheet_file  = file(params.samplesheet, checkIfExists: true)
    def git_commit  = resolveGitCommit(projectDir)

    // Fail-fast samplesheet header and duplicate-ID validation
    def sheet_lines = sheet_file.readLines().findAll { line -> line.trim() }
    if (sheet_lines.size() < 2) {
        error "Samplesheet '${params.samplesheet}' must contain a header and at least one sample row."
    }
    def header_cols = sheet_lines[0].split(',').collect { col -> col.trim() }
    if (header_cols != ['sampleID', 'read1', 'read2']) {
        error "Invalid samplesheet header '${sheet_lines[0]}'. Expected exact header: sampleID,read1,read2"
    }
    def seen_ids = [:]
    sheet_lines.drop(1).eachWithIndex { line, idx ->
        def cols = line.split(',', -1).collect { col -> col.trim() }
        if (cols.size() != 3 || !cols[0] || !cols[1] || !cols[2]) {
            error "Samplesheet row ${idx + 2} is malformed or has empty fields: '${line}'"
        }
        if (cols[0] == 'reference') {
            error "Samplesheet row ${idx + 2}: sampleID 'reference' is reserved."
        }
        if (seen_ids.containsKey(cols[0])) {
            error "Samplesheet row ${idx + 2}: duplicate sampleID '${cols[0]}'."
        }
        seen_ids[cols[0]] = true
    }

    def cauris_profiles = ['cauris', 'cauris_small', 'cauris_batch', 'cauris_all']

    log.info """
    =========================================
    FungiPhyloGen ${workflow.manifest.version}
    =========================================
    Project        : ${params.prjName}
    Git Commit     : ${git_commit}
    Profile        : ${workflow.profile}
    Samplesheet    : ${params.samplesheet} (${seen_ids.size()} samples)
    RefSeq         : ${refseq_file}
    GBK            : ${gbk_file}
    Ploidy         : ${params.ploidy}
    Filter Profile : ${params.filter_profile}
    Filter Logic   : ${active_filter}
    Run AMR Report : ${params.run_amr} (C. auris ref map: ${params.amr_cauris_ref_version})
    Run De Novo    : ${params.run_denovo} (SPAdes mode: ${params.spades_mode})
    Clade Controls : ${params.cauris_clade_controls ?: 'not provided (skipped)'}
    Results Dir    : ${params.resultsDir}
    Config         : ${workflow.configFiles}
    =========================================
    """.stripIndent()

    // 2. Build input read channel
    def ch_input_reads = channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: ',')
        .map { row ->
            def meta = [id: row.sampleID.trim()]
            def reads = [
                file(row.read1.trim(), checkIfExists: true),
                file(row.read2.trim(), checkIfExists: true)
            ]
            return tuple(meta, reads)
        }

    def ch_versions = channel.empty()

    // Optional FastQC custom lists ([] = Nextflow empty optional path)
    def ch_cont = channel.value(params.fastqc_contaminants ? file(params.fastqc_contaminants, checkIfExists: true) : [])
    def ch_adp  = channel.value(params.fastqc_adapters     ? file(params.fastqc_adapters, checkIfExists: true)     : [])

    // 3. Reference preparation
    GETREPEATS(refseq_file)
    REPEATSBED(GETREPEATS.out.coords_tsv)
    MASKREF(refseq_file, REPEATSBED.out.rpts_bed)
    def ch_ref_masked = MASKREF.out.masked_fa
    INDEXREF(ch_ref_masked)
    def ch_ref_index = INDEXREF.out.indx

    ch_versions = ch_versions
        .mix(GETREPEATS.out.versions)
        .mix(REPEATSBED.out.versions)
        .mix(MASKREF.out.versions)
        .mix(INDEXREF.out.versions)

    // 4. Conditional read trimming & QC
    def ch_reads_for_alignment
    if (params.skip_trimming) {
        log.info "Skipping read trimming (--skip_trimming true)."
        ch_reads_for_alignment = ch_input_reads
    } else {
        FASTQCRAW(ch_input_reads, ch_cont, ch_adp)
        MULTIQCRAW(FASTQCRAW.out.zip.collect(), "${params.prjName}_raw")

        trim(ch_input_reads)
        ch_reads_for_alignment = trim.out.rds

        FASTQCCLEAN(ch_reads_for_alignment, ch_cont, ch_adp)
        MULTIQCCLEAN(FASTQCCLEAN.out.zip.collect(), "${params.prjName}_clean")

        ch_versions = ch_versions
            .mix(FASTQCRAW.out.versions.first())
            .mix(MULTIQCRAW.out.versions)
            .mix(trim.out.versions.first())
            .mix(FASTQCCLEAN.out.versions.first())
            .mix(MULTIQCCLEAN.out.versions)
    }

    // 5. Alignment & coverage QC
    ALIGNBWAMEM(ch_ref_index, ch_reads_for_alignment)
    MARKDUPS(ALIGNBWAMEM.out.aln_bam)
    SORTMARKED(MARKDUPS.out.marked)
    SAMINDEX(SORTMARKED.out.sorted)

    def ch_indexed_bam = SORTMARKED.out.sorted.join(SAMINDEX.out.bai)
    BAM_COVERAGE_QC(ch_indexed_bam)
    AGGREGATE_COVERAGE_QC(BAM_COVERAGE_QC.out.qc.collect())

    ch_versions = ch_versions
        .mix(ALIGNBWAMEM.out.versions.first())
        .mix(MARKDUPS.out.versions.first())
        .mix(SORTMARKED.out.versions.first())
        .mix(SAMINDEX.out.versions.first())
        .mix(BAM_COVERAGE_QC.out.versions.first())

    // 6. Variant calling, filtering & canonical SNP alignment
    BCFTOOLS(
        ch_indexed_bam,
        ch_ref_masked,
        active_filter,
        file("${projectDir}/scripts/fpg_vcf_to_snp_alignment.py", checkIfExists: true),
        file("${projectDir}/VERSION", checkIfExists: true),
        git_commit
    )
    ch_versions = ch_versions.mix(BCFTOOLS.out.versions)

    // 7. Phylogeny
    WFIQTREE(BCFTOOLS.out.msa_snp)
    RUNRAPIDNJ(BCFTOOLS.out.msa_snp)
    ch_versions = ch_versions
        .mix(WFIQTREE.out.versions)
        .mix(RUNRAPIDNJ.out.versions)

    // 8. SNP annotation & species-agnostic targeted AMR reporting
    WFANNOTATESNP(BCFTOOLS.out.pass_vcf, refseq_file, gbk_file)
    ch_versions = ch_versions.mix(WFANNOTATESNP.out.versions)

    def ch_amr_mutations = channel.value([])
    def ch_amr_matrix    = channel.value([])
    def ch_amr_manifest  = channel.value([])
    if (params.run_amr) {
        def default_cauris_map = file(
            "${projectDir}/assets/amr/cauris_b8441_${params.amr_cauris_ref_version}_genes.tsv",
            checkIfExists: true
        )
        def resolved_amr_map = params.amr_gene_map
            ? file(params.amr_gene_map, checkIfExists: true)
            : (params.filter_profile in cauris_profiles ? default_cauris_map : null)
        def resolved_amr_list = params.amr_gene_list
            ? file(params.amr_gene_list, checkIfExists: true)
            : null
        def resolved_amr_cat = params.amr_catalogue
            ? file(params.amr_catalogue, checkIfExists: true)
            : null

        if (resolved_amr_map || resolved_amr_list) {
            TARGETED_AMR(
                WFANNOTATESNP.out.eff,
                file("${projectDir}/scripts/fpg_targeted_amr.py", checkIfExists: true),
                resolved_amr_map  ? channel.value(resolved_amr_map)  : channel.value([]),
                resolved_amr_list ? channel.value(resolved_amr_list) : channel.value([]),
                resolved_amr_cat  ? channel.value(resolved_amr_cat)  : channel.value([])
            )
            ch_amr_mutations = TARGETED_AMR.out.mutations
            ch_amr_matrix    = TARGETED_AMR.out.matrix
            ch_amr_manifest  = TARGETED_AMR.out.manifest
            ch_versions = ch_versions.mix(TARGETED_AMR.out.versions)
        } else {
            log.info "Skipping TARGETED_AMR for profile '${params.filter_profile}': pass --amr_gene_list <locus_tags.txt> and/or --amr_gene_map <genes.tsv> to enable species-specific AMR screening."
        }
    }

    // 9. Optional provisional C. auris clade assignment
    def ch_clades_tsv     = channel.value([])
    def ch_clade_manifest = channel.value([])
    if (params.filter_profile in cauris_profiles) {
        if (params.cauris_clade_controls) {
            CAURIS_CLADE_ASSIGN(
                BCFTOOLS.out.snp_distances,
                BCFTOOLS.out.snp_comparable_sites,
                BCFTOOLS.out.snp_manifest,
                file(params.cauris_clade_controls, checkIfExists: true),
                file("${projectDir}/scripts/fpg_cauris_clades.py", checkIfExists: true),
                params.filter_profile,
                active_filter
            )
            ch_clades_tsv     = CAURIS_CLADE_ASSIGN.out.tsv
            ch_clade_manifest = CAURIS_CLADE_ASSIGN.out.manifest
            ch_versions = ch_versions.mix(CAURIS_CLADE_ASSIGN.out.versions)
        } else {
            log.warn "Skipping CAURIS_CLADE_ASSIGN: --cauris_clade_controls not provided."
        }
    } else if (params.cauris_clade_controls) {
        log.warn "Ignoring --cauris_clade_controls because filter_profile '${params.filter_profile}' is not a C. auris profile."
    }

    // 10. Optional de novo genome assembly
    if (params.run_denovo) {
        DENOVO(ch_reads_for_alignment)
        ch_versions = ch_versions.mix(DENOVO.out.versions)
    }

    // 11. Aggregate complete tool versions & run provenance manifest
    COLLECT_VERSIONS(
        ch_versions.collect(),
        file("${projectDir}/scripts/fpg_collect_provenance.py", checkIfExists: true),
        file("${projectDir}/VERSION", checkIfExists: true),
        refseq_file,
        gbk_file,
        git_commit,
        active_filter
    )

    // 12. Self-contained HTML run summary report
    FINAL_REPORT(
        file("${projectDir}/scripts/fpg_generate_report.py", checkIfExists: true),
        AGGREGATE_COVERAGE_QC.out.summary,
        BCFTOOLS.out.snp_alignment_qc,
        BCFTOOLS.out.snp_distances,
        BCFTOOLS.out.snp_manifest,
        WFIQTREE.out.con_tre,
        COLLECT_VERSIONS.out.tsv,
        COLLECT_VERSIONS.out.json,
        ch_amr_mutations,
        ch_amr_matrix,
        ch_amr_manifest,
        ch_clades_tsv,
        ch_clade_manifest
    )
}
````

## File: modules/callVariants.nf
````
process CALLVARIANTS {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    tuple val(meta), path(bam), path(bai)
    path ref

    output:
    tuple val(meta), path("${meta.id}.raw.bcf"), emit: bcf
    tuple val(meta), path("${meta.id}.raw.bcf.csi"), emit: bcf_idx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools mpileup \\
        --threads ${task.cpus} \\
        -a AD,DP,SP,ADF,ADR \\
        -Q 30 \\
        -f "$ref" \\
        "$bam" \\
        -Ou | \\
    bcftools call \\
        --threads ${task.cpus} \\
        -a GQ \\
        --ploidy ${params.ploidy} \\
        -m \\
        -Ob \\
        -o "${meta.id}.raw.bcf"

    bcftools index --threads ${task.cpus} "${meta.id}.raw.bcf"

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process FILTERSAMPLE {
    tag "${meta.id}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    tuple val(meta), path(bcf), path(bcf_idx)

    output:
    path "${meta.id}.filtered.bcf", emit: smpl_filt
    path "${meta.id}.filtered.bcf.csi", emit: smpl_idx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools filter \\
        --threads ${task.cpus} \\
        -i 'TYPE="snp" && QUAL>=20 && INFO/DP>=5' \\
        -Ob \\
        -o "${meta.id}.filtered.bcf" \\
        "$bcf"

    bcftools index --threads ${task.cpus} "${meta.id}.filtered.bcf"

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process BCFMERGE {
    tag "merge"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path bcf
    path idx

    output:
    path "merged.bcf", emit: mge
    path "merged.bcf.csi", emit: mge_idx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools merge \\
        --threads ${task.cpus} \\
        -0 \\
        ${bcf} \\
        -Ob \\
        -o merged.bcf

    bcftools index --threads ${task.cpus} merged.bcf

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process REHEADERVCF {
    tag "reheader"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path bcf
    path idx

    output:
    path "reheadered.bcf", emit: reh_bcf
    path "reheadered.bcf.csi", emit: reh_idx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools query -l "${bcf}" \\
      | awk '{
          old=\$1
          n=\$1
          sub(/.*\\//, "", n)
          sub(/_sorted_marked\\.bam\$/, "", n)
          sub(/\\.bam\$/, "", n)
          sub(/\\.filtered\$/, "", n)
          print old "\\t" n
        }' > reheader.txt

    if [[ \$(cut -f2 reheader.txt | sort -u | wc -l) -ne \$(wc -l < reheader.txt) ]]; then
        echo "ERROR: Duplicate sample names detected after header normalization:" >&2
        cat reheader.txt >&2
        exit 1
    fi

    bcftools reheader \\
        -s reheader.txt \\
        -o reheadered.bcf \\
        "${bcf}"

    bcftools index --threads ${task.cpus} reheadered.bcf

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process BCFNORM {
    tag "normalize"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path bcf
    path idx
    path ref

    output:
    path "normalized.bcf", emit: bcf_norm
    path "normalized.bcf.csi", emit: idx_norm
    path "norm.log", emit: log_norm
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools norm \\
        -m -any \\
        --threads ${task.cpus} \\
        -f "$ref" \\
        "$bcf" \\
        -Ou \\
        2> norm.log \\
    | bcftools +fill-tags \\
        -Ob \\
        -o normalized.bcf \\
        -- \\
        -t AC,AN,AF

    bcftools index \\
        --threads ${task.cpus} \\
        normalized.bcf

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process SOFTFILTERVCF {
    tag "soft_filter"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path bcf
    path idx
    val active_filter

    output:
    path "soft_filtered.bcf", emit: bcf_filt
    path "soft_filtered.bcf.csi", emit: idx_filt
    path "versions.yml", emit: versions

    script:
    def escaped_filter = active_filter.replace("'", "'\"'\"'")
    def runtime_env    = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools filter \\
        --threads ${task.cpus} \\
        -s FAIL \\
        -e '${escaped_filter}' \\
        -Ob \\
        -o soft_filtered.bcf \\
        "$bcf"

    bcftools index \\
        --threads ${task.cpus} \\
        soft_filtered.bcf

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process FILTERVCF {
    tag "extract_pass"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path bcf
    path idx

    output:
    path "final.pass.bcf", emit: bcf_pass, optional: true
    path "final.pass.bcf.csi", emit: idx_pass, optional: true
    path "final.pass.vcf.gz", emit: vcf_pass, optional: true
    path "final.pass.vcf.gz.tbi", emit: tbi_pass, optional: true
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools view --threads ${task.cpus} -f 'PASS' -Ob -o tmp.pass.bcf "$bcf"

    N_VARIANTS=\$(bcftools view -H tmp.pass.bcf | wc -l)

    if [ "\$N_VARIANTS" -gt 0 ]; then
        mv tmp.pass.bcf final.pass.bcf
        bcftools index final.pass.bcf

        bcftools view -Oz -o final.pass.vcf.gz final.pass.bcf
        bcftools index -t final.pass.vcf.gz
    fi

    BCF_VER=\$( (bcftools --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bcftools: "\${BCF_VER}"
    END_VERSIONS
    """
}

process VCFSNPS2FASTA {
    tag "vcf_to_fasta"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path vcf
    path converter_script
    path version_file
    val git_commit

    output:
    path "fpg_snp_aln.fa", emit: snp_msa
    path "fpg_snp_sites.tsv", emit: sites
    path "fpg_snp_alignment_qc.tsv", emit: alignment_qc
    path "fpg_snp_distances.tsv", emit: distances
    path "fpg_snp_comparable_sites.tsv", emit: comparable_sites
    path "fpg_snp_manifest.json", emit: manifest
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 "$converter_script" \\
        --vcf "$vcf" \\
        --output-prefix fpg_snp \\
        --pipeline-version-file "$version_file" \\
        --git-commit "${git_commit}"

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    CONV_VER=\$(awk -F'"' '/^CONVERTER_VERSION/ {v=\$2} END {print (v ? v : "unknown")}' "$converter_script")
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_vcf_to_snp_alignment: "\${CONV_VER}"
    END_VERSIONS
    """
}

workflow BCFTOOLS {
    take:
    ch_bam_indexed
    ch_ref
    val_active_filter
    ch_converter_script
    ch_version_file
    val_git_commit

    main:
    CALLVARIANTS(ch_bam_indexed, ch_ref)
    FILTERSAMPLE(CALLVARIANTS.out.bcf.join(CALLVARIANTS.out.bcf_idx))

    smpl_filt_ch = FILTERSAMPLE.out.smpl_filt.collect()
    smpl_idx_ch  = FILTERSAMPLE.out.smpl_idx.collect()
    BCFMERGE(smpl_filt_ch, smpl_idx_ch)

    REHEADERVCF(BCFMERGE.out.mge, BCFMERGE.out.mge_idx)
    BCFNORM(REHEADERVCF.out.reh_bcf, REHEADERVCF.out.reh_idx, ch_ref)
    SOFTFILTERVCF(BCFNORM.out.bcf_norm, BCFNORM.out.idx_norm, val_active_filter)
    FILTERVCF(SOFTFILTERVCF.out.bcf_filt, SOFTFILTERVCF.out.idx_filt)
    VCFSNPS2FASTA(FILTERVCF.out.vcf_pass, ch_converter_script, ch_version_file, val_git_commit)

    ch_versions = channel.empty()
        .mix(CALLVARIANTS.out.versions.first())
        .mix(FILTERSAMPLE.out.versions.first())
        .mix(BCFMERGE.out.versions)
        .mix(REHEADERVCF.out.versions)
        .mix(BCFNORM.out.versions)
        .mix(SOFTFILTERVCF.out.versions)
        .mix(FILTERVCF.out.versions)
        .mix(VCFSNPS2FASTA.out.versions)

    emit:
    pass_vcf             = FILTERVCF.out.vcf_pass
    msa_snp              = VCFSNPS2FASTA.out.snp_msa
    snp_sites            = VCFSNPS2FASTA.out.sites
    snp_alignment_qc     = VCFSNPS2FASTA.out.alignment_qc
    snp_distances        = VCFSNPS2FASTA.out.distances
    snp_comparable_sites = VCFSNPS2FASTA.out.comparable_sites
    snp_manifest         = VCFSNPS2FASTA.out.manifest
    versions             = ch_versions
}
````

## File: FungiPhyloGen.config
````
// Backward-compatible configuration shim (auto-loaded config is now nextflow.config)
includeConfig 'nextflow.config'
````

## File: README.md
````markdown
# FungiPhyloGen 🧬🍄
[![DOI](https://zenodo.org/badge/547808488.svg)](https://doi.org/10.5281/zenodo.18097753)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A521.10.3-23aa62.svg?labelColor=000000)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

**FungiPhyloGen (FPG)** is a comprehensive, production-grade bioinformatics pipeline designed for genomic epidemiology and phylogenetic analysis of fungal pathogens. It is optimized for *Candida auris*, *Candida parapsilosis*, and *Cryptococcus* species.

Built on **Nextflow**, FPG leverages containerized **Conda** environments to ensure reproducibility and portability across different computing platforms (Local Laptop vs. HPC/Slurm).

## 🚀 Key Features

* **Scalable Parallelization (Scatter-Gather) Architecture:** Uses a scalable BCFtools-based variant calling workflow capable of handling 100+ samples efficiently.
* **Robust Quality Control:** Automated adapter trimming (TrimGalore) and quality assessment (FastQC, MultiQC).
* **Scientific Filtering:** Implements a **"Filter Profile"** strategy:
    * **Hard Filter:** Removes low-depth noise (`DP < 5`) per sample to optimize merging.
    * **Soft Filter:** Applies complex, organism-specific quality thresholds (e.g., `MQ`, `QUAL`, `FS`) via config profiles.
* **Phylogenetics:** Generates Maximum Likelihood trees (**IQ-TREE**) and Neighbor-Joining trees (**RapidNJ**) with bootstrap support.
* **Auditable SNP alignments:** Converts the final multi-sample PASS VCF directly into a canonical SNP alignment, retained-site manifest, alignment QC report, pairwise SNP-distance matrix, and pairwise comparable-site matrix. The converter does not apply additional biological filtering.
* **Resistance Profiling:** Automated annotation of resistance mutations in key genes (*ERG11*, *FKS1*, *FUR1*) using **SnpEff**.

## 🛠️ Installation

### 1. Prerequisites
Ensure you have the following installed on your system:
* [Conda](https://docs.conda.io/en/latest/) (or Mamba/Micromamba for speed)
* [Git](https://git-scm.com/)
* [Nextflow](https://www.nextflow.io/) and a Java runtime compatible with the installed Nextflow version

### 2. Clone the repository

For a reproducible installation, clone the release tag. The example uses `v1.2.1` and keeps the checkout directory named `FungiPhyloGen`.

```bash
mkdir -p "$HOME/github" &&
cd "$HOME/github" &&
git clone --branch v1.2.1 https://github.com/stanikae/FungiPhyloGen.git FungiPhyloGen &&
cd FungiPhyloGen
```

If `FungiPhyloGen` already exists, use a different parent directory or verify the existing checkout before reusing it. Do not overwrite an existing installation.

### 3. Setup Environments
FPG uses modular environments. To streamline installation, automated setup scripts are provided for both Linux and macOS. These scripts will automatically build all required Conda environments.

(Note: Environments should ideally be created in a central location for HPC usage, and that path must be referenced in `FungiPhyloGen.config`).

For Linux Users:
```bash
# Run the standard automated setup script
./setup_envs.sh
```

For macOS Users (Apple Silicon & Intel):
Because specialized bioinformatics tools require Intel-compiled packages, macOS users must use the OSX-specific script, which automatically handles architecture emulation.

```bash
# Make the script executable
chmod +x setup_envs_osx.sh

# Run the OSX automated setup script
./setup_envs_osx.sh
```

## ⚙️ Configuration

After cloning, open **`FungiPhyloGen.config`** and update the settings for the system that will execute the workflow. You can edit this file or make a site-specific copy. Set `CONFIG` in the launch template to the file you actually edited. Keep the config filename as supplied; pass it explicitly with `-c "$CONFIG"`.

### 1. Conda paths, tool paths, and Slurm queue

Run `conda env list` to locate the installed `fpg*` environments. Use the **absolute path to the parent directory** containing those environments, not the path to one individual environment.

- **Local (`standard`):** Set `condaCacheDir` in the top-level `params` block. The `standard` profile uses that path through `params.cacheDir`.
- **Cluster (`slurm`):** In `profiles { slurm { ... } }`, change **both** `process.queue` to your cluster's Slurm partition and `params.condaCacheDir` to the environment directory visible to compute nodes. The Slurm Conda path overrides the top-level setting. Keep `params.cacheDir = params.condaCacheDir`.

Edit these lines inside the **existing** `slurm` profile; do not replace the rest of the block:

```groovy
process.queue        = 'your_slurm_partition'
params.condaCacheDir = '/absolute/path/to/conda/envs'
params.cacheDir      = params.condaCacheDir
```

Verify that `PICARD` points to the installed Picard JAR and that `FASTQC_CONF`, `FASTQC_CONTAMINANTS`, and `FASTQC_ADAPTERS` resolve to the installed FastQC configuration directory and files. If the derived paths differ from the installation, update them in the settings used by the selected execution profile. For Slurm runs, the checkout, config, FASTQs, reference files, environments, and work and results directories must be accessible to the compute nodes. Start the Nextflow driver from a location permitted by your cluster.

### 2. Haploid population-SNP filter profiles

FungiPhyloGen applies species-appropriate population-SNP filters to the normalized multi-sample BCF. Select a profile at runtime with:

```bash
--filter_profile <profile>
```

| Profile | Population AF threshold | Description |
|---|---:|---|
| `general` | ≥ 0.25 | Default population-level haploid SNP profile |
| `cauris` | ≥ 0.25 | Canonical *Candida auris* population-SNP profile |
| `cauris_small` | ≥ 0.25 | Backward-compatible alias for `cauris` |
| `cauris_batch` | ≥ 0.25 | Backward-compatible alias for `cauris` |
| `wanomalus_small` | ≥ 0.75 | Conservative *Wickerhamomyces anomalus* population-SNP profile |
| `wanomalus_batch` | ≥ 0.85 | Ultra-high-purity *W. anomalus* population-SNP profile |
| `crypto` | AC ≥ 2 | Recurrent ALT alleles for conservative genomic epidemiology |
| `crypto_all` | None | Quality-filtered SNPs, including private variants, for exploratory phylogenetics |
| `crypto_common` | AF ≥ 0.25 | Analyses intentionally restricted to common ALT alleles |
| `cparapsilosis` | Species-specific | *Candida parapsilosis* profile using its dedicated depth-normalized expression |

For new *C. auris* analyses, use:

```bash
--filter_profile cauris
```

`cauris_small` and `cauris_batch` are backward-compatible aliases for `cauris`. All three profile names apply the same filtering expression.

#### Population-SNP criteria

The `general` and `cauris` profiles exclude a record when any of the following is true:

```text
TYPE!="snp"
MQ<40
QUAL<30
FS>60
MQSBZ<-2.0 or MQSBZ>2.0
INFO/AF<0.25
```

The *W. anomalus* profiles use the same core criteria with higher population allele-frequency thresholds:

```text
wanomalus_small: INFO/AF>=0.75
wanomalus_batch: INFO/AF>=0.85
```

These thresholds construct conservative, population-representative SNP sets. They are not intended for analyses that must retain rare, private, or low-frequency variants.

#### Population allele annotations

After normalization, FungiPhyloGen uses `bcftools +fill-tags` to materialize `INFO/AC`, `INFO/AN`, and `INFO/AF`. For haploid datasets, `AF = AC / AN`.

#### QUAL-by-depth change

FungiPhyloGen does not use merged-callset `QUAL/INFO/DP` as a filtering criterion. Samples are called independently and their BCF files are subsequently merged. The merged `QUAL` value is not recomputed as a joint-cohort confidence score, while `INFO/DP` increases with cohort depth; consequently, this ratio is cohort-depth dependent and is not equivalent to GATK QD.

FungiPhyloGen remains strictly BCFtools-based and uses explicit BCFtools annotations for site quality, mapping quality, strand bias, and population allele representation.

#### Missing-genotype filtering

The population-SNP profiles do not apply `F_MISSING`. The workflow uses `bcftools merge -0`, which can represent absent sample records as reference genotypes and therefore does not provide a reliable basis for cohort missingness filtering.

#### Upstream per-sample filtering

The preliminary per-sample filter is:

```text
TYPE="snp" && QUAL>=20 && INFO/DP>=5
```

This permissive filter is applied before merging. Final population-SNP selection is performed on the normalized multi-sample callset with the selected profile.

### Cryptococcus analysis profiles

Choose the profile by analysis purpose, not by cohort size. All three profiles apply the same SNP quality criteria: `MQ >= 40`, `QUAL >= 30`, `FS <= 60`, and `MQSBZ` between `-2` and `2` when present. `crypto` requires the same ALT allele in at least two called haploid isolates (`INFO/AC >= 2`). `crypto_all` does not apply an AC or AF threshold. `crypto_common` requires `INFO/AF >= 0.25` in the sampled cohort.

Select the mapping reference separately from the filter profile. Use a FASTA and matching GenBank annotation from the same assembly. The VNB and VNBII audits used H99 (VNI; not a VNB-matched reference). The VGIV audit used IND107 (*Cryptococcus tetragattii*, `GCF_000835755.1`). IND107 is not a universal reference for the *C. gattii* species complex.

For molecular-type investigations, compare query isolates with a labelled panel on a suitable shared reference coordinate system. Use phylogenetic placement and SNP distances together, and assess callable overlap before assigning a type. With sparse calls and `bcftools merge -0`, an absent record can be represented as REF; zero `N` bases does not establish callability. The current audits validate filter behaviour for the tested cohorts, not automated molecular-type assignment or transmission cutoffs. SNP distances from different filters or reference assemblies are not directly interchangeable. Use `--filter_profile crypto` for the recurrent rule previously tested under the interim `cneoformans` and `cgattii` keys.

The deprecated `cneoformans` key remains available for compatibility with the v1.2.0 `AF >= 0.25` behaviour. For new runs, use `crypto_common` to select that rule explicitly.

## 🏃 Usage

### 1. Check the workflow and runtime versions

Run from the environment where Nextflow is installed (for example, Conda `base`). Nextflow activates the task-specific environments during the run.

```bash
REPO="$HOME/github/FungiPhyloGen"
RELEASE="v1.2.1"
(
  set -e
  printf 'FungiPhyloGen version: %s\n' "$(cat "$REPO/VERSION")"
  CHECKOUT=$(git -C "$REPO" rev-parse HEAD)
  TAGGED=$(git -C "$REPO" rev-parse --verify "refs/tags/${RELEASE}^{commit}")
  printf 'Checkout commit: %s\nRelease commit:  %s\n' "$CHECKOUT" "$TAGGED"
  if [ "$(cat "$REPO/VERSION")" != "${RELEASE#v}" ] || [ "$CHECKOUT" != "$TAGGED" ]; then
    printf 'STOP: checkout does not match %s.\n' "$RELEASE" >&2
    exit 1
  fi
  git -C "$REPO" status --short
  nextflow -version
  java -version
  conda --version
)
```

`VERSION` reports the **FungiPhyloGen release**; `nextflow -version` reports the **Nextflow runtime**. The Git comparison verifies the committed revision, not local edits. Review the status output before launch. Local path edits in `FungiPhyloGen.config` are expected if you edited it directly; do not overlook changes to filter rules or workflow code.

### 2. Prepare the inputs

Create a run directory and a `samplesheet.csv` with one row per isolate, unique sample IDs, and absolute paths to both FASTQs. Use this exact header:

```csv
sampleID,read1,read2
Sample_A,/absolute/path/to/Sample_A_R1.fastq.gz,/absolute/path/to/Sample_A_R2.fastq.gz
Sample_B,/absolute/path/to/Sample_B_R1.fastq.gz,/absolute/path/to/Sample_B_R2.fastq.gz
```

Keep the reference FASTA and GenBank annotation from the **same assembly**. Set their paths explicitly in the launch command. The filter profile does not select a reference.

| Example analysis | Reference pair | `FILTER_PROFILE` |
|---|---|---|
| Known *C. auris* Clade I cohort | B8441 FASTA and its matching GenBank annotation | `cauris` |
| *Cryptococcus* VGIV cohort | IND107 FASTA and its matching GenBank annotation | `crypto` |

For other cohorts, choose the reference and filter independently. See [Cryptococcus analysis profiles](#cryptococcus-analysis-profiles) for reference scope and the `crypto_all` and `crypto_common` alternatives.

### 3. Launch on a local machine or Slurm

Edit the variables at the top, then paste the **entire block**, including the parentheses, into Bash or zsh. Use a separate run directory per dataset. For Slurm, complete the queue and Conda setup above before launching.

```bash
(
  set -e
  set -o pipefail

  REPO="$HOME/github/FungiPhyloGen"
  RUN="/absolute/path/to/run"
  CONFIG="$REPO/FungiPhyloGen.config"
  WORK="$RUN/work"
  OUT="$RUN/results"
  SHEET="$RUN/samplesheet.csv"
  REF="$RUN/ref/reference.fna"
  GBK="$RUN/ref/genomic.gbff"

  EXEC_PROFILE="slurm"
  FILTER_PROFILE="cauris"
  PROJECT_NAME="FPG_Run01"
  RUN_MODE="fresh"
  RESUME_SESSION=""

  command -v nextflow >/dev/null 2>&1 || {
    printf 'STOP: Nextflow is not available in this shell.\n' >&2
    exit 1
  }

  for FILE in "$REPO/main_fpg.nf" "$REPO/VERSION" "$CONFIG" "$SHEET" "$REF" "$GBK"; do
    if [ ! -s "$FILE" ]; then
      printf 'STOP: missing or empty file: %s\n' "$FILE" >&2
      exit 1
    fi
  done

  case "$EXEC_PROFILE" in
    standard|slurm) ;;
    *) printf 'STOP: choose standard or slurm.\n' >&2; exit 1 ;;
  esac

  RESUME_ARGS=()
  case "$RUN_MODE" in
    fresh) ;;
    resume)
      if [ ! -d "$RUN/.nextflow/cache" ] || [ ! -d "$WORK" ]; then
        printf 'STOP: resume requires the original Nextflow cache and work directory.\n' >&2
        exit 1
      fi
      RESUME_ARGS=(-resume)
      if [ -n "$RESUME_SESSION" ]; then
        RESUME_ARGS+=("$RESUME_SESSION")
      fi
      ;;
    *) printf 'STOP: RUN_MODE must be fresh or resume.\n' >&2; exit 1 ;;
  esac

  if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    printf 'STOP: choose a new results directory: %s\n' "$OUT" >&2
    exit 1
  fi

  cd "$RUN"
  CHECK=$(mktemp -d "$RUN/run-logs.XXXXXX")
  printf 'FungiPhyloGen: %s\nLogs: %s\nResults: %s\n' \
    "$(cat "$REPO/VERSION")" "$CHECK" "$OUT"

  NXF_SYNTAX_PARSER=v1 nextflow run "$REPO/main_fpg.nf" \
    -c "$CONFIG" \
    -profile "$EXEC_PROFILE" \
    "${RESUME_ARGS[@]}" \
    -work-dir "$WORK" \
    --inputDir "$RUN" \
    --resultsDir "$OUT" \
    --samplesheet "$SHEET" \
    --refseq "$REF" \
    --gbk "$GBK" \
    --filter_profile "$FILTER_PROFILE" \
    --prjName "$PROJECT_NAME" \
    -with-trace "$CHECK/trace.txt" \
    -with-report "$CHECK/report.html" \
    2>&1 | tee "$CHECK/run.log"
)
```

| Setting | What to use |
|---|---|
| `EXEC_PROFILE` | `standard` for local execution or `slurm` for a configured cluster. This determines where tasks run. |
| `FILTER_PROFILE` | Selects the SNP-filtering rule, independently of the execution profile and reference. |
| `RUN_MODE` | `fresh` for a new run. For `resume`, reuse the original launch directory, work directory, and input paths. Keep the original settings unless intentionally changing them. |
| `RESUME_SESSION` | Leave empty to resume the last run. If the launch directory contains multiple runs, use `nextflow log` from that directory to identify the session to resume and set its ID here. |
| `OUT` | A new published-results directory for this attempt. For a resume, change it to a new name, such as `$RUN/results-resumed`. |
| `CHECK` | Created automatically. It stores `run.log`, `trace.txt`, and `report.html` separately from published results and the work cache. |

### 4. Monitor and verify the run

At startup, confirm that the banner shows the expected **FASTA, GenBank annotation, filter profile, and exclusion expression**. In a separate terminal, use the directory printed under `Logs:`:

```bash
tail -f "/path/printed/under/Logs/run.log"
```

`Ctrl+C` in the monitoring terminal stops `tail`, not Nextflow. If the workflow fails, check `run.log` and the driver log (`.nextflow.log` in the launch directory). `tee` copies output to the terminal and log; `pipefail` preserves a failing Nextflow exit status. When pasting into an interactive shell, the surrounding parentheses keep `set -e` scoped to the launch block. A GNU Screen window started directly with a script can close when that script exits, so open an interactive Screen shell first if you want to retain the prompt after the run.

Check the trace for completed tasks and, on resumed runs, for tasks marked `CACHED`. Resume does not guarantee that all tasks will be reused. After completion, review the final PASS VCF and the alignment QC and distance outputs described below. Keep the work directory while you still need to resume or access published symlinks.

## 📂 Outputs
Results are saved in the `results/` folder (or directory specified by `--resultsDir`).

| Directory | Key File | Description |
| :--- | :--- | :--- |
| `trimmed/` | `*.fq.gz` | Cleaned FASTQ files. |
| `variants/` | `final_vcf/final.pass.vcf.gz` | **The Final Output.** High-quality SNPs only. |
| `snpeff_annotation/` | `snpeff_ann.vcf` | VCF annotated with gene changes (Synonymous/Missense). |
| `variants/msa/` | `fpg_snp_aln.fa` | Canonical SNP-only alignment used by IQ-TREE, RapidNJ, and SNP-distance analysis. |
| `variants/msa/` | `fpg_snp_sites.tsv` | Alignment-column provenance, genomic coordinates, reconstructed alternate alleles, source-record counts, and ambiguity counts. |
| `variants/msa/` | `fpg_snp_alignment_qc.tsv` | Alignment dimensions, source-record totals, reconstructed split positions, and per-taxon ambiguous-base counts. |
| `variants/msa/` | `fpg_snp_distances.tsv` | Raw pairwise SNP-difference matrix. |
| `variants/msa/` | `fpg_snp_comparable_sites.tsv` | Pairwise number of comparable A/C/G/T alignment sites used to interpret each SNP distance. |
| `iqtree_phylogeny/` | `*.treefile` | Maximum Likelihood tree (Newick format). |
| `snp_distances/snpdists/` | `FungiPhylogen.snpdist.csv` | Pairwise SNP count matrix. |
| `multiqc/` | `multiqc_report.html` | Aggregate quality report. |

## SNP alignment and distance construction

FungiPhyloGen constructs its canonical downstream SNP alignment directly from `final.pass.vcf.gz`. All biological variant-quality filtering is completed upstream by the `bcftools` processes and the selected filter profile. The alignment converter does not reapply `QUAL`, `MQ`, `FS`, `MQSBZ`, depth, allele-count, allele-frequency, or missingness thresholds.

The converter reconstructs normalized split multiallelic records into one biological genomic position, preserves explicit missing haploid genotypes as `N`, rejects non-haploid or contradictory genotype states, and records every retained column in `fpg_snp_sites.tsv`. Pairwise distances exclude comparisons involving `N`; `fpg_snp_comparable_sites.tsv` reports the denominator for every sample pair.

The same canonical `fpg_snp_aln.fa` is supplied to IQ-TREE and RapidNJ. The generated `fpg_snp_distances.tsv` matrix is validated against `snp-dists` semantics.



## 🔬 Downstream Analysis: Targeted Mutation Report (*C. auris*)

FungiPhyloGen includes helper scripts to perform targeted analysis of drug resistance genes (e.g., *ERG11*, *FKS1*). This workflow extracts missense variants from specific genes and generates a publication-ready CSV summary.

### 📋 Phase 1: Reference Data (Gene Map)

The analysis relies on a specific set of *Candida auris* Locus Tags. Create a file named `genelist.txt` containing the Locus Tags for the genes you wish to screen.

**Reference Gene Map (Clade I - B8441 Reference):**

| Gene Name | Locus Tag | Function / Description |
| :--- | :--- | :--- |
| **ERG11** | `B9J08_03698` | Azole resistance target (Lanosterol 14-alpha-demethylase) |
| **FKS1** | `B9J08_02922` | Echinocandin resistance target (1,3-beta-glucan synthase) |
| **FUR1** | `B9J08_01933` | Flucytosine resistance (Uracil phosphoribosyltransferase) |
| **TAC1b** | `B9J08_04780` | Transcription factor (Azole resistance) |
| **MRR1** | `B9J08_01918` | Transcription factor (Multi-drug resistance) |
| **CDR1** | `B9J08_02123` | ABC Transporter (Azole efflux pump) |
| **ERG3** | `B9J08_01595` | C-5 sterol desaturase |
| **MEC3** | `B9J08_00960` | DNA damage checkpoint protein |
| **PEA2** | `B9J08_03606` | Cell polarization protein |
| **FLO8** | `B9J08_02359` | Transcription factor (Filamentation) |
| **CIS2** | `B9J08_01093` | Gamma-glutamylcysteine synthetase |
| **rpsU** | `B9J08_05449` | Ribosomal protein S21 (Control/Housekeeping) |

### 🛠️ Phase 2: Execution

This process uses two scripts located in the `scripts/` directory:
1. `fpg_targeted_gene_mutations.sh`: Filters the Annotated VCF for missense variants in your target list.
2. `clean_report_v2.py`: Formats the output into a readable CSV, mapping Locus Tags to Gene Names.

#### Step 1: Create your Gene List
Create a plain text file listing the Locus Tags you want to check (one per line).

```bash
# Example: Create genelist.txt for ERG11, FKS1, rpsU etc - you can use the locus tags from the table above
nano genelist.txt
```

#### Step 2: Run the Extraction Script
This step requires the `fpgCallVariants` environment (or any environment with SnpSift and BCFtools).

```bash
# 1. Start an interactive session (if on HPC)
srun -J SNPann --pty bash
```

```bash
# 2. Activate the environment
conda activate fpgCallVariants
```

```bash
# 3. Run the extraction script
# Usage: bash fpg_targeted_gene_mutations.sh <Input_Ann_VCF> <Gene_List> <Output_VCF> <Output_Raw_CSV>
bash ~/github/FungiPhyloGen/scripts/fpg_targeted_gene_mutations.sh \
    results/snpeff_annotation/snpeff_ann.vcf \
    genelist.txt \
    results/targeted_output.vcf \
    results/targeted_raw.csv
```

#### Step 3: Generate Final Clean Report
Run the Python script to map the tags to gene names and produce the final summary.

```bash

conda activate fpgCallVariants

# Usage: python clean_report_v2.py <Input_Raw_CSV> > <Final_Report.csv>
python ~/github/FungiPhyloGen/scripts/clean_report_v2.py \
    results/targeted_raw.csv > results/resistance_report_final.csv
```


## 🆘 Troubleshooting

**1. Invalid filter profile**

Use a key from `params.filters` in `FungiPhyloGen.config`, such as `cauris` or `crypto`. The filter profile is separate from the `standard` or `slurm` execution profile.

**2. A file argument is null or an input cannot be found**

Check the CSV header (`sampleID,read1,read2`), remove empty rows, and confirm the FASTQs and reference pair are readable. For Slurm, verify the paths are visible to compute nodes, not just the login node.

**3. Picard JAR or FastQC support files cannot be found**

Check `PICARD` and the `FASTQC_*` settings in the selected execution profile. For Slurm, confirm that `params.condaCacheDir` points to the correct environment directory and that the derived file paths match the installation.

**4. Configuration did not load or Slurm jobs fail to submit**

Pass the edited `FungiPhyloGen.config` (or its site-specific copy) with `-c "$CONFIG"`. Verify the config path in the startup banner. For Slurm, check that `process.queue` names a partition you can submit to and review the driver log for the scheduler error.

## 👥 Credits & Citations

<img src="https://github.com/Terra-Informatix-Pty-Ltd/Intro-To-Linux/blob/main/Wits-Mycology-Logo_Screenshot%202025-08-10%20115556.png?raw=true" align="right" width="150">
<img src="https://github.com/Terra-Informatix-Pty-Ltd/Intro-To-Linux/blob/main/BioInfoX-log.png?raw=true" align="right" width="150">

**FungiPhyloGen** was developed by [**Stanford Kwenda**](https://www.linkedin.com/in/stanford-kwenda-7bb87530/)

### How to Cite
If you use this pipeline in your research, please cite this repository:
> Kwenda, S., Mwamba, T. M., Naicker, S., Maphanga, T. G., Nzimande, S. P., Jallow, S., & Govender, N. P. (2026). FungiPhyloGen: A Nextflow pipeline for fungal genomic epidemiology (v1.1.0). Zenodo. https://doi.org/10.5281/zenodo.18121445

### Software References
This pipeline leverages the following excellent open-source tools. If you use FungiPhyloGen, please ensure you also cite the underlying tools in your methods section:

* **Nextflow:** Di Tommaso, P., et al. (2017). Nextflow enables reproducible computational workflows. *Nature Biotechnology*.
* **FastQC:** Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data.
* **Trim Galore:** Krueger, F. (2015). Trim Galore.
* **BWA:** Li, H., & Durbin, R. (2009). Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics*.
* **SAMtools & BCFtools:** Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*.
* **SnpEff:** Cingolani, P., et al. (2012). A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly*.
* **snp-dists:** Seemann, T. (2020). snp-dists: Pairwise SNP distance matrix from a FASTA sequence alignment.
* **IQ-TREE:** Minh, B. Q., et al. (2020). IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. *Molecular Biology and Evolution*.
* **RapidNJ:** Simonsen, M., et al. (2011). Rapid neighbour-joining. *WABI*.
* **MultiQC:** Ewels, P., et al. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*.

## 💰 Funding

This work was supported by **[]** under grant number **[]**.

* **Principal Investigator:** [Professor Nelesh Govender](https://www.wits.ac.za/people/academic-a-z-listing/g/neleshgovenderwitsacza/)
````
