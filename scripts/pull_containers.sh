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
