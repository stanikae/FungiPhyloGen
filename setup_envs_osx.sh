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
