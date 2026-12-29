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
