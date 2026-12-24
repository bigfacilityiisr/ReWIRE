#!/bin/bash
set -euo pipefail

echo "======================================"
echo "       ReWIRE Repository Tests"
echo "======================================"

CONFIGS=(
    "config/config_ginger.yaml"
    "config/config_arabidopsis.yaml"
)

# Check required repository files
echo ""
echo "[1/3] Checking repository files..."

REQUIRED_FILES=(
    "Snakefile"
    "Dockerfile"
    "config/config.yaml"
    "workflow/rules/integration.smk"
    "workflow/rules/target_rewiring.smk"
)

for file in "${REQUIRED_FILES[@]}"; do
    if [[ ! -f "$file" ]]; then
        echo "FAIL: Missing $file"
        exit 1
    fi
    echo "PASS: $file"
done

# Check configuration files and parse the workflow
echo ""
echo "[2/3] Checking workflow and configurations..."

for config in "${CONFIGS[@]}"; do

    echo "--------------------------------------"
    echo "Testing: $config"

    if [[ ! -f "$config" ]]; then
        echo "FAIL: Configuration file not found"
        exit 1
    fi

    snakemake \
        --snakefile Snakefile \
        --configfile "$config" \
        --list-rules > /dev/null

    echo "PASS: Workflow parsed with $config"
done

# Check Python scripts for syntax errors
echo ""
echo "[3/3] Checking Python script syntax..."

find workflow/scripts Pipeline1_SNP_calling Pipeline2_miRNA_discovery \
    -type f -name "*.py" -print0 |
while IFS= read -r -d '' script; do
    python -m py_compile "$script"
    echo "PASS: $script"
done

echo ""
echo "======================================"
echo "All repository checks passed."
echo "Note: These checks do not validate"
echo "full biological workflow execution."
echo "======================================"
