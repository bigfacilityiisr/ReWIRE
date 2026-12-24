#!/usr/bin/env bash

set -euo pipefail

IMAGE="rewire:1.0"
CONFIG="${1:-}"
CORES="${2:-4}"
MODE="${3:---dry-run}"

if [[ -z "$CONFIG" ]]; then
    echo "Usage:"
    echo "  ./run_rewire_docker.sh <config.yaml> [cores] [--dry-run|--run]"
    echo
    echo "Examples:"
    echo "  ./run_rewire_docker.sh config/config_ginger.yaml 4 --dry-run"
    echo "  ./run_rewire_docker.sh config/config_arabidopsis.yaml 4 --dry-run"
    echo "  ./run_rewire_docker.sh config/config_ginger.yaml 4 --run"
    exit 1
fi

if [[ ! -f "$CONFIG" ]]; then
    echo "ERROR: Configuration file not found: $CONFIG"
    exit 1
fi

if ! [[ "$CORES" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: Number of cores must be a positive integer."
    exit 1
fi

case "$MODE" in
    --dry-run)
        SNAKEMAKE_MODE="-n"
        echo "MODE: DRY RUN (no workflow jobs will execute)"
        ;;
    --run)
        SNAKEMAKE_MODE=""
        echo "MODE: ACTUAL WORKFLOW EXECUTION"
        ;;
    *)
        echo "ERROR: Use --dry-run or --run."
        exit 1
        ;;
esac

mkdir -p "$HOME/.cache/rewire-conda"

echo "Docker image: $IMAGE"
echo "Configuration: $CONFIG"
echo "CPU cores: $CORES"

docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$(pwd):/workspace" \
    -v "$HOME/.cache/rewire-conda:/opt/snakemake-conda" \
    -w /workspace \
    "$IMAGE" \
    snakemake \
        --software-deployment-method conda \
        --configfile "$CONFIG" \
        --cores "$CORES" \
        $SNAKEMAKE_MODE
