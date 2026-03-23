#!/usr/bin/env bash
# Pipeline shell configuration (project-relative, no hard-coded absolute paths)
set -euo pipefail

# Compute project root (one level up from this script's folder)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

# Directories (relative to project root)
DEPS_DIR="${PROJECT_ROOT}/deps"
BIN_DIR="${DEPS_DIR}/bin"
REF_DIR="${DEPS_DIR}/references"

# Binaries and references (defaults can be overridden by env vars before sourcing)
export STAR_BIN="${STAR_BIN:-${BIN_DIR}/STAR/bin/Linux_x86_64_static/STAR}"
export GENOME_DIR="${GENOME_DIR:-${REF_DIR}/HUMAN_VIRAL_GENOME}"
export GTF_FILE="${GTF_FILE:-${REF_DIR}/GRCh38_VIRAL.gtf}"

# I/O locations
export OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/out_dir}"
export SAMPLES_FILE="${SAMPLES_FILE:-${PROJECT_ROOT}/pipeline/samples.txt}"
export LOG_DIR="${LOG_DIR:-${PROJECT_ROOT}/pipeline/logs}"
export TMP_DIR="${TMP_DIR:-${PROJECT_ROOT}/pipeline/tmp}"

# External tool binaries (allow override via env)
export ARCAS_BIN="${ARCAS_BIN:-arcasHLA}"

# SLURM / resource defaults
export THREADS="${THREADS:-16}"
export MEMORY="${MEMORY:-64GB}"
export TIME="${TIME:-12:00:00}"

# Ensure common dirs exist
mkdir -p "$OUT_DIR" "$LOG_DIR" "$TMP_DIR" "$DEPS_DIR" "$BIN_DIR" "$REF_DIR"
