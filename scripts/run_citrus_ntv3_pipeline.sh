#!/usr/bin/env bash
set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: bash scripts/run_citrus_ntv3_pipeline.sh config/paths.sh"
    exit 1
fi

source "$1"
mkdir -p "${OUTDIR}"

python scripts/01_check_citrus_fasta.py \
    --genome "${GENOME_FASTA}" \
    --out "${OUTDIR}/fasta_records.tsv"

python scripts/02_prepare_citrus_gwas_hapmap_for_ntv3.py \
    --gwas "${GWAS_FILE}" \
    --hapmap "${HAPMAP_FILE}" \
    --genome "${GENOME_FASTA}" \
    --out "${OUTDIR}/citrus_gwas_ntv3_input_with_hapmap.tsv"

python scripts/03_run_ntv3_citrus_variant_scoring.py \
    --input "${OUTDIR}/citrus_gwas_ntv3_input_with_hapmap.tsv" \
    --genome "${GENOME_FASTA}" \
    --out "${OUTDIR}/citrus_ntv3_variant_scores_flank2048.tsv" \
    --flank 2048

python scripts/04_summarize_ntv3_scores.py \
    --scores "${OUTDIR}/citrus_ntv3_variant_scores_flank2048.tsv" \
    --out-prefix "${OUTDIR}/citrus_ntv3_summary"
