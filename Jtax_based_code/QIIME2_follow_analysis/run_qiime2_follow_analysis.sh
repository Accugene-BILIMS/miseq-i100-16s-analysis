#!/usr/bin/env bash
set -euo pipefail

# Usage: bash run_qiime2_follow_analysis.sh V3V4 manifest.tsv greengenes-classifier.qza results/V3V4
# The manifest must contain the single-end FASTQ files after JTax joining and N/gap removal.
if [ "$#" -ne 4 ]; then
  echo "Usage: $0 <V3V4|V1V5|V1V6|V1V9> <manifest.tsv> <Greengenes-classifier.qza> <output-dir>" >&2
  exit 2
fi

region=$1
manifest=$2
classifier=$3
output_dir=$4

case "$region" in
  V3V4) trunc_len=425 ;;
  V1V5) trunc_len=840 ;;
  V1V6) trunc_len=882 ;;
  V1V9) trunc_len=734 ;;
  *) echo "Unknown region: $region" >&2; exit 2 ;;
esac

mkdir -p "$output_dir"

qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path "$manifest" \
  --input-format SingleEndFastqManifestPhred33V2 \
  --output-path "$output_dir/demux.qza"

qiime demux summarize \
  --i-data "$output_dir/demux.qza" \
  --o-visualization "$output_dir/demux.qzv"

qiime dada2 denoise-single \
  --i-demultiplexed-seqs "$output_dir/demux.qza" \
  --p-trunc-len "$trunc_len" \
  --o-representative-sequences "$output_dir/rep-seqs.qza" \
  --o-table "$output_dir/table.qza" \
  --o-denoising-stats "$output_dir/denoising-stats.qza"

qiime feature-classifier classify-sklearn \
  --i-classifier "$classifier" \
  --i-reads "$output_dir/rep-seqs.qza" \
  --o-classification "$output_dir/taxonomy.qza"
