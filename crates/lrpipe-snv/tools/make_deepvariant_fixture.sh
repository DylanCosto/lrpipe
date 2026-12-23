#!/usr/bin/env bash
# Stores DeepVariant 1.10.0's own calls of ci/fixture's reads in ci/fixture/deepvariant.bed, its VCF
# and gVCF without their headers, for crates/lrpipe-snv/tests/deepvariant.rs. The model is the one
# for PacBio reads though the reads are ONT's: the calls only serve to be compared with.
#
# usage: make_deepvariant_fixture.sh COMMAND...
#   COMMAND runs the command that follows it in DeepVariant's image, where this directory has the
#   same path and there is no GPU, whose sums round differently:
#   docker run --rm -v "$PWD:$PWD" -e CUDA_VISIBLE_DEVICES=-1 google/deepvariant:1.10.0
set -euo pipefail
FIXTURE=$(cd "$(dirname "$0")/../ci/fixture" && pwd)
WORK=$FIXTURE/work
mkdir "$WORK"
"$@" /opt/deepvariant/bin/run_deepvariant --model_type=PACBIO --num_shards=1 \
  --ref="$FIXTURE/chr20_window.fa.gz" --reads="$FIXTURE/ont.bam" --regions="$FIXTURE/deepvariant.bed" \
  --output_vcf="$WORK/calls.vcf.gz" --output_gvcf="$WORK/calls.gvcf.gz" \
  --intermediate_results_dir="$WORK/steps" > "$WORK/log" 2>&1 || { tail -40 "$WORK/log"; exit 1; }
for kind in vcf gvcf; do
  gzip -dc "$WORK/calls.$kind.gz" | grep -v '^#' | gzip -9n > "$FIXTURE/expected/deepvariant.$kind.gz"
done
rm -r "$WORK"
