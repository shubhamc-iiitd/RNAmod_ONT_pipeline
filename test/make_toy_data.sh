#!/usr/bin/env bash
# Build the tiny synthetic dataset used by the test profile.
#
#   ./test/make_toy_data.sh
#   ./run.sh -profile test,conda -resume
#   PROFILE=test ./run.sh -stub-run
set -euo pipefail
cd "$(dirname "$0")/.."

python test/make_toy_data.py

mkdir -p assets/test/reads
for sample in control treated; do
    samtools sort -o "assets/test/reads/${sample}.bam" "assets/test/reads/${sample}.sam"
    samtools index "assets/test/reads/${sample}.bam"
    rm "assets/test/reads/${sample}.sam"
done

echo "Toy BAMs written to assets/test/reads/"
