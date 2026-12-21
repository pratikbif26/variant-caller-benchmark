#!/usr/bin/env bash
set -euo pipefail
d="$(cd "$(dirname "$0")" && pwd)/data"
mkdir -p "$d"
touch "$d"/{sample_R1.fastq.gz,sample_R2.fastq.gz,ref.fa,ref.fa.fai,ref.dict,truth.vcf.gz,truth.vcf.gz.tbi,truth.bed,cds.bed}
# two samples; S1 has two lanes, S2 one lane
{
  echo "sample,lane,library,r1,r2,truth,truth_bed,cds_bed"
  for row in S1,S1_L1,libA S1,S1_L2,libA S2,S2_L1,libB; do
    IFS=, read -r s l b <<< "$row"
    echo "$s,$l,$b,$d/sample_R1.fastq.gz,$d/sample_R2.fastq.gz,$d/truth.vcf.gz,$d/truth.bed,$d/cds.bed"
  done
} > "$d/samplesheet.csv"
# tiny stratification (empty files): checks that the optional --stratification input is staged
mkdir -p "$d/strat"
touch "$d/strat/a.bed"
printf 'StratA\ta.bed\n' > "$d/strat/stratification.tsv"
mkdir -p "$d/known_sites"
touch "$d"/known_sites/{k1.chr20.vcf.gz,k1.chr20.vcf.gz.tbi}
