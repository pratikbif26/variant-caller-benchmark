#!/usr/bin/env bash
set -euo pipefail
d="$(dirname "$0")/data"
mkdir -p "$d"
touch "$d"/{sample_R1.fastq.gz,sample_R2.fastq.gz,ref.fa,ref.fa.fai,truth.vcf.gz,truth.bed,cds.bed,ref.dict,truth.vcf.gz.tbi}
