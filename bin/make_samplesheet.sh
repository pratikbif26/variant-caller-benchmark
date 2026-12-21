#!/usr/bin/env bash
# Builds the 5-sample samplesheet (HG001 + HG002-HG005) from the data layout under VC_DATA.
# Run after bin/download_data.sh, bin/prepare_inputs.sh, bin/prepare_oslo_inputs.sh (each Oslo
# sample) and bin/prepare_oslo_truth.sh. Usage: bash bin/make_samplesheet.sh [out.csv]
set -euo pipefail
D="${VC_DATA:-$HOME/vc_data}"; OUT=${1:-$D/samplesheet_all.csv}
T=$D/truth; C=$T/cds150.chr20.bed
echo "sample,lane,library,r1,r2,truth,truth_bed,cds_bed" > "$OUT"
for L in NIST7035_H7AP8ADXX_TAAGGCGA_1 NIST7035_H7AP8ADXX_TAAGGCGA_2 \
         NIST7086_H7AP8ADXX_CGTACTAG_1 NIST7086_H7AP8ADXX_CGTACTAG_2; do
  lib=${L%%_*}; num=${L##*_}
  echo "HG001,${lib}_L${num},${lib},$D/fastq/lane_${L}_R1.fq.gz,$D/fastq/lane_${L}_R2.fq.gz,$T/truth.chr20.vcf.gz,$T/truth.chr20.bed,$C" >> "$OUT"
done
for s in HG002 HG003 HG004 HG005; do
  echo "$s,${s}_L008,${s}_Diag-excap51,$D/fastq/$s/${s}_R1.fq.gz,$D/fastq/$s/${s}_R2.fq.gz,$T/$s.truth.chr20.vcf.gz,$T/$s.truth.chr20.bed,$C" >> "$OUT"
done
# every listed file (and each truth .tbi) must exist
for f in $(tail -n +2 "$OUT" | cut -d, -f4-8 | tr ',' '\n' | sort -u); do
  [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }
  case $f in *.vcf.gz) [ -s "$f.tbi" ] || { echo "ERROR: missing $f.tbi"; exit 1; };; esac
done
echo "Done: $OUT"
