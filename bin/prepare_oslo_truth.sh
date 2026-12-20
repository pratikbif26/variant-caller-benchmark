#!/usr/bin/env bash
# Prepares chr20 GIAB v4.2.1 (GRCh37) truth VCFs and confident-region BEDs for HG002-HG005.
# Run inside the vcbench conda environment. Writes to $HOME/vc_data/truth/ (or $VC_DATA/truth/).
# The VCF is sliced remotely through its .tbi. HG002-HG004 have no plain benchmark.bed in
# GRCh37 v4.2.1, so their _benchmark_noinconsistent.bed is used (it also excludes regions with
# Mendelian inconsistencies, so its scope differs from HG001/HG005). HG005 uses benchmark.bed.
set -euo pipefail
R=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release
T="${VC_DATA:-$HOME/vc_data}/truth"; mkdir -p "$T"; cd "$T"
for x in AshkenazimTrio/HG002_NA24385_son AshkenazimTrio/HG003_NA24149_father \
         AshkenazimTrio/HG004_NA24143_mother ChineseTrio/HG005_NA24631_son; do
  S=$(basename "$x" | cut -d_ -f1)
  U=$R/$x/NISTv4.2.1/GRCh37/${S}_GRCh37_1_22_v4.2.1_benchmark
  B=$U.bed; [ "$S" = HG005 ] || B=${U}_noinconsistent.bed
  [ -s "$S.truth.chr20.vcf.gz.tbi" ] || {
    bcftools view -r 20 -Oz -o "$S.truth.chr20.vcf.gz" "$U.vcf.gz"
    bcftools index -t "$S.truth.chr20.vcf.gz"
  }
  [ -s "$S.truth.chr20.bed" ] || wget -qO- "$B" | awk '$1=="20"' > "$S.truth.chr20.bed"
  echo "$S: $(bcftools view -H "$S.truth.chr20.vcf.gz" | wc -l) truth records, $(wc -l < "$S.truth.chr20.bed") BED intervals"
done
