#!/usr/bin/env bash
# Prepares chr20 of the GATK b37 known-sites VCFs (dbSNP 138, Mills and 1000G gold-standard indels).
# Run inside the vcbench conda environment. Writes to $HOME/vc_data/known_sites/ (or $VC_DATA/known_sites/).
# Contig names are "20" (b37). dbSNP (1.5 GB) is sliced remotely through its .tbi. The Mills file is
# small (20 MB) and its #CHROM line ends with a stray tab that bcftools rejects over HTTPS, so it is
# downloaded whole and the tab is removed while filtering to chr20.
set -euo pipefail
B=https://storage.googleapis.com/gcp-public-data--broad-references/hg19/v0
K="${VC_DATA:-$HOME/vc_data}/known_sites"; mkdir -p "$K"; cd "$K"
[ -s dbsnp_138.b37.chr20.vcf.gz.tbi ] || {
  bcftools view -r 20 -Oz -o dbsnp_138.b37.chr20.vcf.gz "$B/dbsnp_138.b37.vcf.gz"
  bcftools index -t dbsnp_138.b37.chr20.vcf.gz
}
M=Mills_and_1000G_gold_standard.indels.b37
[ -s $M.chr20.vcf.gz.tbi ] || {
  curl -sf -o $M.full.vcf.gz "$B/$M.vcf.gz"
  gzip -dc $M.full.vcf.gz | sed '/^#CHROM/s/\t$//' | awk '/^#/ || $1=="20"' | bcftools view -Oz -o $M.chr20.vcf.gz
  bcftools index -t $M.chr20.vcf.gz
  rm -f $M.full.vcf.gz
}
for f in dbsnp_138.b37 $M; do
  echo "$f: $(bcftools view -H $f.chr20.vcf.gz | wc -l) records, $(du -h $f.chr20.vcf.gz | cut -f1)"
done
rm -f ./*.vcf.gz.tbi.tmp_* ./dbsnp_138.b37.vcf.gz.tbi ./Mills_and_1000G_gold_standard.indels.b37.vcf.gz.tbi
sha256sum *.chr20.vcf.gz > sha256.txt
