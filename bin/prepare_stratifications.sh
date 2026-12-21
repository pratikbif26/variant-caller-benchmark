#!/usr/bin/env bash
# Downloads 8 GIAB v3.1 GRCh37 stratification BEDs (126 MB in total, one file at a time), checks each md5 against
# the release md5 list, and cuts them to chr20 (contig "20", header line removed) for hap.py --stratification.
# Writes to $HOME/vc_data/stratifications/ (or $VC_DATA/stratifications/); the TSV is chr20/stratification.tsv.
set -euo pipefail
R=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.1/GRCh37
D="${VC_DATA:-$HOME/vc_data}/stratifications"; mkdir -p "$D/chr20"; cd "$D"
curl -sf -o md5s.txt "$R/v3.1-genome-stratifications-GRCh37-md5s.txt"
: > chr20/stratification.tsv
while IFS=$'\t' read -r name path; do
  f=$(basename "$path")
  [ -s "$f" ] || curl -sf -o "$f" "$R/$path"
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$(grep " GRCh37/$path\$" md5s.txt | cut -d' ' -f1)" ] || { echo "ERROR: md5 mismatch $f"; exit 1; }
  gzip -dc "$f" | awk '$1=="20" && !/^#/' | cut -f1-3 > "chr20/${f%.bed.gz}.chr20.bed"
  printf '%s\t%s\n' "$name" "${f%.bed.gz}.chr20.bed" >> chr20/stratification.tsv
done <<'EOT'
AllHomopolymers	LowComplexity/GRCh37_AllHomopolymers_gt6bp_imperfectgt10bp_slop5.bed.gz
HomopolymerGT11	LowComplexity/GRCh37_SimpleRepeat_homopolymer_gt11_slop5.bed.gz
LowMappability	mappability/GRCh37_lowmappabilityall.bed.gz
GCextreme	GCcontent/GRCh37_gclt25orgt65_slop50.bed.gz
TandemRepeats	LowComplexity/GRCh37_allTandemRepeats.bed.gz
SegDups	SegmentalDuplications/GRCh37_segdups.bed.gz
AllDifficult	Union/GRCh37_alldifficultregions.bed.gz
NotInAllDifficult	Union/GRCh37_notinalldifficultregions.bed.gz
EOT
sort -o chr20/stratification.tsv chr20/stratification.tsv
sha256sum *.bed.gz > sha256.txt; (cd chr20 && sha256sum *.bed stratification.tsv > sha256.txt)
echo "Done: $D/chr20/stratification.tsv"
