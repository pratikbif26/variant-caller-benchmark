#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

for f in results/summary.csv results_10x/summary.csv results/HG001.dup_metrics.txt; do
  [ -f "$f" ] || { echo "ERROR: missing $f"; exit 1; }
done
cp results_10x/summary.csv results/summary_min10x.csv

table() {
  echo "| Type | Truth | TP | FN | FP | Recall | Precision | F1 |"
  echo "|---|---|---|---|---|---|---|---|"
  awk -F, 'NR>1 {printf "| %s | %d | %d | %d | %d | %.3f | %.3f | %.3f |\n",$1,$3,$4,$5,$7,$11,$12,$14}' "$1"
}
dup=$(awk -F'\t' '/^LIBRARY/ {for(i=1;i<=NF;i++) if($i=="PERCENT_DUPLICATION") c=i; getline; printf "%.2f%%", 100*$c}' results/HG001.dup_metrics.txt)

cat > docs/methods.md <<'DOC'
# Methods
Paper: Barbitoff et al. 2022, doi:10.1186/s12864-022-08365-3

## Data
- Test reads: GIAB Garvan NIST7035 exome BAM, chr20 slice, converted to FASTQ (448,853 pairs)
- Reference: GRCh37 chr20 (contig "20")
- Truth: GIAB HG001 v4.2.1, GRCh37
- Regions: GENCODE v19 CDS +/- 150 bp
- URLs: bin/download_data.sh; checksums: docs/checksums.sha256

## Processes (inputs -> outputs)
- align (BWA-MEM 0.7.17): FASTQ + reference -> sorted BAM
- mark_duplicates (GATK 4.2.3): BAM -> deduplicated BAM, index, metrics
- call_variants (HaplotypeCaller, SNP/indel hard filters in modules/processes.nf): BAM -> VCF
- evaluate_happy (hap.py v0.3.12, vcfeval): VCF + truth + BEDs -> metrics
- summarize: PASS rows -> summary.csv

## Run
nextflow run . -profile docker
DOC

cat > docs/deviations.md <<'DOC'
# Deviations from the paper (test run)
- chr20 only, including a chr20-only alignment reference
- Test reads are not the paper's ERR1905890 (40% of read pairs)
- HG001 confident regions only, not the intersection of all 7 samples
- No exome capture kit BED
- No base quality score recalibration
- Results are not comparable with the paper
DOC

{
  echo "# Results: HG001 chr20 test run"
  echo
  echo "Duplication rate: $dup"
  echo
  echo "## Run 1: all coding regions +/- 150 bp"
  table results/summary.csv
  echo
  echo "## Run 2: coverage diagnostic, positions with >=10x depth only"
  echo "Not a benchmark result: regions were selected after seeing run 1."
  echo
  table results/summary_min10x.csv
  echo
  echo "## Depth at true SNP sites (manual check)"
  echo "- 1,894 sites; 12.7% with no reads; 49.8% under 10x"
  echo "- Interpretation: low coverage is the main cause of low recall in run 1"
  echo
  echo "## How run 2 was made"
  echo '```bash'
  echo 'samtools depth -a -b cds150.chr20.bed HG001.md.bam | awk '"'"'$3>=10 {print $1 "\t" $2-1 "\t" $2}'"'"' | bedtools merge -i - > cds150.min10x.chr20.bed'
  echo 'nextflow run . -profile docker -resume --cds <path to that BED> --outdir results_10x'
  echo '```'
} > docs/results.md
echo "Documentation written"
