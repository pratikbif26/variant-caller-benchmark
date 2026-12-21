#!/usr/bin/env bash
# Prepares GATK dictionary and the 4-lane chr20 FASTQs + samplesheet.csv (HG001).
# Run after bin/download_data.sh, inside the vcbench conda environment.
set -euo pipefail
D="${VC_DATA:-$HOME/vc_data}"; F="$D/fastq"
B=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome

[ -f "$D/reference/chr20.dict" ] || conda run -n gatk423 gatk CreateSequenceDictionary -R "$D/reference/chr20.fa"

cd "$F"
echo "sample,lane,library,r1,r2,truth,truth_bed,cds_bed" > samplesheet.csv
for L in NIST7035_H7AP8ADXX_TAAGGCGA_1 NIST7035_H7AP8ADXX_TAAGGCGA_2 \
         NIST7086_H7AP8ADXX_CGTACTAG_1 NIST7086_H7AP8ADXX_CGTACTAG_2; do
  lib=${L%%_*}; num=${L##*_}
  if [ ! -s "lane_${L}_R2.fq.gz" ]; then
    samtools view -b -o lane_$L.bam "$B/project.NIST_${L}_NA12878.bwa.markDuplicates.bam" chr20
    [ "$(samtools view -c lane_$L.bam)" -gt 0 ] || { echo "ERROR: no reads for $L"; exit 1; }
    samtools sort -n -o lane_$L.nsort.bam lane_$L.bam
    samtools fastq -n -F 0x900 -1 lane_${L}_R1.fq.gz -2 lane_${L}_R2.fq.gz -0 /dev/null -s /dev/null lane_$L.nsort.bam
  fi
  echo "HG001,${lib}_L${num},${lib},$F/lane_${L}_R1.fq.gz,$F/lane_${L}_R2.fq.gz,$D/truth/truth.chr20.vcf.gz,$D/truth/truth.chr20.bed,$D/truth/cds150.chr20.bed" >> samplesheet.csv
done
echo "Done: $F/samplesheet.csv"
