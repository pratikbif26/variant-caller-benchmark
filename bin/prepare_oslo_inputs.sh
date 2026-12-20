#!/usr/bin/env bash
# Prepares chr20 FASTQs for one GIAB Oslo University Hospital exome sample (HG002-HG005).
# Usage: bash bin/prepare_oslo_inputs.sh HG002
# Run inside the vcbench conda environment. Writes to $HOME/vc_data/fastq/<sample>/ (or $VC_DATA/fastq/<sample>/ if VC_DATA is set).
# Contig naming: the BAMs use "20" (human_g1k_v37_decoy), same as chr20.fa and the truth sets,
# so no renaming is done; the script stops if the BAM has no contig "20".
set -euo pipefail
S=${1:?usage: prepare_oslo_inputs.sh HG002|HG003|HG004|HG005}
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data
case $S in
  HG002) P=AshkenazimTrio/HG002_NA24385_son;    N=HG002-EEogPU_v02-KIT-Av5_AGATGTAC ;;
  HG003) P=AshkenazimTrio/HG003_NA24149_father; N=HG003-EEogPU_v02-KIT-Av5_TCTTCACA ;;
  HG004) P=AshkenazimTrio/HG004_NA24143_mother; N=HG004-EEogPU_v02-KIT-Av5_CCGAAGTA ;;
  HG005) P=ChineseTrio/HG005_NA24631_son;       N=HG005-EEogPU_v02-KIT-Av5_CGCATACA ;;
  *) echo "ERROR: unknown sample $S"; exit 1 ;;
esac
URL=$G/$P/OsloUniversityHospital_Exome/151002_7001448_0359_AC7F6GANXX_Sample_${N}_L008.posiSrt.markDup.bam

F="${VC_DATA:-$HOME/vc_data}/fastq/$S"; mkdir -p "$F"; cd "$F"

samtools view -H "$URL" | grep -q $'^@SQ\tSN:20\t' || { echo "ERROR: no contig 20 in BAM"; exit 1; }
[ -s "${S}_R2.fq.gz" ] || {
  samtools view -b -o $S.chr20.bam "$URL" 20
  [ "$(samtools view -c $S.chr20.bam)" -gt 0 ] || { echo "ERROR: no reads for $S"; exit 1; }
  samtools collate -u -O $S.chr20.bam $S.collate \
    | samtools fastq -n -F 0x900 -1 ${S}_R1.fq.gz -2 ${S}_R2.fq.gz -0 /dev/null -s ${S}_singletons.fq.gz - \
    2> $S.fastq.log
}
# Duplicates are kept (the pipeline marks them). Singletons = reads whose mate is not on chr20.
echo "$S slice: $(du -h $S.chr20.bam | cut -f1), samtools fastq: $(grep -E 'discarded|processed' $S.fastq.log | tr '\n' ' ')"
T="${VC_DATA:-$HOME/vc_data}/truth"   # made by bin/prepare_oslo_truth.sh
echo "sample,lane,library,r1,r2,truth,truth_bed,cds_bed" > $S.samplesheet.csv
echo "$S,${S}_L008,${S}_Diag-excap51,$F/${S}_R1.fq.gz,$F/${S}_R2.fq.gz,$T/$S.truth.chr20.vcf.gz,$T/$S.truth.chr20.bed,$T/cds150.chr20.bed" >> $S.samplesheet.csv
echo "Done: $F"
