#!/usr/bin/env bash
set -euo pipefail                 # stop at the first error
D="${VC_DATA:-$HOME/vc_data}"
mkdir -p "$D"/{reference,truth,fastq}

# 1. Reference: GRCh37 chromosome 20
cd "$D/reference"
wget -c https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.20.fa.gz
gunzip -c Homo_sapiens.GRCh37.dna.chromosome.20.fa.gz > chr20.fa
samtools faidx chr20.fa           # index for tools
bwa index chr20.fa                # index for the aligner

# 2. Truth set: GIAB HG001 v4.2.1, GRCh37
cd "$D/truth"
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh37
P=HG001_GRCh37_1_22_v4.2.1_benchmark
wget -c $G/$P.vcf.gz $G/$P.vcf.gz.tbi $G/$P.bed
bcftools view -r 20 -Oz -o truth.chr20.vcf.gz $P.vcf.gz
bcftools index -t truth.chr20.vcf.gz
awk '$1=="20"' $P.bed > truth.chr20.bed

# 3. Coding regions +/- 150 bp (GENCODE v19)
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz
zcat gencode.v19.annotation.gtf.gz \
 | awk -F'\t' '$1=="chr20" && $3=="CDS" {s=$4-151; if(s<0)s=0; print "20\t" s "\t" $5+150}' \
 | sort -k1,1 -k2,2n | bedtools merge -i - > cds150.chr20.bed

# 4. Test reads: chr20 slice of a GIAB exome BAM
cd "$D/fastq"
URL=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome/project.NIST_NIST7035_H7AP8ADXX_TAAGGCGA_1_NA12878.bwa.markDuplicates.bam
samtools view -b -o slice.bam "$URL" chr20
samtools sort -n -o slice.namesorted.bam slice.bam
samtools fastq -n -1 test_R1.fastq.gz -2 test_R2.fastq.gz \
  -0 /dev/null -s /dev/null slice.namesorted.bam

[ "$(samtools view -c slice.bam)" -gt 0 ] || { echo "ERROR: no reads extracted"; exit 1; }
# 5. Checksums (file fingerprints)
cd "$D"
sha256sum reference/*.gz truth/*.gz truth/*.bed fastq/test_R*.gz > checksums.sha256
echo "DONE"
