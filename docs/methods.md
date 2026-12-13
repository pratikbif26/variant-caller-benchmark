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
