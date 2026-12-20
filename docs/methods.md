# Methods
Paper: Barbitoff et al. 2022, doi:10.1186/s12864-022-08365-3

## Data
- Test reads: GIAB Garvan NIST7035 exome BAM, chr20 slice, converted to FASTQ (448,853 pairs)
- Reference: GRCh37 chr20 (contig "20")
- Truth: GIAB HG001 v4.2.1, GRCh37
- Regions: GENCODE v19 CDS +/- 150 bp
- URLs: bin/download_data.sh; checksums: docs/checksums.sha256

## Processes (inputs -> outputs)
- bwa_mem (BWA-MEM 0.7.17): per-lane FASTQ + reference -> per-lane BAM with its own read group
- sort_bam, merge_bams, index_bam (samtools 1.21): coordinate sort, merge lanes, index
- mark_duplicates (GATK 4.2.3): BAM -> deduplicated BAM, index, metrics
- call_variants (HaplotypeCaller, SNP/indel hard filters in modules/processes.nf): BAM -> VCF
- call_deepvariant (DeepVariant 1.2.0, WES model): BAM -> VCF
- call_manta (Manta 1.6.0): BAM -> candidate small indels
- call_strelka (Strelka2 2.9.10, exome mode, Manta candidates): BAM -> VCF
- evaluate_happy (hap.py v0.3.12, vcfeval): VCF + truth + BEDs -> metrics
- summarize: PASS rows -> summary.csv

## Containers (set per process in nextflow.config)
- bwa: quay.io/biocontainers/bwa:0.7.17--he4a0461_11
- samtools: quay.io/biocontainers/samtools:1.21--h50ea8bc_0
- GATK: broadinstitute/gatk:4.2.3.0
- DeepVariant: google/deepvariant:1.2.0
- Manta: quay.io/biocontainers/manta:1.6.0--py27h9948957_6
- Strelka2: quay.io/biocontainers/strelka:2.9.10--hdfd78af_2
- hap.py: jmcdani20/hap.py:v0.3.12 (digest pinned in nextflow.config)

## Run
nextflow run . -profile docker --lanes <lanes.csv> --outdir <dir>
