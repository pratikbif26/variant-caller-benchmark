# Methods
Paper: Barbitoff et al. 2022, doi:10.1186/s12864-022-08365-3

## Data
- Samples: HG001 (4 lanes, 2 libraries), and HG002, HG003, HG004, HG005 (one lane each)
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
nextflow run . -profile docker --samplesheet <samplesheet.csv> --outdir <dir>

## Multi-sample input (step 3)
- Input is one samplesheet (`--samplesheet`): `sample,lane,library,r1,r2,truth,truth_bed,cds_bed`, one row per lane. Read group SM is the sample; each sample is aligned, merged, deduplicated, called by three callers and scored against its own truth.
- HG002-HG005 reads: GIAB Oslo University Hospital exome BAMs (one lane L008 each, aligned to human_g1k_v37_decoy, duplicate-marked), under ReferenceSamples/giab/data/{AshkenazimTrio,ChineseTrio}/.../OsloUniversityHospital_Exome/. chr20 sliced remotely through the .bai and converted by bin/prepare_oslo_inputs.sh (samtools collate, samtools fastq -F 0x900; duplicates kept; reads whose mate is not on chr20 dropped as singletons).
- Capture kit: "KIT-Av5" in the file name, not confirmed (the BAM header has no kit information).
- Contig naming: the BAMs, chr20.fa and the truth sets all use "20"; no renaming was done.
- Truth: GIAB v4.2.1 GRCh37 per sample; VCF sliced to chr20 remotely through its .tbi (bin/prepare_oslo_truth.sh). Regions: CDS +/- 150 bp (same BED for all samples) inside the confident-region BED.
- `summary.csv` has a leading Sample column; Caller values are unchanged.
