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

## Bootstrap confidence intervals (step 4)
- `bin/bootstrap_ci.py` reads the per-record hap.py VCFs (`results_multi/happy_records/<sample>_<caller>/`, labels BD and BVT) and writes `results_multi/bootstrap_ci.csv` and `results_multi/bootstrap_f1_diff.csv` (gitignored). The per-record files come from rerunning hap.py (same container and settings) on the saved caller VCFs; their TP, FN, FP counts, recall, precision and F1 equal the per-sample table in all 30 caller-by-type rows.
- Counts per block: truth TP and FN, query TP and FP, by variant type (SNP, INDEL), PASS calls only. A call with another FILTER value is treated as absent. Recall = TP/(TP+FN) and precision = TP/(TP+FP) as in hap.py; F1 = 2PR/(P+R).
- Resampling: chr20 is cut into 64 blocks of 1 Mb (by record position) and blocks are drawn with replacement, 10,000 resamples, fixed seed 20240901. Blocks, not single variants, because neighbouring variants are correlated. 1 Mb is much longer than the typical spacing between neighbouring variants and still leaves 64 blocks. Other block sizes were not tested. Blocks without any variants are resampled like any other block.
- Intervals are the 2.5th and 97.5th percentiles of the resampled values. In a sample, all callers and both variant types use the same resampled blocks, so differences between callers are paired. F1 differences (DeepVariant - Strelka2, DeepVariant - HaplotypeCaller, Strelka2 - HaplotypeCaller) are reported with an interval and whether it includes 0. This is not a significance test.
- Pooled: TP, FN and FP summed over the 5 samples, with blocks resampled independently within each sample.
- Test: `tests/test_bootstrap_ci.py` (synthetic input with known answers; run in CI).

### Limits
- One chromosome (chr20), so few variants: truth indels per sample (TRUTH.TOTAL): 194 in HG001, 229 in HG002, 214 in HG003, 215 in HG004, 192 in HG005.
- The four Oslo samples come from one lab and probably one capture kit (the kit is not confirmed).
- Only 5 samples.
- HG002, HG003 and HG004 are a family trio, so they are not independent. The pooled interval therefore understates the real uncertainty.
- The intervals describe sampling variation across chr20 blocks only. They do not cover differences between runs (DeepVariant on HG001 gave different counts across pipeline runs, see `docs/results.md`).
