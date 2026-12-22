# Methods
Paper: Barbitoff et al. 2022, doi:10.1186/s12864-022-08365-3

## Data
- Samples: HG001 (4 lanes, 2 libraries), and HG002, HG003, HG004, HG005 (one lane each)
- HG001 reads: GIAB Garvan exome BAMs (NIST7035 and NIST7086, 2 lanes each), chr20 slices converted to FASTQ
- Reference: GRCh37 chr20 (contig "20")
- Truth: GIAB v4.2.1, GRCh37, per sample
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
- HG002-HG005 reads: GIAB Oslo University Hospital exome BAMs (one lane L008 each, aligned to human_g1k_v37_decoy, duplicate-marked), under ReferenceSamples/giab/data/{AshkenazimTrio,ChineseTrio}/.../OsloUniversityHospital_Exome/. chr20 sliced remotely through the .bai and converted by bin/prepare_oslo_inputs.sh (in 5 Mb windows, each with a 300 s timeout and up to 5 retries; the joined read count must equal `samtools idxstats` of the remote BAM; then samtools collate, samtools fastq -F 0x900; duplicates kept; reads whose mate is not on chr20 dropped as singletons).
- Capture kit: "KIT-Av5" in the file name, not confirmed (the BAM header has no kit information).
- Contig naming: the BAMs, chr20.fa and the truth sets all use "20"; no renaming was done.
- Truth: GIAB v4.2.1 GRCh37 per sample; VCF sliced to chr20 remotely through its .tbi (bin/prepare_oslo_truth.sh). Regions: CDS +/- 150 bp (same BED for all samples) inside the confident-region BED.
- `summary.csv` has a leading Sample column; Caller values are unchanged.

## Bootstrap confidence intervals (step 4)
- `bin/bootstrap_ci.py` reads the per-record hap.py VCFs (published by a pipeline run with `--stratification`, labels BD and BVT) and writes `bootstrap_ci.csv` and `bootstrap_f1_diff.csv` into the run folder.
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

## Stratifications (step 5)
- Release: GIAB genome stratifications v3.1, GRCh37, https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.1/GRCh37/ (index: `v3.1-GRCh37-all-stratifications.tsv`; contig names are "20", no renaming). v3.1 was chosen because the release also lists a v4.2.1 stratification set; the truth set used here is v4.2.1. Other v3.x releases were not compared.
- Only the 8 files below were downloaded, one by one (126,070,380 bytes in total). Each md5 equals the one in the release file `v3.1-genome-stratifications-GRCh37-md5s.txt`. They are kept in `vc_data/stratifications/` (gitignored).

| Stratum name here | File (under the release URL) | Bytes | sha256 |
|---|---|---|---|
| AllDifficult | Union/GRCh37_alldifficultregions.bed.gz | 35,298,605 | 82f5cef9a9861d963a22858d86863b9b1457a883a9d8dc5f1d1b829dbe900b84 |
| AllHomopolymers | LowComplexity/GRCh37_AllHomopolymers_gt6bp_imperfectgt10bp_slop5.bed.gz | 24,910,609 | 93cdbb7aa6a0568ac572241af717de5fd76ff614ca852d0d032d4f3051eea7b0 |
| GCextreme | GCcontent/GRCh37_gclt25orgt65_slop50.bed.gz | 4,687,984 | fa966a68691effa8cb26b4c1dc1b337228857227473de35ebb5f9361e1dc2d4e |
| HomopolymerGT11 | LowComplexity/GRCh37_SimpleRepeat_homopolymer_gt11_slop5.bed.gz | 4,643,276 | e254286b55d3be5ec7c3848d1ac168d08fb8c66133fe9ab28b16efd1b46f4b99 |
| LowMappability | mappability/GRCh37_lowmappabilityall.bed.gz | 10,471,437 | 6e6d89ec80a55e941bb71b0538da45ba442e108a36e5dcda8fb2a07f830dcac9 |
| NotInAllDifficult | Union/GRCh37_notinalldifficultregions.bed.gz | 36,601,829 | 82909be615a3ba659ac44663dfa2628a99781261a456b8a24a36dfe9e7e95f48 |
| SegDups | SegmentalDuplications/GRCh37_segdups.bed.gz | 65,019 | 62ed0221514aa611aabd1dab0fdf811dfd4ffb9df2b606b3da38c4f21318cfd7 |
| TandemRepeats | LowComplexity/GRCh37_allTandemRepeats.bed.gz | 9,391,621 | 31951066307f070d46a15d9669512febd17d24c8759a8886e1e98aff8c9eca6b |

- GCextreme is the release's single file for GC below 25% or above 65% (low and high together); no separate low and high strata were used. "AllHomopolymers" is the release's all-homopolymers set (longer than 6 bp, imperfect longer than 10 bp, 5 bp slop); "HomopolymerGT11" is its homopolymer longer than 11 bp set.
- For hap.py, each file was cut to contig 20 without its `#` header line (`awk '$1=="20" && !/^#/' | cut -f1-3`) and listed in `vc_data/stratifications/chr20/stratification.tsv`. sha256 of the derived files:

  - `GRCh37_AllHomopolymers_gt6bp_imperfectgt10bp_slop5.chr20.bed` e54c3d0dfe1f688845b4ad893766f70a17d53d3000dd668e825a257390a30df0
  - `GRCh37_SimpleRepeat_homopolymer_gt11_slop5.chr20.bed` 87293817983a47db4affdc34b4cb89423108cb4483288e3ccb76d58c1dae50d0
  - `GRCh37_allTandemRepeats.chr20.bed` 117603dfab89c98b41c19ca71ff406d39855571e0908986a64346b4a82362aa1
  - `GRCh37_alldifficultregions.chr20.bed` b16d6a40cef24ea005562dd9735aafeaccc7df132eeb6f7b2d479639044f2558
  - `GRCh37_gclt25orgt65_slop50.chr20.bed` 55baa696a8db65f38ceacbf38257e98e4c123e5426f99f8e93a7cacc90ff226a
  - `GRCh37_lowmappabilityall.chr20.bed` c70620b2db076127dcf8902a39b61cec0ca770553d771875d6ac840a1781c666
  - `GRCh37_notinalldifficultregions.chr20.bed` b2fd14c4418c94fe73560823c065a4c91f990657d57f06413feb24eeee138323
  - `GRCh37_segdups.chr20.bed` e69a25a3a708b452dac0af34fc322d390f57214150129cc2f7c3efb1eed6d716
  - `stratification.tsv` a18ce204aaed765a898298a8ff41c68f7d833a4a6caaa1f35acacb53f3e94d14

- hap.py: same container (digest-pinned), truth, confident BED, CDS regions and reference as before, plus `--stratification`. The pipeline takes it as the optional `--stratification <dir>/stratification.tsv`; without it nothing changes, and with it the extended table and the per-record VCF are also published. The final clean run used this option through Nextflow.
- Check: the unstratified totals (Subset `*`) and the summary.csv of these runs equal the per-sample table exactly (60 rows, 0 differences in TRUTH.TOTAL, TP, FN, QUERY.TOTAL, FP).
- Pooled table: `bin/stratified_table.py` (PASS rows, Subtype `*`, counts summed over the 5 samples) writes `stratified_pooled.csv` into the run folder. Strata with fewer than 30 truth variants (pooled, per variant type) are marked TooFew.
- No confidence intervals for strata (checked on the earlier five-sample run): I assigned each per-record variant to strata outside hap.py (reference span overlapping the stratum BED) and compared with hap.py's own stratified counts for all 15 sample and caller pairs, 8 strata and both types (240 cells). 223 cells were identical and 17 differed; all 17 are INDEL cells: NotInAllDifficult in all 15 sample-by-caller pairs (my truth TP counts were 4 to 12 higher than hap.py's in these 15 cells, FN 0 to 10 higher, FP 0 to 5 higher), and one cell each (AllDifficult, TandemRepeats) in HG001 Strelka2. All 120 SNP cells matched. Rules tested on the same 240 cells: reference span overlap (17 mismatching cells), start position only (45), fully contained (54), span of the longer allele (45), left anchor base skipped (42), padding of 1, 2, 5 or 10 bp on both sides (150 to 171), and NotInAllDifficult defined as not overlapping AllDifficult or as contained in its file (17 mismatching cells each). None reproduced hap.py. The truth count difference of 1 between callers (below) occurs only in HG001 and only for Strelka2, in three strata (AllDifficult 117 vs 116, NotInAllDifficult 72 vs 71, TandemRepeats 25 vs 24 for Strelka2 vs the other two callers), while the number of truth records is the same for all callers (194 truth indels, per-record files), so one truth indel is assigned to strata differently in the Strelka2 comparison. Why was not tested. Because the counts do not reproduce hap.py's, only hap.py's counts are reported. The assignment code was not kept.
- Test: `tests/test_stratified_table.py` (known-answer pooling, TooFew flag), and a stub run with a tiny stratification TSV; both run in CI.

## BQSR and filter analysis (step 6)
- Optional `--bqsr` (default off): GATK 4.2.3.0 BaseRecalibrator and ApplyBQSR before HaplotypeCaller only (same hard filters); output caller tag `hq` (`<sample>.hq.vcf.gz`), evaluated by hap.py like the other callers. DeepVariant and Strelka2 use the plain BAM.
- Known sites, from https://storage.googleapis.com/gcp-public-data--broad-references/hg19/v0/ (GATK b37 bundle, contig "20"), prepared by `bin/prepare_known_sites.sh` into `vc_data/known_sites/` (gitignored): dbSNP 138 (`dbsnp_138.b37.vcf.gz`, 1,395,815 chr20 records, sliced remotely through its .tbi) and Mills and 1000G gold-standard indels (`Mills_and_1000G_gold_standard.indels.b37.vcf.gz`, 27,619 chr20 records). The Mills file was downloaded whole (20.6 MB) because bcftools rejects its header (stray tab after INFO) over HTTPS; the tab was removed while filtering to chr20. sha256 of the chr20 files of an earlier preparation (bcftools writes a dated command line into the header, so file checksums change between preparations; in the final clean run the record md5 (`bcftools view -H`) of both files matched): dbsnp_138.b37.chr20.vcf.gz e4a8b2ab408e3bb6e3a446857196e0fb9f02024735b8624f76740a36f88a68f7; Mills_and_1000G_gold_standard.indels.b37.chr20.vcf.gz 8f179d148243dd011980b301485d1f576670000a4ce35fc798a09b070abcf562.
- `bin/filter_analysis.py`: a true-SNP call removed by a filter is a per-record hap.py row with truth BD=TP, query BD=TP, BVT=SNP and FILTER not PASS; the genotype class is the query BLT label. ALL vs PASS rows come from the hap.py summaries.

## Final clean run
- Fresh clone and new data directory, README commands. Stratification download needed one rerun (first attempt stopped without an error message; cause not tested). Some 5 Mb windows needed a retry.
- `docs/checksums.sha256`: all entries matched except `truth/truth.chr20.vcf.gz`, whose records (md5 of `bcftools view -H`) are identical to the earlier file and whose header holds a dated bcftools command line.
