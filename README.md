# Variant caller benchmark on GIAB HG001 exome data (chr20)

[![CI](https://github.com/pratikbif26/variant-caller-benchmark/actions/workflows/ci.yml/badge.svg)](https://github.com/pratikbif26/variant-caller-benchmark/actions/workflows/ci.yml)

A reproducible Nextflow pipeline that benchmarks three germline variant callers against
the GIAB HG001 v4.2.1 truth set, inspired by
[Barbitoff et al. 2022, BMC Genomics](https://doi.org/10.1186/s12864-022-08365-3).

**This is a partial, scaled-down reproduction, not a full replication.** It covers one
sample, one aligner, three callers and chromosome 20 only (the paper: 14 datasets, 4 aligners,
6 callers, 45 pipelines). Absolute numbers are not comparable to the paper's.

## Results

![Caller comparison](figures/caller_comparison_chr20.png)

GIAB HG001 exome reads (4 lanes), BWA-MEM, chr20 coding regions +/- 150 bp inside GIAB v4.2.1
confident regions (1,894 true SNPs, 194 true indels). Scored with hap.py (vcfeval engine).

| Type | Caller | Recall | Precision | F1 |
|---|---|---|---|---|
| SNP | DeepVariant 1.2.0 | 0.877 | 0.972 | **0.922** |
| SNP | Strelka2 2.9.10 (+ Manta) | 0.845 | 0.971 | 0.904 |
| SNP | GATK HaplotypeCaller 4.2.3 (hard filters) | 0.703 | 0.965 | 0.813 |
| SNP | GATK HaplotypeCaller (unfiltered) | 0.877 | 0.964 | 0.918 |
| Indel | DeepVariant 1.2.0 | 0.670 | 0.910 | **0.772** |
| Indel | Strelka2 2.9.10 (+ Manta) | 0.603 | 0.826 | 0.697 |
| Indel | GATK HaplotypeCaller 4.2.3 (hard filters) | 0.670 | 0.706 | 0.688 |

### Findings
- Ranking DeepVariant > Strelka2 > hard-filtered HaplotypeCaller, the same direction as the paper.
  One sample and no significance test, so this is supporting evidence only.
- HaplotypeCaller's low SNP recall comes from the recommended hard filters, mainly `SOR > 3`.
  Over the 5 samples the filters removed 1,156 true SNPs; 1,155 of them carry the SOR filter
  (1,154 only that filter) and 1,108 are homozygous-alternate. In HG001 alone it is 329 true SNPs
  (320 homozygous-alternate); an earlier count of 531 and 509 in this README could not be
  reproduced from saved output and was removed. Pooled over the 5 samples, SNP recall is 0.958
  unfiltered and 0.841 filtered, against 0.961 for DeepVariant; in HG001 it is 0.877 unfiltered
  and 0.703 filtered, against 0.875. Pooled SNP precision is 0.989 unfiltered and 0.990 filtered
  (`results_multi/hc_all_vs_pass.csv`). This agrees with the paper's point that filtering can
  cost more recall than it gains in precision on exome data.
- Base quality score recalibration (optional `--bqsr`) before HaplotypeCaller changed nothing
  material: pooled SNP recall 0.841 without and 0.842 with it, so the SNP recall gap to
  DeepVariant stays about 0.12 (0.1199 and 0.1195). Its pooled F1 differences to the plain
  HaplotypeCaller are +0.001 (SNP) and -0.000 (indel) with intervals that include 0.
- Only 194 true indels: indel differences between Strelka2 and HaplotypeCaller are within noise.
- Early runs with one lane had low recall because about half of the true SNP sites had
  under 10x coverage (see `docs/results.md`).

## Pipeline
FASTQ (per lane) -> BWA-MEM 0.7.17 (separate read group per lane) -> samtools merge ->
GATK 4.2.3 MarkDuplicates -> callers -> hap.py 0.3.12 -> `summary.csv`

Callers: GATK HaplotypeCaller 4.2.3 with hard filters; DeepVariant 1.2.0 (WES model);
Strelka2 2.9.10 in exome mode with Manta 1.6.0 candidate indels.

## How to run
Requires Linux or WSL2, Java 17+, Nextflow (tested with 25.10.4), Docker, conda, about 10 GB RAM
and about 20 GB of disk (downloads are about 1.5 GB). Every pipeline process runs in a pinned
container (images and digests: `docs/methods.md`); conda is only used by the data scripts.

1. Environments (the input scripts need host tools; GATK is used for the sequence dictionary):

       conda create -n vcbench -c conda-forge -c bioconda openjdk=17 nextflow=25.10.4 samtools bcftools bedtools bwa=0.7.17 wget numpy matplotlib
       conda create -n gatk423 -c conda-forge -c bioconda gatk4=4.2.3.0
       conda activate vcbench

2. Data directory. All scripts write to `$HOME/vc_data` (`reference/`, `truth/`, `fastq/`,
   `stratifications/`, `known_sites/`) unless `VC_DATA` is set, and `nextflow.config` reads the same
   variable, so set it once if you want another location (for example `export VC_DATA=/data/vc_data`):

       bash bin/download_data.sh                 # reference, HG001 truth set, regions
       bash bin/prepare_inputs.sh                # HG001 4-lane chr20 FASTQs, GATK dictionary
       for s in HG002 HG003 HG004 HG005; do bash bin/prepare_oslo_inputs.sh $s; done   # Oslo chr20 slices -> FASTQ
       bash bin/prepare_oslo_truth.sh            # chr20 truth VCFs and BEDs for HG002-HG005
       bash bin/prepare_stratifications.sh       # GIAB v3.1 strata (optional)
       bash bin/prepare_known_sites.sh           # dbSNP and Mills chr20 for BQSR (optional)
       bash bin/make_samplesheet.sh              # writes $VC_DATA/samplesheet_all.csv

3. Run the pipeline (`--bqsr` adds HaplotypeCaller on recalibrated reads, `--stratification` adds
   hap.py stratified output; both are optional). Use a new `--outdir` for each run:

       nextflow run . -profile docker --samplesheet ${VC_DATA:-$HOME/vc_data}/samplesheet_all.csv \
         --bqsr --stratification ${VC_DATA:-$HOME/vc_data}/stratifications/chr20/stratification.tsv --outdir results_run

   The samplesheet columns are `sample,lane,library,r1,r2,truth,truth_bed,cds_bed` (one row per
   lane, absolute paths). `summary.csv` in the output folder has one PASS row per sample, caller
   and variant type. A 5-sample run took about 1 h 48 min on a 12-core machine, plus BQSR.

4. Confidence intervals, strata and the HaplotypeCaller filter analysis (read the hap.py files in the run folder):

       python bin/bootstrap_ci.py --happy-dir results_run --out results_run
       python bin/stratified_table.py --happy-dir results_run --out results_run
       python bin/filter_analysis.py --dir results_run
       python bin/make_figure.py --dir results_run

The pipeline input is only `--samplesheet`; `--ref` and `--dict` default to
`$VC_DATA/reference/chr20.{fa,dict}`. `envs/` holds older conda lock files that `-profile docker`
does not use.

A quick wiring test needs no data download and no Docker:

    bash tests/make_stub_data.sh && nextflow run . -profile test -stub-run
    python tests/test_bootstrap_ci.py && python tests/test_stratified_table.py

## Deviations from the paper
- chr20 only (Ensembl GRCh37 chr20 reference, not the full GRCh37.p13 primary assembly)
- Reads: chr20 slices of the GIAB Garvan HiSeq exome BAMs (4 lanes, 2 libraries), not ERR1905890 with 40% of pairs
- Confident regions from HG001 alone, not the intersection across 7 samples
- No exome capture-kit BED; no BQSR before HaplotypeCaller
- Not run: Bowtie2, Isaac, Novoalign, Clair3, Octopus, FreeBayes, GATK CNN filters, other samples, WGS
- Details: `docs/deviations.md`, `docs/methods.md`, `docs/results.md`

## Limitations
One sample, one chromosome, small variant counts (wide confidence intervals, see figure).
Earlier pipeline runs of DeepVariant differed by one or two variants. Repeated fresh runs of the
pipeline's DeepVariant command on one BAM were identical; the cause of the earlier differences is
unresolved (`docs/results.md`). Results should not be compared numerically with the published ones.

## Repository layout
`main.nf`, `modules/` pipeline | `nextflow.config` settings | `assets/` placeholder input |
`bin/` data preparation, bootstrap CI, stratified table, filter analysis and figure scripts |
`envs/` legacy conda lock files | `docs/` methods, deviations, results | `results/` HG001 summary
tables | `figures/` | `tests/` stub-test data script and known-answer tests | `.github/workflows/`
CI. Data and run outputs (`vc_data/`, `results_multi/`, `results_bqsr/`) are not in git.

## Credits
Method: Barbitoff Y.A. et al. BMC Genomics 23, 155 (2022). Truth data: Genome in a Bottle
(Wagner et al., 2022).

## Reproducibility check
The whole pipeline was rerun from scratch (work directory deleted; 11 min 41 s on a 10-core
laptop). HaplotypeCaller and Strelka2 results were identical; DeepVariant differed by one or
two variants from earlier runs (cause unresolved; repeated fresh runs on one BAM were identical).
The tables above and the figure come from this clean run.
