# Variant caller benchmark on GIAB HG001-HG005 exome data (chr20)

[![CI](https://github.com/pratikbif26/variant-caller-benchmark/actions/workflows/ci.yml/badge.svg)](https://github.com/pratikbif26/variant-caller-benchmark/actions/workflows/ci.yml)

A reproducible Nextflow pipeline that benchmarks three germline variant callers against
the GIAB v4.2.1 truth sets, inspired by
[Barbitoff et al. 2022, BMC Genomics](https://doi.org/10.1186/s12864-022-08365-3).

**This is a partial, scaled-down reproduction, not a full replication.** It covers one
chromosome 20 of five samples, one aligner and three callers (the paper: 14 datasets, 4 aligners,
6 callers, 45 pipelines). Absolute numbers are not comparable to the paper's.

## Results

![Caller comparison](figures/caller_comparison_5samples.png)

GIAB HG001-HG005 exome reads, BWA-MEM, chr20 coding regions +/- 150 bp inside each sample's GIAB
v4.2.1 confident regions, scored with hap.py (vcfeval engine). Counts pooled over the 5 samples
(9,892 true SNPs, 1,044 true indels), PASS calls. F1 intervals are 95% block-bootstrap intervals.

| Type | Caller | Recall | Precision | F1 [95% interval] |
|---|---|---|---|---|
| SNP | DeepVariant 1.2.0 | 0.961 | 0.992 | **0.976** [0.973, 0.980] |
| SNP | Strelka2 2.9.10 (+ Manta) | 0.942 | 0.989 | 0.965 [0.961, 0.969] |
| SNP | GATK HaplotypeCaller 4.2.3 (hard filters) | 0.841 | 0.990 | 0.910 [0.901, 0.918] |
| SNP | HaplotypeCaller + BQSR (hard filters) | 0.842 | 0.990 | 0.910 [0.901, 0.918] |
| SNP | HaplotypeCaller (unfiltered) | 0.958 | 0.989 | 0.973 |
| Indel | DeepVariant 1.2.0 | 0.831 | 0.954 | **0.888** [0.871, 0.905] |
| Indel | Strelka2 2.9.10 (+ Manta) | 0.784 | 0.918 | 0.845 [0.824, 0.865] |
| Indel | GATK HaplotypeCaller 4.2.3 (hard filters) | 0.830 | 0.858 | 0.843 [0.820, 0.865] |
| Indel | HaplotypeCaller + BQSR (hard filters) | 0.831 | 0.856 | 0.843 [0.820, 0.865] |
| Indel | HaplotypeCaller (unfiltered) | 0.830 | 0.844 | 0.837 |

### Findings
- SNP F1 ranks DeepVariant > Strelka2 > hard-filtered HaplotypeCaller, pooled and in each of the
  5 samples, the same direction as the paper.
- Indel F1: DeepVariant is highest, pooled and in each sample, though for some samples the
  interval of the difference includes 0. Pooled Strelka2 and HaplotypeCaller are not separated
  (difference 0.002, interval -0.015 to 0.018).
- HaplotypeCaller's low SNP recall comes from the hard filters, mainly `SOR > 3`. Over the 5
  samples the filters removed 1,156 true SNPs; 1,155 of them carry the SOR filter (1,154 only that
  filter) and 1,108 are homozygous-alternate. Pooled SNP recall is 0.958 unfiltered and 0.841
  filtered, against 0.961 for DeepVariant; precision is 0.989 unfiltered and 0.990 filtered. This
  agrees with the paper's point that filtering can cost more recall than it gains in precision on
  exome data.
- Base quality score recalibration before HaplotypeCaller changed little: pooled SNP recall 0.841
  without and 0.842 with it, and the pooled F1 differences (+0.001 SNP, -0.000 indel) have
  intervals that include 0.
- Early runs with one lane had low recall because about half of the true SNP sites had
  under 10x coverage (see `docs/results.md`).

## Pipeline
FASTQ (per lane) -> BWA-MEM 0.7.17 (separate read group per lane) -> samtools merge ->
GATK 4.2.3 MarkDuplicates -> callers -> hap.py 0.3.12 -> `summary.csv`

Callers: GATK HaplotypeCaller 4.2.3 with hard filters; DeepVariant 1.2.0 (WES model);
Strelka2 2.9.10 in exome mode with Manta 1.6.0 candidate indels.

## How to run
Requires Linux or WSL2, Java 17+, Nextflow (tested with 25.10.4), Docker, conda, about 10 GB RAM
and about 20 GB of disk (data downloads are about 2.1 GB, container images not included). Every pipeline process runs in a pinned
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
   and variant type. A 5-sample run with `--bqsr` and `--stratification` took about 3 h on a 12-core machine.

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
- Reads: chr20 slices of GIAB exome BAMs (HG001 Garvan HiSeq, 4 lanes; HG002-HG005 Oslo University Hospital, 1 lane each), not ERR1905890 with 40% of pairs
- Confident regions per sample, not the intersection across 7 samples; HG002-HG004 use the `noinconsistent` BED
- No exome capture-kit BED
- Not run: Bowtie2, Isaac, Novoalign, Clair3, Octopus, FreeBayes, GATK CNN filters, HG006, HG007, WGS
- Details: `docs/deviations.md`, `docs/methods.md`, `docs/results.md`

## Limitations
One chromosome and five samples. HG002-HG005 come from one lab, and HG002-HG004 are a family trio,
so the samples are not independent and the pooled intervals understate the real uncertainty. The
intervals do not cover differences between runs: DeepVariant counts on HG001 have differed between
pipeline runs (`docs/results.md`). Results should not be compared numerically with the published ones.

## Repository layout
`main.nf`, `modules/` pipeline | `nextflow.config` settings | `assets/` placeholder input |
`bin/` data preparation, bootstrap CI, stratified table, filter analysis and figure scripts |
`envs/` legacy conda lock files | `docs/` methods, deviations, results | `results/` HG001 summary
tables | `figures/` | `tests/` stub-test data script and known-answer tests | `.github/workflows/`
CI. Data and run outputs (`vc_data/`, `results_run/`) are not in git.

## Credits
Method: Barbitoff Y.A. et al. BMC Genomics 23, 155 (2022). Truth data: Genome in a Bottle
(Wagner et al., 2022).

## Reproducibility check
The tables and figure come from one run from a fresh clone with freshly downloaded data. Against
the earlier five-sample run, HaplotypeCaller and Strelka2 rows were identical. DeepVariant rows were
identical for HG002-HG005 and differed for HG001, where the merged BAM also differed although the
input FASTQs were byte-identical; the cause was not tested (`docs/results.md`).
