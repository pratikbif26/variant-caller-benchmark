<p align="center"><img src="docs/img/banner.png" alt="variant-caller-showdown" width="100%"></p>

# 🧬 variant-caller-showdown

<p align="center">
  <a href="https://github.com/pratikbif26/variant-caller-showdown/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/pratikbif26/variant-caller-showdown/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://github.com/pratikbif26/variant-caller-showdown/releases"><img alt="Release" src="https://img.shields.io/github/v/release/pratikbif26/variant-caller-showdown"></a>
  <img alt="Nextflow DSL2" src="https://img.shields.io/badge/Nextflow-DSL2-23aa62">
  <img alt="Docker" src="https://img.shields.io/badge/run%20with-Docker-2496ed">
  <img alt="GIAB v4.2.1" src="https://img.shields.io/badge/GIAB-v4.2.1-blue">
  <img alt="Samples HG001-HG005" src="https://img.shields.io/badge/samples-HG001--HG005-orange">
</p>

DeepVariant, Strelka2 and GATK HaplotypeCaller, scored against GIAB truth sets on chr20 exome data from
five samples, in a Nextflow pipeline inspired by
[Barbitoff et al. 2022](https://doi.org/10.1186/s12864-022-08365-3).

**Pooled F1, SNP / indel:** DeepVariant **0.976 / 0.888**, Strelka2 **0.965 / 0.845**,
HaplotypeCaller (hard filters) **0.910 / 0.843**.

> [!NOTE]
> This is a scaled-down study: one chromosome, one aligner, three callers. Its numbers are not comparable
> to the paper's.

## ✨ What's inside

| Path | Contents |
|---|---|
| `main.nf`, `modules/` | Pipeline |
| `nextflow.config` | Settings, containers, profiles |
| `bin/` | Data preparation, analysis and figure scripts |
| `tests/` | Stub data script and known-answer tests |
| `docs/` | Methods, results, deviations |
| `figures/` | Result figure |
| `results/` | Earlier HG001 summary tables |
| `assets/` | Placeholder input |
| `envs/` | Legacy conda lock files, not used by `-profile docker` |
| `.github/workflows/` | CI |

## 🗺️ Pipeline

```mermaid
flowchart LR
    A[FASTQ per lane] --> B[BWA-MEM] --> C[samtools merge] --> D[MarkDuplicates]
    D --> E[GATK HaplotypeCaller<br/>+ hard filters]
    D --> F[DeepVariant]
    D --> M[Manta] --> G[Strelka2]
    D --> G
    E --> H[hap.py]
    F --> H
    G --> H
    H --> I[Bootstrap CIs]
    H --> J[Stratifications]
```

With `--bqsr`, HaplotypeCaller also runs on recalibrated reads.

<details>
<summary><b>Tool versions</b></summary>

| Tool | Version | Role |
|---|---|---|
| Nextflow | 25.10.4 | Workflow engine |
| BWA-MEM | 0.7.17 | Alignment, one read group per lane |
| samtools | 1.21 | Sort, merge, index |
| GATK | 4.2.3.0 | MarkDuplicates, BQSR, HaplotypeCaller |
| DeepVariant | 1.2.0 | Caller, WES model |
| Manta | 1.6.0 | Candidate indels for Strelka2 |
| Strelka2 | 2.9.10 | Caller, exome mode |
| hap.py | 0.3.12 | Evaluation, vcfeval engine |
| GIAB truth | v4.2.1, GRCh37 | Per-sample truth sets |
| GIAB stratifications | v3.1, GRCh37 | Difficult-region strata |

</details>

## 🚀 Quick start

Needs Linux or WSL2, Java 17+, Nextflow (tested with 25.10.4), Docker, conda, about 10 GB RAM and
about 20 GB of disk. Data downloads are about 2.1 GB, not counting container images.

```bash
git clone https://github.com/pratikbif26/variant-caller-showdown.git
cd variant-caller-showdown
```

Wiring test, with no data download and no Docker:

```bash
bash tests/make_stub_data.sh && nextflow run . -profile test -stub-run
python tests/test_bootstrap_ci.py && python tests/test_stratified_table.py
```

Full run. Data goes to `$HOME/vc_data` unless `VC_DATA` is set.

```bash
# environments
conda create -n vcbench -c conda-forge -c bioconda openjdk=17 nextflow=25.10.4 samtools bcftools bedtools bwa=0.7.17 wget numpy matplotlib
conda create -n gatk423 -c conda-forge -c bioconda gatk4=4.2.3.0
conda activate vcbench

# data
bash bin/download_data.sh            # reference, HG001 truth set, regions
bash bin/prepare_inputs.sh           # HG001 4-lane chr20 FASTQs, GATK dictionary
for s in HG002 HG003 HG004 HG005; do bash bin/prepare_oslo_inputs.sh $s; done
bash bin/prepare_oslo_truth.sh       # truth VCFs and BEDs for HG002-HG005
bash bin/prepare_stratifications.sh  # optional
bash bin/prepare_known_sites.sh      # optional, for BQSR
bash bin/make_samplesheet.sh         # writes samplesheet_all.csv

# pipeline (use a new --outdir for each run)
nextflow run . -profile docker --samplesheet ${VC_DATA:-$HOME/vc_data}/samplesheet_all.csv \
  --bqsr --stratification ${VC_DATA:-$HOME/vc_data}/stratifications/chr20/stratification.tsv --outdir results_run

# analysis and figure
python bin/bootstrap_ci.py --happy-dir results_run --out results_run
python bin/stratified_table.py --happy-dir results_run --out results_run
python bin/filter_analysis.py --dir results_run
python bin/make_figure.py --dir results_run
```

The reported run started from a fresh clone and freshly downloaded data: 82 processes succeeded,
0 failed, 3 h 2 min.

## 📊 Results

PASS calls in chr20 coding regions +/- 150 bp inside each sample's GIAB confident regions, pooled
over HG001-HG005. Intervals are 95% block-bootstrap intervals.

![Caller comparison](figures/caller_comparison_5samples.png)

### SNPs

| Caller | TP | FN | FP | F1 [95% CI] |
|---|---|---|---|---|
| DeepVariant | 9508 | 384 | 79 | **0.976** [0.973, 0.980] |
| Strelka2 | 9321 | 571 | 106 | 0.965 [0.961, 0.969] |
| HaplotypeCaller | 8322 | 1570 | 86 | 0.910 [0.901, 0.918] |
| HaplotypeCaller + BQSR | 8326 | 1566 | 80 | 0.910 [0.901, 0.918] |

### Indels

| Caller | TP | FN | FP | F1 [95% CI] |
|---|---|---|---|---|
| DeepVariant | 868 | 176 | 43 | **0.888** [0.871, 0.905] |
| Strelka2 | 818 | 226 | 75 | 0.845 [0.824, 0.865] |
| HaplotypeCaller | 866 | 178 | 147 | 0.843 [0.820, 0.865] |
| HaplotypeCaller + BQSR | 868 | 176 | 150 | 0.843 [0.820, 0.865] |

<details>
<summary><b>Paired F1 differences</b></summary>

| Comparison | SNP [95% CI] | Indel [95% CI] |
|---|---|---|
| DeepVariant - Strelka2 | 0.011 [0.009, 0.013] | 0.043 [0.029, 0.059] |
| DeepVariant - HaplotypeCaller | 0.067 [0.060, 0.074] | 0.045 [0.028, 0.063] |
| Strelka2 - HaplotypeCaller | 0.055 [0.049, 0.063] | 0.002 [-0.015, 0.018] |

</details>

<details>
<summary><b>Stratified results</b></summary>

F1, pooled over the five samples. Strata overlap and have no confidence intervals. Strata with fewer
than 30 truth variants are not interpreted.

| Stratum | Type | Truth variants | DeepVariant | Strelka2 | HaplotypeCaller |
|---|---|---|---|---|---|
| NotInAllDifficult | SNP | 7235 | 0.978 | 0.970 | 0.905 |
| AllDifficult | SNP | 2657 | 0.970 | 0.952 | 0.921 |
| NotInAllDifficult | Indel | 373/374 | 0.964 | 0.939 | 0.966 |
| AllDifficult | Indel | 650/651 | 0.844 | 0.788 | 0.781 |
| AllHomopolymers | Indel | 353 | 0.817 | 0.775 | 0.710 |
| HomopolymerGT11 | Indel | 196 | 0.723 | 0.675 | 0.588 |
| TandemRepeats | Indel | 162/163 | 0.819 | 0.743 | 0.811 |
| GCextreme | Indel | 236 | 0.907 | 0.859 | 0.914 |

- DeepVariant has the highest SNP F1 in every interpreted stratum.
- 140 of HaplotypeCaller's 147 indel false positives are in AllDifficult regions.
- Split truth counts (such as 373/374) differ by one between callers; the cause was not found.

</details>

## 🔎 Key findings

**1. HaplotypeCaller hard filters removed true SNPs, mostly through SOR.**
The filters removed 1,156 true SNPs. Of these, 1,155 carry the SOR filter (1,154 only that one) and
1 carries only QD2. Among the SOR-filtered calls, 1,108 are homozygous-alternate.

| HaplotypeCaller SNPs | Recall | Precision | F1 |
|---|---|---|---|
| Unfiltered | 0.958 | 0.989 | 0.973 |
| Hard-filtered | 0.841 | 0.990 | 0.910 |

For indels, filtering left recall at 0.830 and moved F1 from 0.837 to 0.843.

**2. BQSR made no measurable difference.**
Pooled SNP recall was 0.8413 without and 0.8417 with it. Paired F1 differences were +0.001
[-0.000, +0.001] for SNPs and -0.000 [-0.008, +0.007] for indels, and all 10 per-sample intervals
include 0.

**3. HG001 is an outlier for DeepVariant SNP recall.**

| Sample | HG001 | HG002 | HG003 | HG004 | HG005 |
|---|---|---|---|---|---|
| DeepVariant SNP false negatives | 236 | 28 | 44 | 45 | 31 |

HG001 SNP recall is 0.875. Its reads come from a different source than the other four samples; the
cause of the gap was not tested.

## 🧭 Limitations

- One chromosome (chr20) and five samples, exome data only.
- HG002-HG004 are a family trio and HG002-HG005 come from one lab, so the pooled intervals
  understate the real uncertainty.
- The intervals cover variation across chr20 blocks, not differences between runs. DeepVariant counts
  on HG001 have differed between pipeline runs, and why is unresolved.
- HG001 and HG005 use `benchmark.bed`; HG002-HG004 use the `noinconsistent` BED.
- No exome capture-kit BED.
- One aligner and three callers, against 4 aligners and 6 callers in the paper.

All departures from the paper are listed in [docs/deviations.md](docs/deviations.md).

## ❓ Open questions

- Why DeepVariant counts on HG001 differed between pipeline runs.
- What explains HG001's lower DeepVariant SNP recall.
- Why one truth indel falls in different strata for Strelka2.

## 📚 Documentation

- [docs/methods.md](docs/methods.md): data, containers, bootstrap, strata, BQSR
- [docs/results.md](docs/results.md): per-sample counts, full strata table, run history
- [docs/deviations.md](docs/deviations.md): departures from the paper

## 📝 Citation

To cite this software, use [CITATION.cff](CITATION.cff).

The study design follows Barbitoff Y.A. et al., *BMC Genomics* 23, 155 (2022),
[doi:10.1186/s12864-022-08365-3](https://doi.org/10.1186/s12864-022-08365-3).
Truth data: Genome in a Bottle (Wagner et al., 2022).

## 👤 Author

**Pratik Parlekar**, M.Sc. Bioinformatics. [GitHub: pratikbif26](https://github.com/pratikbif26)
