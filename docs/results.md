# Results: HG001 chr20 test run

Duplication rate: 5.68%

## Run 1: all coding regions +/- 150 bp
| Type | Truth | TP | FN | FP | Recall | Precision | F1 |
|---|---|---|---|---|---|---|---|
| INDEL | 194 | 98 | 96 | 28 | 0.505 | 0.780 | 0.613 |
| SNP | 1894 | 1140 | 754 | 60 | 0.602 | 0.950 | 0.737 |

## Run 2: coverage diagnostic, positions with >=10x depth only
Not a benchmark result: regions were selected after seeing run 1.

| Type | Truth | TP | FN | FP | Recall | Precision | F1 |
|---|---|---|---|---|---|---|---|
| INDEL | 66 | 55 | 11 | 13 | 0.833 | 0.812 | 0.822 |
| SNP | 950 | 846 | 104 | 17 | 0.891 | 0.980 | 0.933 |

## Depth at true SNP sites (manual check)
- 1,894 sites; 12.7% with no reads; 49.8% under 10x
- Interpretation: low coverage is the main cause of low recall in run 1

## How run 2 was made
```bash
samtools depth -a -b cds150.chr20.bed HG001.md.bam | awk '$3>=10 {print $1 "\t" $2-1 "\t" $2}' | bedtools merge -i - > cds150.min10x.chr20.bed
nextflow run . -profile docker -resume --cds <path to that BED> --outdir results_10x
```

## Run 3: 4 lanes with per-lane read groups, two callers
Chr20 coding regions +/- 150 bp, GIAB HG001 v4.2.1. See results_callers/summary.csv.

| Type | Caller | Recall | Precision | F1 |
|---|---|---|---|---|
| SNP | DeepVariant 1.2.0 | 0.877 | 0.972 | 0.922 |
| SNP | HaplotypeCaller 4.2.3 (hard filters) | 0.703 | 0.965 | 0.813 |
| Indel | DeepVariant 1.2.0 | 0.665 | 0.897 | 0.764 |
| Indel | HaplotypeCaller 4.2.3 (hard filters) | 0.670 | 0.706 | 0.688 |

- DeepVariant ranks first, as in Barbitoff et al. 2022. One sample, so no significance test.
- HaplotypeCaller het/hom ratio is about 3.0 (truth 1.65); DeepVariant's is close to truth. Cause under investigation.
- Only 194 true indels: indel differences are uncertain.

## Filtered vs unfiltered HaplotypeCaller (hap.py ALL vs PASS rows)
| Type | Rows | Recall | Precision | F1 |
|---|---|---|---|---|
| SNP | PASS | 0.703 | 0.965 | 0.813 |
| SNP | ALL | 0.877 | 0.964 | 0.918 |
| Indel | PASS | 0.670 | 0.706 | 0.688 |
| Indel | ALL | 0.670 | 0.677 | 0.673 |

- Of 531 SOR-filtered calls at true SNP positions (confident chr20 regions), 509 are 1/1 and 22 are 0/1.
- SOR>3 removes true homozygous-alternate SNPs, lowering recall and inflating the het/hom ratio.
- Unfiltered HaplotypeCaller SNP recall (0.877) equals DeepVariant's.
- Filtered (PASS) HaplotypeCaller is reported as the main result, following the paper's recommended hard filters.

## Run 4: three callers (4 lanes, per-lane read groups)
| Type | Caller | Recall | Precision | F1 |
|---|---|---|---|---|
| SNP | DeepVariant 1.2.0 | 0.876 | 0.972 | 0.922 |
| SNP | Strelka2 2.9.10 (+Manta) | 0.845 | 0.971 | 0.904 |
| SNP | HaplotypeCaller 4.2.3 (hard filters) | 0.703 | 0.965 | 0.813 |
| Indel | DeepVariant 1.2.0 | 0.670 | 0.904 | 0.770 |
| Indel | Strelka2 2.9.10 (+Manta) | 0.603 | 0.826 | 0.697 |
| Indel | HaplotypeCaller 4.2.3 (hard filters) | 0.670 | 0.706 | 0.688 |

- Ranking DeepVariant > Strelka2 > HaplotypeCaller (filtered) matches the direction in Barbitoff et al. 2022.
- One sample, chr20 only, 194 true indels: indel differences between Strelka2 and HaplotypeCaller are within noise.
- DeepVariant SNP TP was 1,661 in the saved run (results/summary_callers.csv); an earlier session recorded 1,660 in another run (not reproduced, no saved output). See "DeepVariant repeat check" below.
- Figure: figures/caller_comparison_chr20.png (bin/make_figure.py)

## Clean rerun (work/ deleted, 11m41s)
- HaplotypeCaller and Strelka2: identical to run 4.
- DeepVariant: SNP TP 1661 (was 1660); indel TP 130, precision 0.910 (was 0.904).
- Earlier DeepVariant counts (SNP TP 1661, 1660, 1661; indel TP 129, 130, 130) were recorded in an earlier session, not reproduced. Only SNP TP 1661 and indel TP 130 exist in saved output (results/summary_callers.csv, results_callers/summary.csv).
- Final tables and figure use this run.

## DeepVariant repeat check (after the per-lane split)
- Pipeline rerun with the split processes: indel TP 131, FN 63, QUERY.TOTAL 186, FP 13; SNP TP 1660, FN 234, QUERY.TOTAL 1904, FP 48.
- Earlier run in results/summary_callers.csv: indel TP 130, FN 64, QUERY.TOTAL 182, FP 13; SNP TP 1661, FN 233, QUERY.TOTAL 1906, FP 47.
- Two more fresh DeepVariant 1.2.0 runs (docker run, same container and settings, new empty directory, not Nextflow) on the identical merged, deduplicated BAM from the rerun: same counts as the pipeline rerun. VCF body md5 (without ## header lines) was 7dd07056cb9c38d180d6b01a3f25859a for the pipeline output and for both repeats.
- So DeepVariant was deterministic for one BAM here. Why earlier pipeline runs differed by 1-2 variants is unresolved. The tables and figure above were not regenerated.
- Repeat commands used the same arguments as modules/deepvariant.nf: image google/deepvariant:1.2.0, `--model_type=WES`, `--num_shards=4`, no `--regions`, same reference and merged BAM. Differences: run through `docker run` with `-u` and bind mounts instead of Nextflow, and no CPU or memory limit was set on the container.

## Five-sample run (HG001-HG005, step 3)
One pipeline run, 1h 48m 51s, 67 processes succeeded. PASS rows, TP / FN / QUERY.TOTAL / FP. Output was written outside the repo; the tables and figure above were not regenerated.

| Sample | Caller | SNP | INDEL |
|---|---|---|---|
| HG001 | DeepVariant | 1658 / 236 / 1904 / 48 | 130 / 64 / 185 / 15 |
| HG001 | HaplotypeCaller | 1332 / 562 / 1591 / 49 | 130 / 64 / 271 / 55 |
| HG001 | Strelka2 | 1601 / 293 / 1859 / 48 | 117 / 77 / 193 / 25 |
| HG002 | DeepVariant | 1975 / 28 / 2133 / 8 | 197 / 32 / 278 / 9 |
| HG002 | HaplotypeCaller | 1754 / 249 / 1921 / 4 | 197 / 32 / 304 / 27 |
| HG002 | Strelka2 | 1945 / 58 / 2125 / 16 | 186 / 43 / 266 / 17 |
| HG003 | DeepVariant | 1993 / 44 / 2137 / 9 | 187 / 27 / 266 / 8 |
| HG003 | HaplotypeCaller | 1780 / 257 / 1916 / 12 | 184 / 30 / 278 / 22 |
| HG003 | Strelka2 | 1958 / 79 / 2110 / 15 | 178 / 36 / 248 / 13 |
| HG004 | DeepVariant | 2045 / 45 / 2214 / 8 | 178 / 37 / 274 / 10 |
| HG004 | HaplotypeCaller | 1846 / 244 / 2015 / 10 | 178 / 37 / 301 / 31 |
| HG004 | Strelka2 | 2013 / 77 / 2205 / 15 | 173 / 42 / 268 / 17 |
| HG005 | DeepVariant | 1837 / 31 / 2036 / 6 | 176 / 16 / 268 / 2 |
| HG005 | HaplotypeCaller | 1610 / 258 / 1814 / 11 | 177 / 15 / 292 / 12 |
| HG005 | Strelka2 | 1804 / 64 / 2018 / 12 | 164 / 28 / 241 / 3 |

- HG001 HaplotypeCaller and Strelka2 rows are identical to results/summary_callers.csv.
- HG001 DeepVariant differs from both earlier pipeline runs (SNP TP 1658 here, 1661 and 1660 before; indel TP 130, 131, 130 for the three runs). The earlier repeat check (identical output on one fixed BAM) does not explain this; the merged BAM of this run was not kept for comparison, so the cause is unresolved.
- Slices (HG002-HG005): chr20 BAM 234, 201, 228, 201 MB; kept pairs 1,811,051 / 1,534,607 / 1,736,689 / 1,458,719 and dropped singletons 7,019 / 5,630 / 7,359 / 4,739 (pairs derived as (reads processed - singletons) / 2).
