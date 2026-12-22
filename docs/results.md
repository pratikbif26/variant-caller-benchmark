# Results

The first four sections are from the final clean run: fresh clone, freshly downloaded data, one
pipeline run with `--bqsr --stratification` (82 processes succeeded, 0 failed, 3 h 2 min), outputs in
`results_run/` (not in git). Earlier HG001-only runs are kept at the end as history.

## Five-sample run (HG001-HG005)
PASS rows, TP / FN / QUERY.TOTAL / FP.

| Sample | Caller | SNP | INDEL |
|---|---|---|---|
| HG001 | DeepVariant | 1658 / 236 / 1899 / 48 | 130 / 64 / 186 / 14 |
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

- Slices (HG002-HG005): chr20 BAM 234, 201, 228, 201 MB; kept pairs 1,811,051 / 1,534,607 / 1,736,689 / 1,458,719 and dropped singletons 7,019 / 5,630 / 7,359 / 4,739 (pairs derived as (reads processed - singletons) / 2).

## Pooled results and bootstrap intervals
From `results_run/bootstrap_ci.csv` and `results_run/bootstrap_f1_diff.csv`.

| Type | Caller | TP | FN | FP | F1 [95% interval] |
|---|---|---|---|---|---|
| SNP | DeepVariant | 9508 | 384 | 79 | 0.976 [0.973, 0.980] |
| SNP | Strelka2 | 9321 | 571 | 106 | 0.965 [0.961, 0.969] |
| SNP | HaplotypeCaller | 8322 | 1570 | 86 | 0.910 [0.901, 0.918] |
| SNP | HaplotypeCaller+BQSR | 8326 | 1566 | 80 | 0.910 [0.901, 0.918] |
| INDEL | DeepVariant | 868 | 176 | 43 | 0.888 [0.871, 0.905] |
| INDEL | Strelka2 | 818 | 226 | 75 | 0.845 [0.824, 0.865] |
| INDEL | HaplotypeCaller | 866 | 178 | 147 | 0.843 [0.820, 0.865] |
| INDEL | HaplotypeCaller+BQSR | 868 | 176 | 150 | 0.843 [0.820, 0.865] |

Paired pooled F1 differences: SNP DeepVariant - Strelka2 0.011 [0.009, 0.013], DeepVariant -
HaplotypeCaller 0.067 [0.060, 0.074], Strelka2 - HaplotypeCaller 0.055 [0.049, 0.063]. Indel
0.043 [0.029, 0.059], 0.045 [0.028, 0.063], 0.002 [-0.015, 0.018].

## Stratified results (step 5, pooled over the 5 samples)
GIAB v3.1 strata (`docs/methods.md`), counts from hap.py, PASS calls, inside the CDS +/-150 bp regions. Cells show TP / FN / FP (F1). Strata overlap, so rows do not add up. TooFew = fewer than 30 truth variants: not interpreted. No confidence intervals for strata (see methods). Full table: `results_run/stratified_pooled.csv` (gitignored).

| Stratum | Type | Truth variants | DeepVariant | Strelka2 | HaplotypeCaller |
|---|---|---|---|---|---|
| All (CDS +/-150) | SNP | 9892 | 9508 / 384 / 79 (0.976) | 9321 / 571 / 106 (0.965) | 8322 / 1570 / 86 (0.910) |
| All (CDS +/-150) | INDEL | 1044 | 868 / 176 / 43 (0.888) | 818 / 226 / 75 (0.845) | 866 / 178 / 147 (0.843) |
| AllDifficult | SNP | 2657 | 2529 / 128 / 28 (0.970) | 2460 / 197 / 52 (0.952) | 2293 / 364 / 28 (0.921) |
| AllDifficult | INDEL | 650/651 | 502 / 148 / 39 (0.844) | 470 / 181 / 74 (0.788) | 503 / 147 / 140 (0.781) |
| AllHomopolymers | SNP | 206 | 188 / 18 / 2 (0.949) | 175 / 31 / 5 (0.907) | 157 / 49 / 6 (0.851) |
| AllHomopolymers | INDEL | 353 | 263 / 90 / 29 (0.817) | 259 / 94 / 59 (0.775) | 257 / 96 / 118 (0.710) |
| GCextreme | SNP | 2291 | 2190 / 101 / 19 (0.973) | 2136 / 155 / 40 (0.956) | 2005 / 286 / 20 (0.929) |
| GCextreme | INDEL | 236 | 200 / 36 / 5 (0.907) | 180 / 56 / 3 (0.859) | 205 / 31 / 8 (0.914) |
| HomopolymerGT11 (TooFew) | SNP | 21 | 18 / 3 / 2 (0.878) | 15 / 6 / 3 (0.769) | 19 / 2 / 2 (0.905) |
| HomopolymerGT11 | INDEL | 196 | 124 / 72 / 25 (0.723) | 125 / 71 / 53 (0.675) | 122 / 74 / 104 (0.588) |
| LowMappability (TooFew) | SNP | 27 | 26 / 1 / 1 (0.963) | 25 / 2 / 1 (0.943) | 25 / 2 / 0 (0.962) |
| LowMappability (TooFew) | INDEL | 0 | n/a | n/a | n/a |
| NotInAllDifficult | SNP | 7235 | 6979 / 256 / 51 (0.978) | 6861 / 374 / 54 (0.970) | 6029 / 1206 / 58 (0.905) |
| NotInAllDifficult | INDEL | 373/374 | 351 / 22 / 4 (0.964) | 333 / 41 / 2 (0.939) | 352 / 21 / 4 (0.966) |
| SegDups | SNP | 117 | 108 / 9 / 2 (0.952) | 105 / 12 / 4 (0.929) | 97 / 20 / 1 (0.902) |
| SegDups (TooFew) | INDEL | 3 | 3 / 0 / 0 (1.000) | 2 / 1 / 2 (0.571) | 3 / 0 / 0 (1.000) |
| TandemRepeats | SNP | 164 | 156 / 8 / 7 (0.954) | 145 / 19 / 7 (0.918) | 124 / 40 / 3 (0.852) |
| TandemRepeats | INDEL | 162/163 | 118 / 44 / 9 (0.819) | 104 / 59 / 14 (0.743) | 123 / 39 / 20 (0.811) |

What the numbers show (strata with 30 or more truth variants only):
- SNP: DeepVariant has the highest F1 in every such stratum (for example NotInAllDifficult 0.978, Strelka2 0.970, HaplotypeCaller 0.905). HaplotypeCaller has the most SNP FN in every such stratum (for example 1,570 of 9,892 truth SNPs overall, 364 of 2,657 in AllDifficult, 1,206 of 7,235 in NotInAllDifficult).
- INDEL, overall: HaplotypeCaller has 147 FP, against 43 (DeepVariant) and 75 (Strelka2). 140 of its 147 are in AllDifficult (DeepVariant 39 of 43, Strelka2 74 of 75). In NotInAllDifficult its INDEL FP are 4, with F1 0.966 against DeepVariant 0.964 and Strelka2 0.939; its F1 there is not the lowest, the opposite of the overall row.
- INDEL in HomopolymerGT11 (196 truth variants): F1 0.723, 0.675 and 0.588 for DeepVariant, Strelka2, HaplotypeCaller; HaplotypeCaller has 104 FP there. In AllHomopolymers (353): 0.817, 0.775, 0.710.
- INDEL in TandemRepeats (163 truth indels): HaplotypeCaller F1 0.811 and DeepVariant 0.819, Strelka2 0.743. In GCextreme (236): HaplotypeCaller 0.914, DeepVariant 0.907, Strelka2 0.859.
- Truth INDEL counts differ by 1 between callers in three strata (AllDifficult 650/651, NotInAllDifficult 374/373, TandemRepeats 163/162). In the per-sample tables the difference is only in HG001 and only for Strelka2 (one truth indel placed in different strata); the cause was not found (see `docs/methods.md`).
- TooFew (not interpreted): HomopolymerGT11 SNP (21), LowMappability SNP (27), LowMappability INDEL (0), SegDups INDEL (3).
- No difference is called significant; no cause is given for any pattern, because none was tested.

## HaplotypeCaller filters and BQSR, five samples
Outputs: `results_run/hc_all_vs_pass.csv`, `results_run/hc_filter_analysis.csv` (`bin/filter_analysis.py`).
- Hard filters, pooled (Filter=ALL vs PASS rows of hap.py): SNP recall 0.958 vs 0.841, precision 0.989 vs 0.990, F1 0.973 vs 0.910 (TP 9,478 vs 8,322, FP 107 vs 86). Indel recall 0.830 vs 0.830, precision 0.844 vs 0.858, F1 0.837 vs 0.843 (FP 164 vs 147). Per sample, SNP recall unfiltered vs filtered: HG001 0.877 / 0.703, HG002 0.980 / 0.876, HG003 0.976 / 0.874, HG004 0.974 / 0.883, HG005 0.979 / 0.862.
- True SNPs removed by the filters: 329, 209, 209, 190, 219 in HG001 to HG005, 1,156 in total. Of these, 1,155 carry the SOR filter (1,154 only that one; one carries SOR and MQ40) and 1 carries only QD2. Among the SOR-filtered calls, 1,108 are homozygous-alternate, 46 het and 1 another genotype class.
- Unfiltered pooled SNP recall (0.958) is 0.003 below DeepVariant's (0.961).
- BQSR (dbSNP 138 and Mills and 1000G indels, chr20), same hard filters. Pooled SNP recall 0.8413 (without) vs 0.8417 (with); DeepVariant minus HaplotypeCaller recall gap 0.1199 vs 0.1195. Paired F1 difference (with minus without), pooled: SNP +0.001 [-0.000, +0.001], indel -0.000 [-0.008, +0.007]; all 10 per-sample intervals include 0.

## Comparison with the earlier runs
- HaplotypeCaller and Strelka2 rows of `summary.csv` are identical to the earlier five-sample run, and HaplotypeCaller+BQSR rows are identical to the earlier BQSR run.
- DeepVariant rows are identical for HG002-HG005. HG001 differs: SNP QUERY.TOTAL 1899 (earlier 1904), FP 48 (48), TP 1658 (1658); indel QUERY.TOTAL 186 (185), FP 14 (15), TP 130 (130).
- Merged BAM body md5: HG002-HG005 equal the earlier ones. HG001 is 4011cf08e02f0a4bdac0253376f428a9, earlier 3489f01c4cc4adaa19f8905178107003. The eight HG001 input FASTQ files are byte-identical to the earlier ones. The earlier alignment was reused from a cache, the clean run aligned again. Why the BAMs differ was not tested.

## History: earlier HG001 runs

Duplication rate: 5.68%

### Run 1: all coding regions +/- 150 bp
| Type | Truth | TP | FN | FP | Recall | Precision | F1 |
|---|---|---|---|---|---|---|---|
| INDEL | 194 | 98 | 96 | 28 | 0.505 | 0.780 | 0.613 |
| SNP | 1894 | 1140 | 754 | 60 | 0.602 | 0.950 | 0.737 |

### Run 2: coverage diagnostic, positions with >=10x depth only
Not a benchmark result: regions were selected after seeing run 1.

| Type | Truth | TP | FN | FP | Recall | Precision | F1 |
|---|---|---|---|---|---|---|---|
| INDEL | 66 | 55 | 11 | 13 | 0.833 | 0.812 | 0.822 |
| SNP | 950 | 846 | 104 | 17 | 0.891 | 0.980 | 0.933 |

### Depth at true SNP sites (manual check)
- 1,894 sites; 12.7% with no reads; 49.8% under 10x
- Interpretation: low coverage is the main cause of low recall in run 1

### How run 2 was made
```bash
samtools depth -a -b cds150.chr20.bed HG001.md.bam | awk '$3>=10 {print $1 "\t" $2-1 "\t" $2}' | bedtools merge -i - > cds150.min10x.chr20.bed
nextflow run . -profile docker -resume --cds <path to that BED> --outdir results_10x
```

### Run 3: 4 lanes with per-lane read groups, two callers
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

### Filtered vs unfiltered HaplotypeCaller (hap.py ALL vs PASS rows)
| Type | Rows | Recall | Precision | F1 |
|---|---|---|---|---|
| SNP | PASS | 0.703 | 0.965 | 0.813 |
| SNP | ALL | 0.877 | 0.964 | 0.918 |
| Indel | PASS | 0.670 | 0.706 | 0.688 |
| Indel | ALL | 0.670 | 0.677 | 0.673 |

- Earlier session: 531 SOR-filtered calls at true SNP positions, 509 of them 1/1 and 22 0/1 (not reproduced; no saved output; superseded by the five-sample analysis below, which finds 329 filtered true SNPs in HG001, 320 of them homozygous-alternate).
- HG001 unfiltered HaplotypeCaller SNP recall is 0.877 (DeepVariant 0.875).
- Filtered (PASS) HaplotypeCaller is reported as the main result, following the paper's recommended hard filters.

### Run 4: three callers (4 lanes, per-lane read groups)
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
- The figure of this run (caller_comparison_chr20.png) has been removed.

### Clean rerun (work/ deleted, 11m41s)
- HaplotypeCaller and Strelka2: identical to run 4.
- DeepVariant: SNP TP 1661 (was 1660); indel TP 130, precision 0.910 (was 0.904).
- Earlier DeepVariant counts (SNP TP 1661, 1660, 1661; indel TP 129, 130, 130) were recorded in an earlier session, not reproduced. Only SNP TP 1661 and indel TP 130 exist in saved output (results/summary_callers.csv, results_callers/summary.csv).
- The HG001-only tables of that time used this run.

### DeepVariant repeat check (after the per-lane split)
- Pipeline rerun with the split processes: indel TP 131, FN 63, QUERY.TOTAL 186, FP 13; SNP TP 1660, FN 234, QUERY.TOTAL 1904, FP 48.
- Earlier run in results/summary_callers.csv: indel TP 130, FN 64, QUERY.TOTAL 182, FP 13; SNP TP 1661, FN 233, QUERY.TOTAL 1906, FP 47.
- Two more fresh DeepVariant 1.2.0 runs (docker run, same container and settings, new empty directory, not Nextflow) on the identical merged, deduplicated BAM from the rerun: same counts as the pipeline rerun. VCF body md5 (without ## header lines) was 7dd07056cb9c38d180d6b01a3f25859a for the pipeline output and for both repeats.
- So DeepVariant was deterministic for one BAM here. Why earlier pipeline runs differed by 1-2 variants is unresolved. The tables and figure above were not regenerated.
- Repeat commands used the same arguments as modules/deepvariant.nf: image google/deepvariant:1.2.0, `--model_type=WES`, `--num_shards=4`, no `--regions`, same reference and merged BAM. Differences: run through `docker run` with `-u` and bind mounts instead of Nextflow, and no CPU or memory limit was set on the container.
