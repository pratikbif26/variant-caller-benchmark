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
