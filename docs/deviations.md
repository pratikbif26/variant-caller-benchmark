# Deviations from the paper

The list is chronological; later lines replace earlier ones.
- chr20 only, including a chr20-only alignment reference
- Test reads are not the paper's ERR1905890 (40% of read pairs)
- HG001 confident regions only, not the intersection of all 7 samples
- No exome capture kit BED
- No base quality score recalibration
- Results are not comparable with the paper
- Day 1: reads from all 4 Garvan lanes (2 libraries) merged under one read group 'HG001'
- Per-lane read groups (4 lanes, 2 libraries: NIST7035, NIST7086) replace the single merged read group
- Alignment split into per-lane bwa_mem, sort_bam, merge_bams, index_bam, each in a pinned container (before: one align step)
- Clean rerun after the split: HaplotypeCaller and Strelka2 rows identical to results/summary_callers.csv; DeepVariant differed by 1-4 variants (INDEL TP 130->131, QUERY.TOTAL 182->186; SNP TP 1661->1660, FP 47->48). Two further fresh DeepVariant runs on the identical merged BAM gave identical VCF bodies (md5 7dd07056cb9c38d180d6b01a3f25859a) and identical hap.py counts. Earlier pipeline runs varied by 1-2 variants; the cause is unresolved
- Step 3 samples HG002-HG004: no plain benchmark.bed exists in the GRCh37 v4.2.1 directories, so `_benchmark_noinconsistent.bed` is used. It also excludes regions with Mendelian inconsistencies, so its scope differs from HG001 and HG005 (benchmark.bed)
- Step 3 reads (HG002-HG005): GIAB Oslo exome, one lane per sample, capture kit "KIT-Av5" in the file name, not confirmed; reads whose mate is outside chr20 are dropped
- Pipeline input is now only `--samplesheet`; the `--r1`, `--r2` and `--lanes` options were removed
- Step 4: confidence intervals come from a 1 Mb block bootstrap on chr20 over per-record hap.py output (not a method from the paper). The tables in `results/`, the README and the figure were not regenerated.
- Step 5: strata are GIAB v3.1 GRCh37 files cut to chr20, scored only inside the CDS +/-150 bp regions and the confident BED, so each stratum holds only the exome part of chr20; no confidence intervals for strata (own assignment did not reproduce hap.py's counts); GC low and high are one combined stratum
- Step 6: BQSR is optional and off by default; known sites are the GATK b37 bundle's dbSNP 138 and Mills/1000G files cut to chr20; the earlier README count of 531 and 509 SOR-filtered SNPs was removed because it could not be reproduced from saved output
- Final run: five samples (HG001-HG005), confident regions per sample, chr20 only; BQSR run as a second HaplotypeCaller variant; figure and tables regenerated from that run
