# Deviations from the paper (test run)
- chr20 only, including a chr20-only alignment reference
- Test reads are not the paper's ERR1905890 (40% of read pairs)
- HG001 confident regions only, not the intersection of all 7 samples
- No exome capture kit BED
- No base quality score recalibration
- Results are not comparable with the paper
- Day 1: reads from all 4 Garvan lanes (2 libraries) merged under one read group 'HG001'
- Per-lane read groups (4 lanes, 2 libraries: NIST7035, NIST7086) replace the single merged read group
