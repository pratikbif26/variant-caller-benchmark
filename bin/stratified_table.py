#!/usr/bin/env python3
"""Pooled per-stratum table from hap.py extended.csv files (one per sample and caller).

Input:  <happy_dir>/<sample>_<caller>/<sample>_<caller>.extended.csv (run with --stratification)
Output: <out>/stratified_pooled.csv  (PASS rows, Subtype '*', counts summed over samples)
Recall = TP/(TP+FN) with truth TP, precision = QTP/(QTP+FP), F1 = 2PR/(P+R), as in hap.py.
Strata with fewer than --min-truth truth variants (pooled, per variant type) are marked TooFew.
No confidence intervals: assigning records to strata outside hap.py did not reproduce its counts.
"""
import argparse, csv, os
import happy_paths
CALLERS = {"dv": "DeepVariant", "st": "Strelka2", "hc": "HaplotypeCaller", "hq": "HaplotypeCaller+BQSR"}
TYPES = ("SNP", "INDEL")


def ratio(a, b):
    return a / b if b else float("nan")


def pool(happy_dir, min_truth=30):
    acc = {}   # (subset, type, caller) -> [truth total, TP, FN, query TP, FP]
    for d in happy_paths.ids(happy_dir, "extended.csv"):
        caller = d.split("_")[1]
        with open(happy_paths.path(happy_dir, d, "extended.csv")) as fh:
            for r in csv.DictReader(fh):
                if r["Subtype"] != "*" or r["Filter"] != "PASS" or r["Type"] not in TYPES or r["Subset"].startswith("TS_"):
                    continue
                v = acc.setdefault((r["Subset"], r["Type"], caller), [0] * 5)
                for i, k in enumerate(("TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TP", "QUERY.FP")):
                    v[i] += int(float(r[k] or 0))
    rows = []
    for (subset, t, c), (tot, tp, fn, qtp, fp) in sorted(acc.items(), key=lambda x: (x[0][0] != "*", x[0])):
        rec, prec = ratio(tp, tp + fn), ratio(qtp, qtp + fp)
        rows.append(dict(Stratum="All (CDS +/-150)" if subset == "*" else subset, Type=t, Caller=CALLERS[c],
                         TruthVariants=tot, TP=tp, FN=fn, FP=fp, Recall=rec, Precision=prec,
                         F1=ratio(2 * prec * rec, prec + rec), TooFew=tot < min_truth))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--happy-dir", default="results_multi/happy_strat")
    ap.add_argument("--out", default="results_multi")
    ap.add_argument("--min-truth", type=int, default=30)
    a = ap.parse_args()
    rows = pool(a.happy_dir, a.min_truth)
    with open(f"{a.out}/stratified_pooled.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"{len(rows)} rows")


if __name__ == "__main__":
    main()
