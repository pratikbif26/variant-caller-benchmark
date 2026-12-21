#!/usr/bin/env python3
"""Block-bootstrap 95% CIs for recall, precision and F1 from per-record hap.py VCFs.

Input:  <happy_dir>/<sample>_<caller>/<sample>_<caller>.vcf.gz  (caller: hc, dv, st)
Output: <out>/bootstrap_ci.csv and <out>/bootstrap_f1_diff.csv

Per record, the TRUTH and QUERY columns carry BD (TP/FP/FN/...) and BVT (SNP/INDEL).
Counts per 1 Mb block of chr20: [truth TP, FN, query TP, FP]. Recall = tTP/(tTP+FN),
precision = qTP/(qTP+FP), F1 = 2PR/(P+R), as in hap.py.
A resample draws the chr20 blocks with replacement (same draw for all callers and both variant
types within one sample, so caller differences are paired). Pooled = sum over samples, each
sample resampled independently. Intervals are the 2.5th and 97.5th percentiles.
"""
import argparse, csv, gzip, os
import numpy as np
import happy_paths

CALLERS = {"dv": "DeepVariant", "st": "Strelka2", "hc": "HaplotypeCaller", "hq": "HaplotypeCaller+BQSR"}
TYPES = ("SNP", "INDEL")
PAIRS = (("dv", "st"), ("dv", "hc"), ("st", "hc"), ("hq", "hc"), ("dv", "hq"))   # first minus second; pairs with a missing caller are skipped
CHR_LEN = 63025520   # chr20, GRCh37


def parse_happy(path, block=1_000_000, nblocks=None, pass_only=True):
    """Return {type: array(nblocks, 4)} of [truth TP, FN, query TP, FP] per block.

    pass_only: a call whose FILTER is not PASS is treated as absent (a truth TP matched only
    by such a call becomes FN), matching the Filter=PASS rows of hap.py's summary.csv."""
    nblocks = nblocks or -(-CHR_LEN // block)
    out = {t: np.zeros((nblocks, 4)) for t in TYPES}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            keys = f[8].split(":")
            bd, bvt = keys.index("BD"), keys.index("BVT")
            t, q = f[9].split(":"), f[10].split(":")
            b = min((int(f[1]) - 1) // block, nblocks - 1)
            dropped = pass_only and f[6] not in ("PASS", ".")
            tbd, tvt = t[bd], t[bvt]
            qbd, qvt = q[bd], q[bvt]
            if tvt in TYPES:
                if tbd == "TP":
                    out[tvt][b, 1 if dropped else 0] += 1   # filtered match -> FN
                elif tbd == "FN":
                    out[tvt][b, 1] += 1
            if qvt in TYPES and not dropped:
                if qbd == "TP":
                    out[qvt][b, 2] += 1
                elif qbd == "FP":
                    out[qvt][b, 3] += 1
    return out


def metrics(c):
    """c[..., 4] -> recall, precision, F1 (nan where undefined)."""
    c = np.asarray(c, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = c[..., 0] / (c[..., 0] + c[..., 1])
        p = c[..., 2] / (c[..., 2] + c[..., 3])
        f = 2 * p * r / (p + r)
    return r, p, f


def ci(x):
    x = x[~np.isnan(x)]
    return (np.nan, np.nan) if x.size == 0 else tuple(np.percentile(x, [2.5, 97.5]))


def bootstrap(data, B=10000, seed=1):
    """data[sample][caller][type] = array(nblocks, 4). Returns (ci_rows, diff_rows)."""
    rng = np.random.default_rng(seed)
    samples = sorted(data)
    nb = next(iter(next(iter(data.values())).values()))[TYPES[0]].shape[0]
    rep = {}    # (sample, caller, type) -> (B, 4) resampled counts
    for s in samples:
        w = rng.multinomial(nb, np.full(nb, 1.0 / nb), size=B).astype(float)
        for c in data[s]:
            for t in TYPES:
                rep[(s, c, t)] = w @ data[s][c][t]
    callers = sorted(data[samples[0]])
    for c in callers:
        for t in TYPES:
            rep[("POOLED", c, t)] = sum(rep[(s, c, t)] for s in samples)
    point = {k: sum(data[s][k[1]][k[2]].sum(axis=0) for s in samples) if k[0] == "POOLED"
             else data[k[0]][k[1]][k[2]].sum(axis=0) for k in rep}
    ci_rows, diff_rows = [], []
    for k in sorted(rep, key=lambda k: (k[0] == "POOLED", k)):
        s, c, t = k
        pr, pp, pf = metrics(point[k])
        rr, rp, rf = metrics(rep[k])
        row = dict(Sample=s, Caller=CALLERS[c], Type=t,
                   TP=int(point[k][0]), FN=int(point[k][1]), FP=int(point[k][3]))
        for name, pt, bs in (("Recall", pr, rr), ("Precision", pp, rp), ("F1", pf, rf)):
            lo, hi = ci(bs)
            row.update({name: pt, name + "_lo": lo, name + "_hi": hi})
        ci_rows.append(row)
    for s in samples + ["POOLED"]:
        for t in TYPES:
            for a, b in [x for x in PAIRS if x[0] in callers and x[1] in callers]:
                d = metrics(point[(s, a, t)])[2] - metrics(point[(s, b, t)])[2]
                bs = metrics(rep[(s, a, t)])[2] - metrics(rep[(s, b, t)])[2]
                lo, hi = ci(bs)
                diff_rows.append(dict(Sample=s, Type=t, Comparison=f"{CALLERS[a]} - {CALLERS[b]}",
                                      F1_diff=d, lo=lo, hi=hi, interval_includes_0=bool(lo <= 0 <= hi)))
    return ci_rows, diff_rows


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--happy-dir", default="results_multi/happy_records", help="pipeline --outdir or a folder of <id>/<id>.vcf.gz")
    ap.add_argument("--out", default="results_multi")
    ap.add_argument("--block", type=int, default=1_000_000)
    ap.add_argument("--resamples", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20240901)
    a = ap.parse_args()
    data = {}
    for d in happy_paths.ids(a.happy_dir, "vcf.gz"):
        s, c = d.split("_")
        data.setdefault(s, {})[c] = parse_happy(happy_paths.path(a.happy_dir, d, "vcf.gz"), a.block)
    ci_rows, diff_rows = bootstrap(data, a.resamples, a.seed)
    write_csv(f"{a.out}/bootstrap_ci.csv", ci_rows)
    write_csv(f"{a.out}/bootstrap_f1_diff.csv", diff_rows)
    print(f"samples={sorted(data)} block={a.block} resamples={a.resamples} seed={a.seed}")


if __name__ == "__main__":
    main()
