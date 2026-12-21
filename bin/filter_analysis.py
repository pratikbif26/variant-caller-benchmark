#!/usr/bin/env python3
"""HaplotypeCaller hard filters on all samples: ALL vs PASS rows, and which filters remove true SNPs.

Input:  <dir>/<sample>_hc.summary.csv (hap.py; Filter=ALL keeps filtered calls, PASS drops them)
        <dir>/happy_records/<sample>_hc/<sample>_hc.vcf.gz (per-record hap.py VCF, FILTER = hard-filter names)
Output: <dir>/hc_filter_analysis.csv (one row per sample and filter; pooled row Sample=POOLED)
A true-SNP call = a record with truth BD=TP, query BD=TP, BVT=SNP whose FILTER is not PASS. Genotype
class comes from the query BLT label (het, homalt, hetalt).
"""
import argparse, collections, csv, gzip, os
import happy_paths

SAMPLES = ("HG001", "HG002", "HG003", "HG004", "HG005")


def scan(path):
    """Counts of filtered true-SNP calls: by single filter name, and by genotype class."""
    by_filter = collections.Counter()      # filter name -> filtered true SNP calls carrying it
    only = collections.Counter()           # filter name -> filtered true SNP calls carrying only it
    by_gt = collections.defaultdict(collections.Counter)   # filter name -> genotype class counts
    total = collections.Counter()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t")
            if f[6] in ("PASS", "."):
                continue
            keys = f[8].split(":")
            t, q = f[9].split(":"), f[10].rstrip("\n").split(":")
            bd, bvt, blt = keys.index("BD"), keys.index("BVT"), keys.index("BLT")
            if not (t[bd] == "TP" and q[bd] == "TP" and q[bvt] == "SNP"):
                continue
            names = f[6].split(";")
            total["filtered_true_snp"] += 1
            total["gt_" + q[blt]] += 1
            for n in names:
                by_filter[n] += 1
                by_gt[n][q[blt]] += 1
            if len(names) == 1:
                only[names[0]] += 1
    return total, by_filter, only, by_gt


def all_vs_pass(d):
    """Per sample and pooled recall/precision/F1 of the Filter=ALL and Filter=PASS rows of <sample>_hc.summary.csv."""
    out, pool = [], {}
    for s in SAMPLES:
        for r in csv.DictReader(open(happy_paths.path(d, f"{s}_hc", "summary.csv"))):
            if r["Filter"] not in ("ALL", "PASS"):
                continue
            tp, fn = int(r["TRUTH.TP"]), int(r["TRUTH.FN"])
            fp, unk = int(r["QUERY.FP"]), int(r["QUERY.UNK"])
            qtp = int(r["QUERY.TOTAL"]) - fp - unk
            for who in (s, "POOLED"):
                v = pool.setdefault((who, r["Type"], r["Filter"]), [0, 0, 0, 0])
                for i, x in enumerate((tp, fn, qtp, fp)):
                    v[i] += x
    for (who, t, f), (tp, fn, qtp, fp) in sorted(pool.items(), key=lambda x: (x[0][0] == "POOLED", x[0])):
        rec, prec = tp / (tp + fn), qtp / (qtp + fp)
        out.append(dict(Sample=who, Type=t, Rows=f, TP=tp, FN=fn, FP=fp, Recall=round(rec, 6),
                        Precision=round(prec, 6), F1=round(2 * rec * prec / (rec + prec), 6)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="results_multi")
    a = ap.parse_args()
    rows, pooled = [], [collections.Counter() for _ in range(4)]
    for s in SAMPLES:
        total, bf, only, bg = scan(happy_paths.path(a.dir if os.path.exists(f"{a.dir}/{s}_hc.vcf.gz") else a.dir + "/happy_records", f"{s}_hc", "vcf.gz"))
        for p, c in zip(pooled, (total, bf, only, {})):
            if c: p.update(c)
        pooled_gt = pooled[3]
        for n in bf:
            pooled_gt.update({(n, k): v for k, v in bg[n].items()})
        for n in sorted(bf):
            rows.append(dict(Sample=s, Filter=n, TrueSNPFiltered=total["filtered_true_snp"], WithThisFilter=bf[n],
                             OnlyThisFilter=only[n], HomAlt=bg[n]["homalt"], Het=bg[n]["het"], Other=sum(bg[n].values()) - bg[n]["homalt"] - bg[n]["het"]))
    for n in sorted(pooled[1]):
        g = pooled[3]
        rows.append(dict(Sample="POOLED", Filter=n, TrueSNPFiltered=pooled[0]["filtered_true_snp"], WithThisFilter=pooled[1][n],
                         OnlyThisFilter=pooled[2][n], HomAlt=g[(n, "homalt")], Het=g[(n, "het")],
                         Other=pooled[1][n] - g[(n, "homalt")] - g[(n, "het")]))
    with open(f"{a.dir}/hc_filter_analysis.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    avp = all_vs_pass(a.dir)
    with open(f"{a.dir}/hc_all_vs_pass.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(avp[0])); w.writeheader(); w.writerows(avp)
    print(f"{len(rows)} rows, {len(avp)} all-vs-pass rows")


if __name__ == "__main__":
    main()
