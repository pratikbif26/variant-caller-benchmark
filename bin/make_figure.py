#!/usr/bin/env python3
"""Figure for the 5-sample run: pooled F1 by caller with 95% block-bootstrap intervals, per-sample
points, and F1 by GIAB stratum (strata with at least 30 truth variants).

Usage: python bin/make_figure.py --dir results_run [--out figures/caller_comparison_5samples.png]
Reads <dir>/bootstrap_ci.csv (bin/bootstrap_ci.py) and <dir>/stratified_pooled.csv (bin/stratified_table.py).
"""
import argparse, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ORDER = ["DeepVariant", "Strelka2", "HaplotypeCaller", "HaplotypeCaller+BQSR"]
LABEL = {"DeepVariant": "DeepVariant", "Strelka2": "Strelka2", "HaplotypeCaller": "HaplotypeCaller\n(hard filters)",
         "HaplotypeCaller+BQSR": "HaplotypeCaller\n+ BQSR"}
COLOR = {"DeepVariant": "#0072B2", "Strelka2": "#E69F00", "HaplotypeCaller": "#009E73", "HaplotypeCaller+BQSR": "#CC79A7"}
MIN_TRUTH = 30


def read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def pooled_panel(ax, rows, vtype):
    callers = [c for c in ORDER if any(r["Caller"] == c for r in rows)]
    for i, c in enumerate(callers):
        for r in rows:
            if r["Caller"] != c or r["Type"] != vtype:
                continue
            f1 = float(r["F1"])
            if r["Sample"] == "POOLED":
                ax.errorbar(i, f1, yerr=[[f1 - float(r["F1_lo"])], [float(r["F1_hi"]) - f1]], fmt="o", color=COLOR[c],
                            ms=8, capsize=5, lw=2, zorder=3)
            else:
                ax.scatter(i + 0.22, f1, s=14, color=COLOR[c], alpha=0.45, zorder=2)
    ax.set_xticks(range(len(callers)))
    ax.set_xticklabels([LABEL[c] for c in callers], fontsize=8)
    ax.set_title(f"{vtype}s: pooled F1 over 5 samples", fontsize=10)
    ax.set_ylabel("F1")
    ax.grid(axis="y", alpha=0.3)


def strata_panel(ax, rows, vtype):
    callers = [c for c in ORDER if any(r["Caller"] == c for r in rows)]
    names = []
    for r in rows:
        if r["Type"] == vtype and r["TooFew"] == "False" and r["Stratum"] not in names:
            names.append(r["Stratum"])
    names.sort(key=lambda n: (n != "All (CDS +/-150)", n))
    w = 0.8 / len(callers)
    for j, c in enumerate(callers):
        for i, n in enumerate(names):
            m = [r for r in rows if r["Caller"] == c and r["Type"] == vtype and r["Stratum"] == n]
            if m:
                ax.scatter(i + (j - (len(callers) - 1) / 2) * w, float(m[0]["F1"]), s=38, color=COLOR[c], zorder=3,
                           label=LABEL[c].replace("\n", " ") if i == 0 else None)
    truth = {}
    for r in rows:
        if r["Type"] == vtype and r["Stratum"] in names:
            truth.setdefault(r["Stratum"], set()).add(r["TruthVariants"])
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([f"{n.replace('All (CDS +/-150)', 'All')}\n(n={'/'.join(sorted(truth[n], key=int))})" for n in names], fontsize=7, rotation=30, ha="right")
    ax.set_ylim(0.55, 1.0)
    ax.set_title(f"{vtype}s by stratum (strata with at least {MIN_TRUTH} truth variants)", fontsize=10)
    ax.set_ylabel("F1 (pooled counts)")
    ax.grid(axis="y", alpha=0.3)
    return ax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="results_bqsr")
    ap.add_argument("--out", default="figures/caller_comparison_5samples.png")
    a = ap.parse_args()
    ci, strata = read(f"{a.dir}/bootstrap_ci.csv"), read(f"{a.dir}/stratified_pooled.csv")
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    pooled_panel(axes[0][0], ci, "SNP")
    pooled_panel(axes[0][1], ci, "INDEL")
    strata_panel(axes[1][0], strata, "SNP")
    strata_panel(axes[1][1], strata, "INDEL")
    axes[1][1].legend(fontsize=7, loc="lower left", ncol=1, framealpha=0.9)
    n_boot = "10,000"
    fig.text(0.5, 0.005,
             "GIAB HG001-HG005 exome, chr20 only, CDS +/-150 bp inside the confident regions. Top: large dot with bar = F1 pooled over the 5 samples with a 95% interval\n"
             f"(percentile bootstrap, {n_boot} resamples of 1 Mb chr20 blocks within each sample); small dots = per-sample F1. Bottom: pooled hap.py counts, no intervals;\n"
             "n = pooled truth variants. HG002-HG005 come from one lab and HG002-HG004 are a family trio, so the pooled intervals understate the real uncertainty.",
             ha="center", va="bottom", fontsize=7)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(a.out, dpi=150)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
