import csv, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAMES = {"HG001_dv": "DeepVariant", "HG001_st": "Strelka2", "HG001_hc": "HaplotypeCaller\n(hard filters)"}
ORDER = ["DeepVariant", "Strelka2", "HaplotypeCaller\n(hard filters)", "HaplotypeCaller\n(unfiltered)"]

def wilson(k, n, z=1.96):
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)

def parse(r, label):
    tp, tot = float(r["TRUTH.TP"]), float(r["TRUTH.TOTAL"])
    fp, prec = float(r["QUERY.FP"]), float(r["METRIC.Precision"])
    n = fp / (1 - prec) if prec < 1 else 0
    return dict(label=label, type=r["Type"], rec=tp / tot, prec=prec,
                f1=float(r["METRIC.F1_Score"]),
                rci=wilson(tp, tot), pci=wilson(prec * n, n))

data = []
for r in csv.DictReader(open("results_callers/summary.csv")):
    if r["Filter"] == "PASS":
        data.append(parse(r, NAMES[r["Caller"]]))
for r in csv.DictReader(open("results_callers/HG001_hc.summary.csv")):
    if r["Filter"] == "ALL":
        data.append(parse(r, ORDER[3]))

fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
for ax, t in zip(axes, ["SNP", "INDEL"]):
    d = {x["label"]: x for x in data if x["type"] == t}
    for i, name in enumerate(ORDER):
        x = d[name]
        for off, key, ci, col, lab in [(-0.12, "rec", "rci", "#4C78A8", "Recall"),
                                        (0.12, "prec", "pci", "#F58518", "Precision")]:
            v = x[key]; lo, hi = x[ci]
            ax.errorbar(i + off, v, yerr=[[v - lo], [hi - v]], fmt="o", color=col,
                        capsize=3, label=lab if i == 0 else None)
        ax.text(i, 1.035, f"F1 {x['f1']:.3f}", ha="center", fontsize=9)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels(ORDER, fontsize=8)
    ax.set_title(f"{t}s", pad=18)
    ax.set_ylim(0.5, 1.0)
    ax.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("Recall / precision (95% CI)")
axes[0].legend(loc="lower left")
fig.suptitle("Variant caller comparison: GIAB HG001 exome, chr20 coding regions (one sample)", y=1.02)
fig.savefig("figures/caller_comparison_chr20.png", dpi=200, bbox_inches="tight")
print("saved figures/caller_comparison_chr20.png")
