"""Known-answer tests for bin/bootstrap_ci.py. Run: python tests/test_bootstrap_ci.py"""
import gzip, os, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))
import bootstrap_ci as b

NB = 8


def counts(tpt=0, fn=0, tpq=None, fp=0):
    """Counts spread evenly over NB blocks (arrays of shape (NB, 4))."""
    a = np.zeros((NB, 4)); a[:, 0] = tpt; a[:, 1] = fn; a[:, 2] = tpt if tpq is None else tpq; a[:, 3] = fp
    return a


def data_for(dv, st, hc):
    z = counts()
    return {"S1": {c: {"SNP": x, "INDEL": z} for c, x in (("dv", dv), ("st", st), ("hc", hc))}}


def test_all_tp():
    ci_rows, _ = b.bootstrap(data_for(counts(5), counts(5), counts(5)), B=200, seed=1)
    r = [x for x in ci_rows if x["Sample"] == "S1" and x["Type"] == "SNP"][0]
    assert (r["Recall"], r["Precision"], r["F1"]) == (1.0, 1.0, 1.0)
    assert all(abs(r[k] - 1.0) < 1e-12 for k in ("Recall_lo", "Recall_hi", "F1_lo", "F1_hi"))   # zero-width


def test_known_point_values():
    # per block: 8 TP, 2 FN, 2 FP  ->  recall 0.8, precision 0.8, F1 0.8
    ci_rows, _ = b.bootstrap(data_for(counts(8, 2, 8, 2), counts(5), counts(5)), B=200, seed=1)
    r = [x for x in ci_rows if x["Sample"] == "S1" and x["Caller"] == "DeepVariant" and x["Type"] == "SNP"][0]
    assert (r["TP"], r["FN"], r["FP"]) == (64, 16, 16)
    assert abs(r["Recall"] - 0.8) < 1e-12 and abs(r["Precision"] - 0.8) < 1e-12 and abs(r["F1"] - 0.8) < 1e-12
    assert abs(r["F1_lo"] - 0.8) < 1e-12 and abs(r["F1_hi"] - 0.8) < 1e-12   # identical blocks: same ratio every resample


def test_paired_identical_callers_diff_zero():
    x = counts(3, 1, 3, 1); x[0] += 5      # uneven blocks so resampling varies
    _, d = b.bootstrap(data_for(x, x, x), B=200, seed=1)
    for r in [r for r in d if r["Type"] == "SNP"]:   # INDEL has no variants here: undefined (nan)
        assert r["F1_diff"] == 0 and abs(r["lo"]) < 1e-12 and abs(r["hi"]) < 1e-12 and r["interval_includes_0"]


def test_same_seed_same_result():
    x = counts(3, 1, 3, 1); x[0] += 5
    a = b.bootstrap(data_for(x, counts(2, 2), counts(1, 3)), B=200, seed=7)
    c = b.bootstrap(data_for(x, counts(2, 2), counts(1, 3)), B=200, seed=7)
    assert repr(a) == repr(c)   # repr: INDEL rows are nan (no variants), and nan != nan


def test_parse_happy():
    rec = [  # POS, FILTER, TRUTH BD,BVT, QUERY BD,BVT
        (500, "PASS", "TP,SNP", "TP,SNP"),
        (1_500_000, "PASS", "FN,SNP", ".,NOCALL"),
        (1_600_000, "PASS", ".,NOCALL", "FP,INDEL"),
        (2_500_000, "LowQual", "TP,SNP", "TP,SNP"),      # filtered match counts as FN
        (3_500_000, "PASS", "UNK,SNP", "UNK,SNP"),       # ignored
    ]
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "x.vcf.gz")
        with gzip.open(p, "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n")
            for pos, flt, t, q in rec:
                fh.write(f"20\t{pos}\t.\tA\tC\t.\t{flt}\t.\tBD:BVT\t{t.replace(',', ':')}\t{q.replace(',', ':')}\n")
        x = b.parse_happy(p, block=1_000_000, nblocks=4)
    assert x["SNP"][0].tolist() == [1, 0, 1, 0]
    assert x["SNP"][1].tolist() == [0, 1, 0, 0]
    assert x["SNP"][2].tolist() == [0, 1, 0, 0]
    assert x["INDEL"][1].tolist() == [0, 0, 0, 1]
    assert x["SNP"][3].tolist() == [0, 0, 0, 0]


def test_bqsr_pair_only_when_present():
    d = data_for(counts(8, 2, 8, 2), counts(5), counts(5))
    _, diff = b.bootstrap(d, B=100, seed=1)
    assert not any("BQSR" in r["Comparison"] for r in diff)          # no hq caller -> pair skipped
    d["S1"]["hq"] = {"SNP": counts(9, 1, 9, 1), "INDEL": counts()}
    _, diff = b.bootstrap(d, B=100, seed=1)
    r = [x for x in diff if x["Type"] == "SNP" and x["Comparison"] == "HaplotypeCaller+BQSR - HaplotypeCaller" and x["Sample"] == "S1"][0]
    f1 = lambda tp, fn, fp: 2 * (tp / (tp + fp)) * (tp / (tp + fn)) / ((tp / (tp + fp)) + (tp / (tp + fn)))
    assert abs(r["F1_diff"] - (f1(72, 8, 8) - 1.0)) < 1e-12


if __name__ == "__main__":
    for n, f in list(globals().items()):
        if n.startswith("test_"):
            f(); print("ok", n)
