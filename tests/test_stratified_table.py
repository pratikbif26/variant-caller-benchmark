"""Known-answer test for bin/stratified_table.py. Run: python tests/test_stratified_table.py"""
import csv, os, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))
import stratified_table as s

HEAD = ["Type", "Subtype", "Subset", "Filter", "TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TP", "QUERY.FP"]


def write(d, name, rows):
    os.makedirs(f"{d}/{name}")
    with open(f"{d}/{name}/{name}.extended.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(HEAD); w.writerows(rows)


def test_pooled_known_answer():
    with tempfile.TemporaryDirectory() as d:
        # two samples, one caller; stratum StratA: 40 + 10 truth SNPs, 36 + 9 TP, 4 + 1 FN, 3 FP in total
        write(d, "S1_dv", [("SNP", "*", "*", "PASS", 100, 90, 10, 90, 5), ("SNP", "*", "StratA", "PASS", 40, 36, 4, 36, 2),
                           ("SNP", "*", "StratA", "ALL", 40, 1, 1, 1, 1), ("SNP", "*", "TS_boundary", "PASS", 9, 9, 0, 9, 0),
                           ("SNP", "C1_5", "StratA", "PASS", 7, 7, 0, 7, 0)])
        write(d, "S2_dv", [("SNP", "*", "*", "PASS", 50, 45, 5, 45, 5), ("SNP", "*", "StratA", "PASS", 10, 9, 1, 9, 1),
                           ("INDEL", "*", "StratA", "PASS", 20, 10, 10, 10, 0)])
        rows = {(r["Stratum"], r["Type"]): r for r in s.pool(d)}
    a = rows[("StratA", "SNP")]
    assert (a["TruthVariants"], a["TP"], a["FN"], a["FP"]) == (50, 45, 5, 3) and not a["TooFew"]
    assert abs(a["Recall"] - 0.9) < 1e-12 and abs(a["Precision"] - 45 / 48) < 1e-12
    assert abs(a["F1"] - 2 * 0.9 * (45 / 48) / (0.9 + 45 / 48)) < 1e-12
    assert rows[("StratA", "INDEL")]["TooFew"]                 # 20 truth variants < 30
    assert rows[("All (CDS +/-150)", "SNP")]["TruthVariants"] == 150
    assert ("TS_boundary", "SNP") not in rows                  # target-region subsets are skipped


if __name__ == "__main__":
    test_pooled_known_answer(); print("ok test_pooled_known_answer")
