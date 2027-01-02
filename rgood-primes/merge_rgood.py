"""Merge the staged r-good TSV files into rgood_1000.tsv."""
import csv, os

BASE = os.path.dirname(os.path.abspath(__file__))
files = ["rgood_600.tsv", "rgood_700.tsv", "rgood_1000_tail.tsv"]
rows = {}
for fn in files:
    with open(os.path.join(BASE, fn), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows[(int(row["r"]), int(row["m"]))] = row
with open(os.path.join(BASE, "rgood_971_fix.tsv"), encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        rows[(int(row["r"]), int(row["m"]))] = row
out = os.path.join(BASE, "rgood_1000.tsv")
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["r", "m", "samples", "missing", "first_missing", "completion_N"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    for key in sorted(rows):
        w.writerow(rows[key])
print("wrote", out, "rows", len(rows))
