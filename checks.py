"""Consistency checks for PMC10682873 that need no random-number generator.

Reads PMC10682873-mite-body-size.csv (sheet EscaperSurvival of Data S1) and compare.csv
(written by replay.py), prints numbered observations. Needs numpy and scipy.
"""

import csv
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC10682873-mite-body-size.csv", encoding="utf-8")))
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
for r in rows:
    r["sp"], r["f0"], r["f1"], r["rep"], r["row"] = (int(r[k]) for k in
        ("Species", "ParentalTreatment", "OffspringTreatment", "Replicate", "SheetRow"))
    r["size"] = float(r["FemaleSize"]) if r["FemaleSize"] != "" else None
SPECIES = {1: "P. persimilis (predator)", 2: "T. urticae (prey)"}


def decimals(text):
    return max(0, -Decimal(text).as_tuple().exponent)


def grp(sp, f0, f1, pred=lambda r: True):
    return [r for r in rows if (r["sp"], r["f0"], r["f1"]) == (sp, f0, f1) and r["size"] is not None and pred(r)]


print("1. Printed precision of FemaleSize, by group (rows, of which with more than 2 decimals)")
for sp in (1, 2):
    for f0, f1 in ((38, 38), (38, 32), (32, 32), (32, 38)):
        g = grp(sp, f0, f1)
        hi = [r for r in g if decimals(r["FemaleSize"]) > 2]
        reps = f"replicates {min(r['rep'] for r in hi)}-{max(r['rep'] for r in hi)}" if hi else "-"
        print(f"   species {sp} F0={f0} F1={f1}: {len(g)} rows, {len(hi)} with >2 decimals ({reps})")
print("   Every other FemaleSize in the workbook has at most 2 decimals. The 58 predator values with")
print("   more than 2 decimals are the reproduced ones (4 decimals); the 24 prey values have ~13 decimals.")

print("\n2. Which replicates carry the reproduced values")
ca = [r for r in cmp_rows if r["block"] == "a"]
cb = [r for r in cmp_rows if r["block"] == "b"]
print(f"   block a: {len(ca)} rows, sheet rows {ca[0]['SheetRow']}-{ca[-1]['SheetRow']}, replicates "
      f"{ca[0]['Replicate']}-{ca[-1]['Replicate']} of group F0=38, F1=38; stream draws "
      f"{ca[0]['stream_index']}-{ca[-1]['stream_index']} in order: "
      f"{all(int(r['stream_index']) == i for i, r in enumerate(ca))}")
idx_b = [int(r["stream_index"]) for r in cb]
displaced = [i for i, j in enumerate(idx_b) if j != 20 + i]
print(f"   block b: {len(cb)} rows = all of group F0=32, F1=38; draws are a permutation of 20-57: "
      f"{sorted(idx_b) == list(range(20, 58))}; {len(cb) - len(displaced)} in stream order, "
      f"{len(displaced)} displaced")
# a window ends where the draws seen so far are exactly the draws 20..20+i
spans, start = [], None
for i in range(len(cb)):
    if start is None and idx_b[i] != 20 + i:
        start = i
    if start is not None and sorted(idx_b[start:i + 1]) == list(range(20 + start, 20 + i + 1)):
        spans.append((start + 1, i + 1))
        start = None
print("   displaced windows (replicate ranges inside which the draws are shuffled): "
      + ", ".join(f"{a}-{b}" for a, b in spans))

print("\n3. Distribution of the reproduced blocks vs the other values of the same species")
a_vals = np.array([float(r["FemaleSize_published"]) for r in ca])
b_vals = np.array([float(r["FemaleSize_published"]) for r in cb])
other = np.array([r["size"] for r in rows if r["sp"] == 1 and decimals(r["FemaleSize"]) <= 2])
print(f"   block a: n=20 mean {a_vals.mean():.2f} SD {a_vals.std(ddof=1):.2f}   (rnorm(20, 1030, 30))")
print(f"   block b: n=38 mean {b_vals.mean():.2f} SD {b_vals.std(ddof=1):.2f}   (rnorm(38, 1000, 30))")
print(f"   other predator values (2 decimals): n={len(other)} mean {other.mean():.2f} SD {other.std(ddof=1):.2f}")
g3838 = grp(1, 38, 38)
real = [r["size"] for r in g3838 if r["rep"] <= 20 or r["rep"] == 41]
print(f"   group F0=38,F1=38: replicates 1-20 and 41 (2 decimals, n={len(real)}) mean {np.mean(real):.2f} "
      f"SD {np.std(real, ddof=1):.2f}; replicates 21-40 (4 decimals) mean {a_vals.mean():.2f} SD {a_vals.std(ddof=1):.2f}")

print("\n4. Means in the Results text (3.3) for predator body size, recomputed from the workbook")
def mean_ci(v):
    v = np.array(v, float)
    n, m = len(v), v.mean()
    h = stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n)
    return n, m, m - h, m + h
sp1 = [r for r in rows if r["sp"] == 1]
for f1, text in ((38, "1013.42 (1006.38-1020.49)"), (32, "1064.32 (1055.95-1072.69)")):
    n, m, lo, hi = mean_ci([r["size"] for r in sp1 if r["f1"] == f1])
    print(f"   F1={f1}, all rows: n={n} {m:.2f} ({lo:.2f}-{hi:.2f}); paper: {text}")
gen_rows = {int(r["SheetRow"]) for r in ca + cb}
n, m, lo, hi = mean_ci([r["size"] for r in sp1 if r["f1"] == 38 and r["row"] not in gen_rows])
print(f"   F1=38 without the 58 reproduced rows: n={n} {m:.2f} ({lo:.2f}-{hi:.2f})")
print("   The paper's F1=38 mean is the mean with the 58 reproduced values included.")

print("\n5. Sample sizes: text and Table 1 vs workbook")
for sp, nt in ((1, 152), (2, 206)):
    n_rows = sum(1 for r in rows if r["sp"] == sp)
    n_sz = sum(1 for r in rows if r["sp"] == sp and r["size"] is not None)
    print(f"   {SPECIES[sp]}: paper n={nt} (Table 1 body-size df {nt - 4}); workbook rows {n_rows}, "
          f"with FemaleSize {n_sz} (df {n_sz - 4})")
blank = [(r["row"], r["rep"]) for r in rows if r["size"] is None]
print(f"   rows with blank FemaleSize: {blank}")

print("\n6. Table 1, 'Body size' rows (two-way model, dummy-coded, reference F0=F1=32), refitted")
paper = {1: {"F0": (10.4625, 1.39), "F1": (-58.1789, -7.63), "F0*F1": (12.4299, 1.17)},
         2: {"F0": (-3.0577, -0.25), "F1": (11.9708, 0.97), "F0*F1": (66.5174, 3.92)}}
for sp in (1, 2):
    d = [r for r in rows if r["sp"] == sp and r["size"] is not None]
    y = np.array([r["size"] for r in d])
    x0 = np.array([r["f0"] == 38 for r in d], float)
    x1 = np.array([r["f1"] == 38 for r in d], float)
    X = np.c_[np.ones(len(d)), x0, x1, x0 * x1]
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    df = len(d) - 4
    s2 = ((y - X @ beta) ** 2).sum() / df
    se = np.sqrt(s2 * np.diag(np.linalg.inv(X.T @ X)))
    for k, name in ((1, "F0"), (2, "F1"), (3, "F0*F1")):
        pb, pt = paper[sp][name]
        print(f"   {SPECIES[sp]} {name}: workbook beta {beta[k]:.4f} t {beta[k] / se[k]:.2f} (df {df}); "
              f"paper beta {pb} t {pt}")

print("\n7. Long decimals in 'Food consumption' are simple fractions; those in FemaleSize are not")
fc = [r["Food consumption"] for r in rows if r["Food consumption"] != "" and decimals(r["Food consumption"]) > 3]
fr = [t for t in fc if abs(float(Fraction(t).limit_denominator(12)) - float(t)) < 1e-9]
print(f"   Food consumption values with >3 decimals: {len(fc)}, of which equal to k/d with d<=12: {len(fr)}")
fs = [r["FemaleSize"] for r in rows if r["FemaleSize"] != "" and decimals(r["FemaleSize"]) > 4]
fr2 = [t for t in fs if abs(float(Fraction(t).limit_denominator(12)) - float(t)) < 1e-9]
print(f"   FemaleSize values with >4 decimals: {len(fs)}, of which equal to k/d with d<=12: {len(fr2)}")

print("\n8. Prey values with ~13 decimals (group F0=38, F1=38, replicates 41-64), not reproduced")
pv = [r for r in grp(2, 38, 38) if decimals(r["FemaleSize"]) > 4]
v = np.array([r["size"] for r in pv])
rest = np.array([r["size"] for r in grp(2, 38, 38) if decimals(r["FemaleSize"]) <= 4])
print(f"   {len(pv)} values, sheet rows {pv[0]['row']}-{pv[-1]['row']}, replicates "
      f"{min(r['rep'] for r in pv)}-{max(r['rep'] for r in pv)}; mean {v.mean():.2f} SD {v.std(ddof=1):.2f}; "
      f"replicates 1-40 (2 decimals, n={len(rest)}) mean {rest.mean():.2f} SD {rest.std(ddof=1):.2f}")
print("   See screen/ for the rngdetect output on these 24 values (no generator in the index matches).")
