"""Regenerate 58 FemaleSize values of PMC10682873 from R's set.seed(123); rnorm().

Paper: "Parental exposure to heat waves improves offspring reproductive investment in
Tetranychus urticae (Acari: Tetranychidae), but not in its predator, Phytoseiulus persimilis
(Acari: Phytoseiidae)", Ecology and Evolution 13(11), 2023. https://doi.org/10.1002/ece3.10748

The supplementary workbook (Data S1, ECE3-13-e10748-s001.xlsx, sheet EscaperSurvival, column
FemaleSize "Perimeter of the idiosoma", in um) is transcribed in PMC10682873-mite-body-size.csv.
This script regenerates, with NumPy only:

    set.seed(123)
    a <- rnorm(20, 1030, 30)    # Phytoseiulus persimilis, F0 = 38, F1 = 38, replicates 21-40
    b <- rnorm(38, 1000, 30)    # Phytoseiulus persimilis, F0 = 32, F1 = 38, replicates 1-38

as one stream (b continues where a stops), rounded to 4 decimals. Block a is in stream order.
Block b holds the same 38 draws, 21 of them in stream order and 17 displaced inside short
windows of rows; STREAM_INDEX_B below lists, for each row of block b, which draw it holds.
That list was read off the published values (it is not predicted); checks.py shows that it is a
permutation of 0-37 and that the 38 values are exactly the 38 draws.

R's generator is implemented here from its documented algorithm (set.seed scrambling,
Mersenne Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R`
gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC10682873-mite-body-size.csv"
TOL = 0.5e-4          # half the printed rounding step (4 decimals)


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
rs = r_set_seed(123)
draw_a = 1030.0 + 30.0 * rnorm_std(rs, 20)     # rnorm(20, 1030, 30)
draw_b = 1000.0 + 30.0 * rnorm_std(rs, 38)     # rnorm(38, 1000, 30)

# Block b: the draw (0-37) held by each row, replicates 1-38 of (Species 1, F0 32, F1 38).
STREAM_INDEX_B = [0, 1, 2, 9, 3, 6, 5, 7, 10, 4, 8, 11, 12, 13, 14, 17, 19, 15, 18, 16, 20, 23, 22,
                  21, 24, 25, 26, 27, 28, 29, 30, 31, 33, 32, 34, 36, 35, 37]

# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
sel_a = [r for r in rows if (r["Species"], r["ParentalTreatment"], r["OffspringTreatment"]) == ("1", "38", "38")
         and 21 <= int(r["Replicate"]) <= 40]
sel_b = [r for r in rows if (r["Species"], r["ParentalTreatment"], r["OffspringTreatment"]) == ("1", "32", "38")]
assert len(sel_a) == 20 and len(sel_b) == 38 and len(STREAM_INDEX_B) == 38

out, tally = [], {"a": [0, 0, 0], "b": [0, 0, 0]}     # reproduced, claimed, in stream order
for blk, sel, idx in (("a", sel_a, list(range(20))), ("b", sel_b, STREAM_INDEX_B)):
    gen = draw_a if blk == "a" else draw_b
    for k, (r, j) in enumerate(zip(sel, idx)):
        pub, g = float(r["FemaleSize"]), float(gen[j])
        d = pub - g
        ok = abs(d) <= TOL
        t = tally[blk]
        t[0] += ok
        t[1] += 1
        t[2] += (j == k)
        out.append({"block": blk, "SheetRow": r["SheetRow"], "Species": r["Species"],
                    "ParentalTreatment": r["ParentalTreatment"], "OffspringTreatment": r["OffspringTreatment"],
                    "Replicate": r["Replicate"], "stream_index": (0 if blk == "a" else 20) + j,
                    "FemaleSize_published": r["FemaleSize"], "FemaleSize_generated": repr(g),
                    "FemaleSize_diff": "0" if d == 0 else f"{d:.2e}"})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

ok_a, n_a, ord_a = tally["a"]
ok_b, n_b, ord_b = tally["b"]
print(f"block a (rnorm(20, 1030, 30), draws 0-19): {ok_a} of {n_a} reproduced, {ord_a} in stream order")
print(f"block b (rnorm(38, 1000, 30), draws 20-57): {ok_b} of {n_b} reproduced, {ord_b} in stream order, "
      f"{n_b - ord_b} displaced")
ok, n = ok_a + ok_b, n_a + n_b
print(f"\n{ok} of {n} claimed values reproduced.")
sys.exit(0 if ok == n else 1)
