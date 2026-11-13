"""Regenerate the L/H ratios above 54.99 in Supplementary Data 1 of PMC10979276 from R's set.seed(10); rnorm().

Paper: "SECRET AGENT O-GlcNAcylates Hundreds of Proteins Involved in Diverse Cellular Processes in
Arabidopsis", Shrestha, Karunadasa, Grismer, Reyes, Xu. Molecular & Cellular Proteomics 23(4), 100732 (2024).
https://doi.org/10.1016/j.mcpro.2024.100732

Supplementary Data 1 (mmc1.csv, copied here as supplementary_data_1.csv) lists 72 O-GlcNAc peptides with a
"Median.L.H.Int" ratio for each of two replicates, F1 and F2. In each column, every cell above 54.99 equals

    100 + 20 * z        (z = R's rnorm() stream after set.seed(10), printed to 10 significant digits)

and the cells at or below 54.99 are short numbers that are not in that stream. One draw is taken per row, so a
draw whose row holds a small ratio is not used. The draws are taken in four row blocks (positions are 0-based):

    column  sheet rows  stream position of the first row
    F1      2-56        0     (positions 0-54)
    F1      57-73       0     (the head of F1's stream again)
    F2      2-59        55    (positions 55-112, straight after F1's)
    F2      60-73       55    (the head of F2's stream again)

R's generator is the Mersenne Twister with R's own scrambling of the seed and its inversion method for
rnorm(); both are implemented here with NumPy's raw 32-bit MT19937 words, so no R is needed. replay.R does the
same in base R.

Run:  python replay.py     (needs only numpy; writes compare.csv; exits non-zero if any cell above 54.99 differs)
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "supplementary_data_1.csv"
SEED, N_DRAWS = 10, 113
MEAN, SD = 100.0, 20.0
THRESHOLD = 54.99          # "Ratios (L/H) values over 54.99 ... are imputed" (Supplementary Data 2, sheet "Plotted using R")
COLS = {"F1": "Median.L.H.Int.F1", "F2": "Median.L.H.Int.F2"}
# (column, first sheet row, last sheet row, stream position of the first row); the sheet's header is row 1
SEGMENTS = [("F1", 2, 56, 0), ("F1", 57, 73, 0), ("F2", 2, 59, 55), ("F2", 60, 73, 55)]


def r_unif(seed, n):
    """R: set.seed(seed); runif(n)  (Mersenne Twister, R's default RNGkind)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                      # R's initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                     # word 0 is R's position counter, words 1-624 the key
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}
    u = bg.random_raw(n) * 2.3283064365386963e-10          # R: 32-bit word * 2^-32
    u = np.where(u <= 0.0, 0.5 * 2.328306437080797e-10, u)  # R's fixup() keeps u inside (0, 1)
    return np.where(1.0 - u <= 0.0, 1.0 - 0.5 * 2.328306437080797e-10, u)


def qnorm(p):
    """Wichura's AS241 (PPND16), the algorithm behind R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                        + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) / \
            (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
                 + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
              + 42.313330701600911252) * r + 1.0)
    r = math.sqrt(-math.log(min(p, 1.0 - p)))
    if r <= 5.0:
        r -= 1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                   + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                + 4.6303378461565452959) * r + 1.42343711074968357734) / \
            (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                 + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
              + 2.05319162663775882187) * r + 1.0)
    else:
        r -= 5.0
        val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                   + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                + 5.4637849111641143699) * r + 6.6579046435011037772) / \
            (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                 + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
              + 0.59983220655588793769) * r + 1.0)
    return -val if q < 0 else val


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (inversion: two uniforms per normal, BIG = 2^27)."""
    u = r_unif(seed, 2 * n)
    big = 134217728.0
    v = np.floor(big * u[0::2]) + u[1::2]
    return np.array([qnorm(x / big) for x in v])


def draws():
    """The 113 draws, 100 + 20 * z, in stream order."""
    return MEAN + SD * r_rnorm(SEED, N_DRAWS)


def load():
    """Sheet row -> the CSV row (the paper's column names), as text."""
    with open(DATA, newline="", encoding="utf-8") as f:
        return {i + 2: r for i, r in enumerate(csv.DictReader(f))}


def position(col, row):
    """Stream position of the draw taken for this cell."""
    for c, r0, r1, p0 in SEGMENTS:
        if c == col and r0 <= row <= r1:
            return p0 + row - r0
    raise KeyError((col, row))


def fmt10(x):
    """The generator's value as printed in the sheet: 10 significant digits, trailing zeros dropped."""
    return float(f"{x:.10g}")


def main():
    g = draws()
    rows = load()
    out, tally = [], {"F1": [0, 0, 0], "F2": [0, 0, 0]}
    for r in sorted(rows):
        if r > 73:
            continue                                         # rows 74-88 are control peptides
        rec = {"sheet_row": r, "Acc..": rows[r]["Acc.."], "DB.Peptide sequence": rows[r]["DB.Peptide sequence"],
               "Linkage": rows[r]["Linkage"]}
        for col, name in COLS.items():
            pub_text = rows[r][name]
            pub = float(pub_text)
            if pub > THRESHOLD:
                gen = float(g[position(col, r)])
                ok = fmt10(gen) == pub
                tally[col][0] += ok
                tally[col][1] += 1
                d = pub - gen
                rec.update({f"{name}_published": pub_text, f"{name}_generated": repr(gen),
                            f"{name}_diff": "0" if d == 0 else f"{d:.2e}"})
            else:
                tally[col][2] += 1                           # a short ratio at or below 54.99: not replaced
                rec.update({f"{name}_published": pub_text, f"{name}_generated": "", f"{name}_diff": ""})
        out.append(rec)
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    ok = n = 0
    for col, (k, m, short) in tally.items():
        print(f"{col}: {k} of {m} cells above {THRESHOLD} reproduced; {short} cells at or below {THRESHOLD} "
              f"are not in the stream and are not claimed")
        ok += k
        n += m
    print(f"\n{ok} of {n} cells above {THRESHOLD} reproduced by set.seed({SEED}); 100 + 20 * rnorm(), "
          f"to 10 significant digits.")
    return 0 if ok == n and n > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
