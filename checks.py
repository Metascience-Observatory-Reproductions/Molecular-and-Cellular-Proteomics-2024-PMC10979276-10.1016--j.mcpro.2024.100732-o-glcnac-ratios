"""Consistency checks on Supplementary Data 1 of PMC10979276 that need no random-number generator beyond replay.py.

Run:  python checks.py     (needs numpy and scipy; items 7 and 8 also use sources/, which is not committed)
"""
import csv
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import replay

HERE = Path(__file__).resolve().parent
rows = replay.load()
OGN = {r: v for r, v in rows.items() if v["Linkage"] == "O-GlcNAc"}
CTL = {r: v for r, v in rows.items() if v["Linkage"] == "Control"}
g = replay.draws()
failures = []


def say(n, title):
    print(f"\n{n}. {title}")


def expect(ok, text):
    print(f"   {'ok ' if ok else 'BAD'} {text}")
    if not ok:
        failures.append(text)


cells = {}                                  # (column, sheet row) -> (published text, value)
for col, name in replay.COLS.items():
    for r, v in OGN.items():
        cells[(col, r)] = (v[name], float(v[name]))
above = {k: c for k, c in cells.items() if c[1] > replay.THRESHOLD}
below = {k: c for k, c in cells.items() if c[1] <= replay.THRESHOLD}

say(1, "The split at 54.99")
for col in replay.COLS:
    a = [c[1] for k, c in above.items() if k[0] == col]
    b = [c[1] for k, c in below.items() if k[0] == col]
    print(f"   {col}: {len(a)} cells above 54.99 (smallest {min(a):.4f}, largest {max(a):.4f}); "
          f"{len(b)} at or below (smallest {min(b)}, largest {max(b)})")
    dec = Counter(len(c[0].split(".")[1]) if "." in c[0] else 0 for k, c in cells.items() if k[0] == col and k in below)
    print(f"      decimals of the {len(b)} small cells: {dict(sorted(dec.items()))}")
expect(len(above) == 113 and len(below) == 31, "113 of the 144 O-GlcNAc cells are above 54.99, 31 are not")
expect(all(len(c[0].replace('.', '')) >= 8 for c in above.values()), "every cell above 54.99 has 8 to 10 digits")
expect(all(len(c[0].replace('.', '')) <= 5 for c in below.values()), "every cell at or below 54.99 has at most 5 digits")
ctl = [float(v[n]) for v in CTL.values() for n in replay.COLS.values()]
print(f"   the 15 control peptides: {len(ctl)} ratios between {min(ctl)} and {max(ctl)}, "
      f"at most {max(len(v.split('.')[1]) for r in CTL.values() for v in (r['Median.L.H.Int.F1'], r['Median.L.H.Int.F2']))} decimals")

say(2, "Every cell above 54.99 equals a draw at the row's own stream position")
bad = [(k, c[0]) for k, c in above.items() if replay.fmt10(float(g[replay.position(*k)])) != c[1]]
expect(not bad, f"113 of 113 cells equal 100 + 20 * rnorm() at 10 significant digits ({len(bad)} differ)")
worst = max(abs(c[1] - g[replay.position(*k)]) for k, c in above.items())
print(f"   largest |published - generated| = {worst:.2e} (half the last printed digit: 5e-9 below 100, 5e-8 from 100 up)")
used = {replay.position(*k) for k in above}
print(f"   {len(used)} of the {len(g)} stream positions (0-112) are printed somewhere; {len(g) - len(used)} are not")

say(3, "The same draw is printed for different peptides")
for col, name in replay.COLS.items():
    vals = defaultdict(list)
    for (c, r), cell in above.items():
        if c == col:
            vals[cell[0]].append(r)
    rep = {v: rs for v, rs in vals.items() if len(rs) > 1}
    extra = sum(len(rs) - 1 for rs in rep.values())
    print(f"   {col}: {sum(len(r) for r in vals.values())} cells, {len(vals)} distinct values; "
          f"{len(rep)} values appear twice ({extra} repeated cells)")
    first = sorted(rep.items(), key=lambda kv: kv[1])[0]
    r1, r2 = first[1][:2]
    print(f"      for example {first[0]} at {OGN[r1]['Acc..']} {OGN[r1]['DB.Peptide sequence']} (row {r1}) "
          f"and {OGN[r2]['Acc..']} {OGN[r2]['DB.Peptide sequence']} (row {r2})")
    expect(all(replay.position(col, rs[0]) == replay.position(col, rs[1]) for rs in rep.values()),
           f"{col}: each repeated value is the same stream position in both row blocks")

say(4, "Distribution of the printed draws")
for col in replay.COLS:
    a = [c[1] for k, c in above.items() if k[0] == col]
    print(f"   {col}: n = {len(a)}, mean {st.mean(a):.1f}, SD {st.stdev(a):.1f} (a normal distribution with mean 100 and "
          f"SD 20 has about 1.2% of its mass below 54.99)")

say(5, "Two numbers quoted in the paper's text against the sheet")
for acc, pep, quote in (("AT3G13460.1", "YSDVQRPVSGSGVASSYSK", "Fig. 2C and Results: ECT2, F1 L/H = 156, F2 L/H = 199"),
                        ("AT5G62690.1", "EILHIQGGQCGNQIGAK", "Fig. 2B and Results: TUB2, F1 L/H = 1.09, F2 L/H = 1.07")):
    r = next(r for r, v in rows.items() if v["Acc.."] == acc and v["DB.Peptide sequence"] == pep)
    v = rows[r]
    print(f"   {quote}")
    print(f"      sheet row {r}, {acc} {pep}: F1 = {v['Median.L.H.Int.F1']}, F2 = {v['Median.L.H.Int.F2']}"
          + ("  (both cells are draws)" if ("F1", r) in above and ("F2", r) in above else ""))
print("   largest value in either column of the sheet: "
      f"{max(c[1] for c in cells.values()):.2f}; the quoted 156 and 199 are not in the sheet")
other = [(r, v) for r, v in rows.items() if v["Median.L.H.Int.F1"] == "1.09" and v["Median.L.H.Int.F2"] == "1.07"]
for r, v in other:
    print(f"   the pair 1.09 / 1.07 is on row {r}: {v['Acc..']} {v['DB.Peptide sequence']} ({v['Linkage']})")

say(6, "Counts quoted in the paper")
genes = {v["Acc.."].rsplit(".", 1)[0] for v in OGN.values()}
cgenes = {v["Acc.."].rsplit(".", 1)[0] for v in CTL.values()}
print(f"   O-GlcNAc rows: {len(OGN)}; distinct proteins (accession without the isoform number): {len(genes)}; "
      f"distinct accessions with the isoform number: {len({v['Acc..'] for v in OGN.values()})}")
print(f"   control rows: {len(CTL)}; distinct proteins: {len(cgenes)}")
print("   the Results say: 'we quantified 72 O-GlcNAc peptides from 57 proteins detected in both replicates' and "
      "'Apart from TUB2, 12 other housekeeping proteins'")
expect(len(OGN) == 72, "72 O-GlcNAc peptides in the sheet")
expect(len({v["Acc.."] for v in OGN.values()}) == 57, "57 distinct O-GlcNAc accessions (with isoform number), as in the Results")
expect(len(cgenes) == 13, "13 distinct control proteins (TUB2 and 12 others), as in the Results")

say(7, "Fig. 2D is plotted from these cells (needs fig2d_points.csv)")
pts_file = HERE / "fig2d_points.csv"
if pts_file.exists():
    from scipy.optimize import linear_sum_assignment, minimize
    pts = [r for r in csv.DictReader(open(pts_file)) if r["role"] == "point"]
    orange = np.array([[float(r["x_pt"]), -float(r["y_pt"])] for r in pts if r["colour"] == "orange"])
    blue = np.array([[float(r["x_pt"]), -float(r["y_pt"])] for r in pts if r["colour"] == "blue"])
    f1 = np.log10([float(v["Median.L.H.Int.F1"]) for v in OGN.values()])
    f2 = np.log10([float(v["Median.L.H.Int.F2"]) for v in OGN.values()])
    c1 = np.log10([float(v["Median.L.H.Int.F1"]) for v in CTL.values()])
    c2 = np.log10([float(v["Median.L.H.Int.F2"]) for v in CTL.values()])

    def dist(p, xy, l1, l2):
        a, b, c, d = p
        return np.hypot(xy[:, 0][:, None] - (a + b * l1)[None, :], xy[:, 1][:, None] - (c + d * l2)[None, :])

    def cost(p):
        r, c = linear_sum_assignment(dist(p, orange, f1, f2))
        return dist(p, orange, f1, f2)[r, c].sum()

    best = min((minimize(cost, [363.5, b0, -535.8, d0], method="Nelder-Mead",
                         options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 6000}) for b0 in (78, 80, 82) for d0 in (82, 84, 86)),
               key=lambda r: r.fun)
    a, b, c, d = best.x
    D = dist(best.x, orange, f1, f2)
    r, cc = linear_sum_assignment(D)
    print(f"   {len(orange)} orange points in the figure, {len(OGN)} O-GlcNAc rows. Axes fitted as position = a + b * log10(ratio): "
          f"x: {b:.2f} pt per decade, y: {d:.2f} pt per decade")
    print(f"   each orange point assigned to one row (F1, F2): largest distance {D[r, cc].max():.3f} pt "
          f"(the PDF stores coordinates to about 0.01 pt)")
    expect(len(set(cc)) == 72 and D[r, cc].max() < 0.05, "72 of 72 orange points sit at a row's (F1, F2) pair")
    D2 = dist(best.x, blue, c1, c2)
    r2, cc2 = linear_sum_assignment(D2)
    print(f"   {len(blue)} blue points vs {len(CTL)} control rows with the same axes: largest distance {D2[r2, cc2].max():.3f} pt")
    expect(len(set(cc2)) == 15 and D2[r2, cc2].max() < 0.05, "15 of 15 blue points sit at a control row's (F1, F2) pair")
    n_draw = sum(1 for i, (rr) in enumerate(OGN) if ("F1", rr) in above and ("F2", rr) in above)
    n_any = sum(1 for rr in OGN if ("F1", rr) in above or ("F2", rr) in above)
    print(f"   of the 72 plotted O-GlcNAc points, {n_any} have at least one coordinate that is a draw "
          f"and {n_draw} have both")
else:
    print("   skipped: fig2d_points.csv is missing (run extract_fig2d.py with the article PDF in sources/)")

say(8, "Supplementary Data 2 (sources/mmc2.xlsx), sheet 'Plotted using R'")
mmc2 = HERE / "sources" / "mmc2.xlsx"
if mmc2.exists():
    import openpyxl
    wb = openpyxl.load_workbook(mmc2, read_only=True, data_only=True)
    ws = wb["Plotted using R"]
    first = ws["A1"].value
    print(f"   cell A1: {first!r}")
    hdr = [c.value for c in next(ws.iter_rows(min_row=3, max_row=3))]
    ix = hdr.index("RatioLightToHeavy.x")
    vals = [r[ix] for r in ws.iter_rows(min_row=4, values_only=True) if isinstance(r[ix], (int, float))]
    big = [v for v in vals if v > 54.99]
    print(f"   RatioLightToHeavy.x: {len(vals)} ratios, {len(big)} above 54.99; "
          f"{sum(1 for v in big if len(repr(v).split('.')[1]) <= 4)} of those above 54.99 have 4 or fewer decimals"
          f"; smallest {min(big):.2f}, largest {max(big):.2f}, mean {st.mean(big):.1f}")
    expect("54.99" in str(first) and "100" in str(first), "cell A1 states the 54.99 cut and the 100 +- 20 draws")
else:
    print("   skipped: sources/mmc2.xlsx is missing (Supplementary Data 2, from the PMC Open Access bucket)")

print("\n" + ("all expectations met" if not failures else f"{len(failures)} expectation(s) failed"))
sys.exit(1 if failures else 0)
