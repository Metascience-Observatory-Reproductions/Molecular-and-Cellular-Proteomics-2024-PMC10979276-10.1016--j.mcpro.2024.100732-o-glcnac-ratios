"""Read the data points of Fig. 2D (page 7 of the article PDF) into fig2d_points.csv.

Fig. 2D is a vector scatter plot: every point is a small circle drawn as two stacked paths. This script converts
page 7 to SVG with poppler's pdftocairo and writes the centre of each circle, in PDF points (y grows downwards),
with its colour (orange = O-GlcNAc peptides, blue = control peptides) and its role (data point or legend marker). checks.py compares these positions with
Supplementary Data 1. The PDF is the article's open-access PDF in sources/ (not committed).

Run:  python extract_fig2d.py [sources/10.1016--j.mcpro.2024.100732.pdf]     (needs pdftocairo)
"""
import csv
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PDF = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "sources" / "10.1016--j.mcpro.2024.100732.pdf"
COLOURS = {"orange": "rgb(90.586853%, 63.136292%, 0%)", "blue": "rgb(28.234863%, 52.156067%, 77.253723%)"}

with tempfile.TemporaryDirectory() as tmp:
    svg = Path(tmp) / "p7.svg"
    subprocess.run(["pdftocairo", "-svg", "-f", "7", "-l", "7", str(PDF), str(svg)], check=True)
    lines = svg.read_text().split("\n")

rows = []
for colour, fill in COLOURS.items():
    circles = []
    for line in lines:
        if line.startswith("<path") and f'fill="{fill}"' in line and ' d="M ' in line:
            nums = [float(v) for v in re.findall(r"[\d.]+", line.split(' d="')[1].split('"')[0])]
            xs, ys = nums[0::2], nums[1::2]
            circles.append(((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2))
    circles = circles[0::2]                      # each circle is an outer path followed by an inner path
    for x, y in circles:
        legend = 370 < x < 380 and 440 < y < 465          # the two legend markers sit at (374.5, 443.6) and (374.5, 461.2)
        rows.append({"colour": colour, "role": "legend" if legend else "point", "x_pt": f"{x:.3f}", "y_pt": f"{y:.3f}"})
with open(HERE / "fig2d_points.csv", "w", newline="") as f:
    w = csv.DictWriter(f, ["colour", "role", "x_pt", "y_pt"])
    w.writeheader()
    w.writerows(rows)
for colour in COLOURS:
    print(f"{colour}: {sum(r['colour'] == colour and r['role'] == 'point' for r in rows)} points, "
          f"{sum(r['colour'] == colour and r['role'] == 'legend' for r in rows)} legend marker")
