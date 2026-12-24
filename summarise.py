"""Summaries, block jackknife and figure for the paired chromosome 22 analysis."""
import csv, math
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GROUPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
NAMES = ["phased", "ordered", "dosage"]
cell = defaultdict(lambda: [0.0] * 4)
with open("blocks.tsv") as f:
    for line in f:
        g, block, k, *v = line.split()
        cell[g, int(block), int(k)] = [float(x) for x in v]
BLOCKS = sorted({k[1] for k in cell})


def mean(g, bins, c, omit=None):
    n = s = 0.0
    for b in BLOCKS:
        if b != omit:
            for k in bins:
                v = cell.get((g, b, k))
                if v:
                    n += v[0]; s += v[c + 1]
    return s / n


with open("bin_means.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["group", "bin_end_kb", "pairs"] + NAMES)
    for g in GROUPS:
        for k in range(30):
            n = sum(cell[g, b, k][0] for b in BLOCKS)
            w.writerow([g, 10 * (k + 1), int(n)] + [f"{mean(g, [k], c):.6f}" for c in range(3)])

with open("contrasts.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["range_kb", "contrast", "estimator", "difference", "jackknife_se"])
    for name, bins in (("0-10", [0]), ("200-300", range(20, 30))):
        for g in ("EAS", "EUR", "SAS"):
            for c in range(3):
                d = lambda o: mean("AMR", bins, c, o) - mean(g, bins, c, o)
                j = [d(b) for b in BLOCKS]; m = sum(j) / len(j)
                se = math.sqrt((len(j) - 1) / len(j) * sum((x - m) ** 2 for x in j))
                w.writerow([name, f"AMR-{g}", NAMES[c], f"{d(None):.6f}", f"{se:.6f}"])

with open("crossings.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["threshold", "estimator"] + GROUPS)
    for t in (0.1, 0.05, 0.03):
        for c in range(3):
            w.writerow([t, NAMES[c]] + [next((10 * (k + 1) for k in range(30) if mean(g, [k], c) < t), "none") for g in GROUPS])

style = {"AFR": ("#D55E00", "o"), "AMR": ("#000000", "s"), "EAS": ("#0072B2", "^"),
         "EUR": ("#009E73", "D"), "SAS": ("#CC79A7", "v")}
plt.rcParams.update({"font.size": 7.5, "font.family": "sans-serif", "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.55))
x = [10 * (k + 1) - 5 for k in range(30)]
for g in GROUPS:
    col, mk = style[g]
    y = [[mean(g, [k], c) for k in range(30)] for c in range(2)]
    kw = dict(color=col, marker=mk, ms=2.6, lw=1.9 if g == "AMR" else 1.0, label=g)
    ax[0].plot(x[10:], y[0][10:], **kw)
    ax[1].plot(x[10:], y[1][10:], **kw)
    ax[2].plot(x, [b - a for a, b in zip(*y)], **kw)
for i, t in enumerate(("Known phase", "Major allele first", "Ordering effect")):
    ax[i].set_title(f"{'ABC'[i]}  {t}", loc="left", fontsize=8, fontweight="bold")
    ax[i].set_xlabel("Distance (kb)")
for a in ax[:2]:
    a.set_ylim(0, 0.042); a.set_ylabel("Mean $r^2$"); a.set_xlim(100, 300)
ax[2].axhline(0, color="0.4", lw=0.7); ax[2].set_ylabel("Ordered minus phased"); ax[2].set_xlim(0, 300)
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=5, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=1.2)
fig.savefig("population.pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})

