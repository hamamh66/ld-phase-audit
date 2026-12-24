"""Recompute synthetic reference statistics without PopLDdecay2."""
from collections import Counter
from csv import DictReader
from fractions import Fraction
from pathlib import Path
from itertools import combinations
from math import isclose

root = Path(__file__).resolve().parent
with (root / "expected.csv").open() as stream:
    expected = list(DictReader(stream))
assert len(expected) == 6


def read(panel, kind):
    with (root / f"{panel}_{kind}.vcf").open() as stream:
        rows = [line.rstrip().split("\t") for line in stream if not line.startswith("##")]
    assert len(rows) == 7 and all(len(row) == 15625 + 9 for row in rows)
    return rows[0][9:], [int(x[1]) for x in rows[1:]], [x[9:] for x in rows[1:]]


def haplotypes(first, second):
    counts = Counter(a[j] + b[j] for a, b in zip(first, second) for j in (0, 2))
    x, y, z, w = [counts[key] for key in ("00", "01", "10", "11")]
    assert y + w == z + w == 12500 and x + y + z + w == 31250
    return [x, y, z, w], Fraction(x*w - y*z, 18750*12500)


for panel in ("A", "B"):
    ids, pos, phased = read(panel, "phased")
    other_ids, other_pos, masked = read(panel, "masked")
    assert (ids, pos) == (other_ids, other_pos)
    for a, b in zip(phased, masked):
        assert ["/".join(sorted(gt.split("|"))) for gt in a] == b
    distances = [(i, j) for i, j in combinations(range(6), 2) if pos[j]-pos[i] <= 300000]
    assert distances == [(0, 1), (2, 3), (4, 5)]
    curves = {"true_r2": [], "ordered_r2": []}
    for i, j in distances:
        distance = (pos[j]-pos[i])//1000
        row, = [x for x in expected if x["panel"] == panel and int(x["distance_kb"]) == distance]
        counts, r = haplotypes(phased[i], phased[j])
        ordered, ro = haplotypes(masked[i], masked[j])
        rep = sum({x, y} == {"0|1", "1|0"} for x, y in zip(phased[i], phased[j]))
        h = sum(x == y == "0/1" for x, y in zip(masked[i], masked[j]))
        assert ordered[3] == counts[3] + rep
        values = [Fraction(ordered[3]-k-5000, 7500)**2 for k in range(h+1)]
        a, b = [[5*x.count("1")-4 for x in masked[locus]] for locus in (i, j)]
        dosage = Fraction(sum(x*y for x, y in zip(a, b))**2,
                          sum(x*x for x in a)*sum(y*y for y in b))
        assert dosage == r*r
        assert ro == (6 + 13*r + 6*r*r)/25
        stats = [r, *counts, rep, h, r*r, ro*ro, min(values), max(values), dosage]
        assert len(stats) == len(row)-2
        for col, val in zip(list(row)[2:], stats):
            assert isclose(float(row[col]), float(val), abs_tol=1e-12, rel_tol=0), col
        curves["true_r2"].append((distance, r*r))
        curves["ordered_r2"].append((distance, ro*ro))
    result = [next(d for d, y in curve if y < Fraction(1, 10)) for curve in curves.values()]
    assert result == ([150, 100] if panel == "A" else [100, 150])
    print(panel, "phased and ordered crossings in kb", result)
