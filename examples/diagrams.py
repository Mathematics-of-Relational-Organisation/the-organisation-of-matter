"""Compare the four vector figures to independent computations."""
import re
from cmath import exp
from itertools import product
from math import asin, atanh, log, pi, sin, sqrt
from pathlib import Path
from matter import check

PLATES = Path(__file__).resolve().parents[1] / "figures"


def series(filename, label, expected):
    text = (PLATES/(filename+".tex")).read_text()
    data = text.split("% "+label+"\n", 1)[1].split("coordinates {", 1)[1].split("};", 1)[0]
    pairs = re.findall(r"\(([\d.]+),([\d.]+)\)", data)
    check(len(pairs) == len(expected))
    for (x, y), (u, v) in zip(pairs, expected):
        check(abs(float(x)-u) < 5.1e-6 and abs(float(y)-v) < 5.1e-6)
    return len(pairs)


def curves():
    checked = 0
    for k in (2, 3, 4):
        # Exponentiate the two exchange eigenphases and project on the old cut.
        samples = []
        for i in range(281):
            t = i/40
            u, v = (exp(1j*t*log((1+r/k)/2)) for r in (1, -1))
            p = abs((u+v)/2)**2 + abs((u-v)/(2*k))**2
            samples.append((11+69*t/7, 14+36*p))
        checked += series("fold", "fold-"+str(k), samples)
    samples = []
    for i in range(241):
        z = exp(2j*pi*i/240)
        # det(H H*) fixes the two eigenvalues at trace one.
        radius = sqrt(max(0, 1-4*abs((z-1)/4)**2))
        eigen = [(1+radius)/2, (1-radius)/2]
        mutual = -2*sum(x*log(x) for x in eigen if x)
        samples.append((16+61*i/240, 14+34*mutual/(2*log(2))))
    checked += series("binding", "binding", samples)
    bars = (PLATES/"binding.tex").read_text()
    heights = [float(h)-14 for h in re.findall(r"\) rectangle \(\d+,([\d.]+)\);", bars)]
    check(heights == [34, 34/4])

    a = .75*sin(log(3)/2)**2
    u, prob, extent = 0., 1., 0.
    fixed, fresh, constant = [], [], []
    for n in range(37):
        fixed.append((n, prob))
        fresh.append((n, (1-a)**n))
        if extent <= 36:
            constant.append((extent, (1-a)**n))
        mean = (1-2*u)/2
        p = .75*sin(.5*log((1+mean)/(1-mean)))**2
        u = (1-u)*p + u*(1-p)
        prob *= 1-p
        extent += asin(sqrt(4*a/3))/atanh((1-2*a)**n/2)
    for label, values in (("fixed", fixed), ("common", fresh)):
        points = [(11+64*n/12, 14+34*s) for n, s in values[:13]]
        checked += series("survival", "rounds-"+label, points)
    for label, values in (("fixed", fixed), ("fresh", fresh), ("constant", constant)):
        points = [(90+64*e/36, 14+34*s) for e, s in values]
        checked += series("survival", "extent-"+label, points)
    print("Figures VII.1–VII.3 ·", checked, "plotted points and both return probabilities")


def grid():
    # Find connectivity by bit-mask substitutions, independently of the
    # additive formula. Restrict to the layer a+n = 1.
    def word(s):
        return sum(1 << "abcnBCxy".index(c) for c in s)

    def label(w):
        a, b, c, n, B, C, x, y = [(w >> j) & 1 for j in range(8)]
        return b-c+B-C, 2*a+b+c+2*B+2*C+x+y

    roots = {w: w for w in range(256) if (w & word("an")).bit_count() == 1}

    def find(w):
        while roots[w] != w:
            w = roots[w]
        return w

    for left, right in (("a", "bcn"), ("bc", "xy"), ("x", "y"), ("B", "bx"),
                        ("B", "by"), ("C", "cx"), ("C", "cy")):
        mask = word(left+right)
        for w in roots:
            if w & mask == word(left):
                roots[find(w)] = find(w ^ mask)
    groups = {}
    for w in roots:
        groups.setdefault(label(w), set()).add(find(w))
    split = {pair for pair, g in groups.items() if len(g) == 2}
    check(len(groups) == 39 and len(split) == 7 and len(set(map(find, roots))) == 46)
    data = (PLATES/"sectors.tex").read_text()
    marks = re.findall(r"\\(cellpoint|splitpoint)\{(-?\d+)\}\{(\d+)\}", data)
    check(len(marks) == 39 and {(int(q), int(v)) for _, q, v in marks} == set(groups))
    check({(int(q), int(v)) for kind, q, v in marks if kind == "splitpoint"} == split)
    edges = {}
    for flags in product((0, 1), repeat=4):
        spectators = "".join(c for c, flag in zip("bcBC", flags) if flag)
        a, n = word("a"+spectators), word("nxy"+spectators)
        check(label(a) == label(n))
        if find(a) != find(n):
            edges[word(spectators)] = label(a)
    check(len(edges) == 8 and set(edges.values()) == split)
    table = re.findall(r"(-?\d+)/(\d+)/([bcBC]+)", data)
    check(len(table) == 7 and {(int(q), int(v)) for q, v, w in table} == split)
    for q, v, w in table:
        check(edges[word(w)] == (int(q), int(v)))
        roots[find(word("a"+w))] = find(word("nxy"+w))
    check(len(set(map(find, roots))) == 39)
    print("Figure VII.4 · 39 cells, 16 direct edges, 8 crossing edges, 7 mergers")


def run():
    curves()
    grid()


if __name__ == "__main__":
    run()

