"""Test the constituent exchange on two folds in Proposition 2.4."""
from cmath import exp
from collections import defaultdict
from itertools import permutations, product
from math import acos, atanh, cos, log, pi, sin, sqrt, tanh

F = {p: (-1)**sum(i > j for n, i in enumerate(p) for j in p[n+1:])/sqrt(6)
     for p in permutations(range(3))}

def check(x, y, label, tol=2e-12):
    if not abs(x-y) < tol:
        raise AssertionError((label, x, y))


def pair(left, right, p=1):
    return {(i, j): a*b*sqrt(p) for i, a in left.items() for j, b in right.items()}


def joint(cores, shells):
    return [{(i, j, k): z*y for (i, j), z in core.items() for k, y in enumerate(sh)}
            for core, sh in product(cores, shells)]


def whole(idx):
    i, j, k = idx
    return j, i, (0, 2, 1, 3)[k]


def one_site(idx):
    i, j, k = idx
    return (j[0], *i[1:]), (i[0], *j[1:]), k


def act(states, t, swap=whole):
    parts = []
    plus = minus = 0.
    for ket in states:
        row = {}
        for k in ket.keys() | {swap(i) for i in ket}:
            x, y = ket.get(k, 0), ket.get(swap(k), 0)
            u, w = (x+y)/2, (x-y)/2
            row[k] = u, w
            plus += abs(u)**2
            minus += abs(w)**2
        parts.append(row)
    check(plus+minus, 1, "state trace")
    if min(plus, minus) < 1e-14:
        return states, 0.
    l, r = exp(1j*t*log(plus)), exp(1j*t*log(minus))
    out = [{k: l*u+r*w for k, (u, w) in row.items()} for row in parts]
    return out, log(plus)-log(minus)


def survival(states):
    total = 0.
    for ket in states:
        projected = defaultdict(complex)
        for (i, j, k), z in ket.items():
            projected[j, k] += F.get(i, 0)*z
        total += sum(abs(z)**2 for z in projected.values())
    return total


def run():
    for t in (0., .7, pi/log(2)):
        out, gap = act(joint([pair(F, F)], [[1, 0, 0, 0]]), t, one_site)
        check(gap, log(2), "one-site rate")
        check(survival(out), 1-8*sin(t*gap/2)**2/9, "Proposition 2.4 opening")

    print("Proposition 2.4 · survival at three extents")


if __name__ == "__main__":
    run()
