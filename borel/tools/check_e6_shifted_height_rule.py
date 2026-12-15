"""Checks for E6_SHIFTED_HEIGHT_RULE.md. Python 3.9+ and SymPy."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random

import sympy as sp
import check_e6_parity_chambers as p
from check_e6_height_rule import heights, rule


positive = []
for root in p.roots:
    coords = tuple(map(int, p.B * sp.Matrix(root)))
    if min(coords) >= 0:
        positive.append(coords)
assert len(positive) == 36


def metric(labels):
    x = tuple(t + 1 for t in labels)
    h = tuple(map(int, p.B * sp.Matrix(labels)))
    dim = prod(Q(p.dot(x, r), sum(r)) for r in positive)
    scale = dim * p.dot(h, [t + 2 for t in labels])
    assert dim.denominator == 1 and scale > 0
    return h, scale


def extras(values):
    a = max(values)
    even = [x for x in values if x % 2 == 0]
    if len(even) == 27:
        return []
    if len(even) == 15:
        if a % 2 == 0:
            return [(Q(0), 1)]
        d = Q(a - max(even))
        return [(d, 1), (3 * d / 2, -1), (2 * d, 1)]
    assert len(even) == 11
    if a % 2:
        return []
    d = Q(a - max(x for x in values if x % 2))
    if 4 * a == -sum(even):
        return [(6 * d / 5, -1), (13 * d / 10, 1), (3 * d / 2, 1), (17 * d / 10, -1)]
    return [
        (2 * d, -1),
        (3 * d, 1),
        (9 * d / 2, -1),
        (11 * d / 2, 1),
        (17 * d / 2, -1),
        (10 * d, 1),
    ]


def row(labels):
    H = heights(labels)
    h, scale = metric(labels)
    out = defaultdict(int)
    a, b = rule(labels)
    out[(0, Q(0))] = a - b
    for i, s in [(1, 1), (3, -1), (5, 1), (6, -1)]:
        out[(i, h[i - 1] / scale)] += s
    for i, s in [(1, 1), (6, -1)]:
        x = [s * t for t in H]
        assert h[i - 1] == max(x) - 8
        for l, c in extras(x):
            if l < h[i - 1]:
                out[(i, (h[i - 1] - l) / scale)] += s * c
    return {k: v % 3 for k, v in out.items() if v % 3}


def reduce_rows(inputs):
    pivot = {}
    for labels in inputs:
        v = row(labels)
        while v:
            key = min(v)
            if key not in pivot:
                t = v[key]
                pivot[key] = {k: (t * x) % 3 for k, x in v.items()}
                break
            q = pivot[key]
            t = v[key]
            w = {k: (v.get(k, 0) - t * q.get(k, 0)) % 3 for k in set(v) | set(q)}
            v = {k: x for k, x in w.items() if x}
    return len(pivot)


def raw_jumps(eta, eps):
    # Independent D5-root implementation. Return ALL deficits including
    # those suppressed at the actual height. Keep open Euler contributions
    # individually before collection. No use of the threshold table above.
    parity = tuple(x % 2 for x in eta)
    if not any(parity):
        return {}
    labels = p.kind[parity]
    heights0 = {x: eps * p.dot(eta, p.simple_coeff3[x]) for x in p.mini}
    a = max(heights0.values())
    top = labels[max(heights0, key=heights0.get)]
    ref = "U" if parity in p.root_parities else "L"
    d = Q(a - max(heights0[x] for x in heights0 if labels[x] == ref))
    jump = defaultdict(int)
    if ref == "U":
        # Diagonal T^(d/3)+A^3+B^2+C^2. The zero-gap case is a unit.
        # For each subset, -1 means inactive, 0/1 means a free angular bit.
        for bits in product([-1, 0, 1], repeat=3):
            vol = prod(-n for n, t in zip((3, 2, 2), bits) if t >= 0)
            deficit = d * (
                1
                + sum(
                    Q(max(t, 0) * b, n) for t, b, n in zip(bits, (3, 1, 1), (3, 2, 2))
                )
            )
            jump[deficit] += vol * (-1) ** bits.count(1)
    elif top != "L":
        # Angular radial binomial test. Store unweighted orders on A,B,C.
        same = top == "S"
        for live in product([0, 1], repeat=3):
            size = sum(live)
            if not size:
                continue
            p0 = 12 if same else 4
            h0 = 3 if live == (1, 0, 0) else 2
            chi = 1 if size == 1 else (-2 if same or live[0] else -6)
            if size == 3:
                chi = 8 if same else 16
            data = [(p0, h0, chi, (1, 1, 1))]
            if live[0] and size > 1:
                data.append((2 * p0, 6, -1 if size == 2 else 2, (2, 3, 3)))
            for pi, hi, ei, w in data:
                for bits in product(*[range(i + 1) for i in live]):
                    a1 = 3 * w[0] * bits[0] + w[1] * bits[1] + w[2] * bits[2]
                    slope = d * (pi + a1) / (pi - hi)
                    jump[slope] -= (pi - hi) * ei * (-1) ** sum(bits)
    return {k: x % 3 for k, x in jump.items() if x % 3}


def main():
    p.check_orbits()
    rng = Random(21923)
    covered = set()
    for _ in range(400):
        eta = tuple(rng.randrange(1, 20) for _ in range(6))
        labels = tuple(3 * x - 1 for x in eta)
        H = heights(labels)
        got = row(labels)
        assert {1, 3, 5, 6} <= {k[0] for k in got}
        for eps in [1, -1]:
            jumps = {k: x % 3 for k, x in extras([eps * j for j in H])}
            assert jumps == raw_jumps(eta, eps)
            covered.add(tuple(jumps.values()))
        assert got.get((0, Q(0)), 0) == (-p.compare(eta, 3)) % 3
    assert len(covered) == 5
    # Individual top heights do collide even for unrelated inputs.
    x, y = [
        tuple(3 * t - 1 for t in eta)
        for eta in [(1, 4, 1, 5, 4, 2), (1, 2, 1, 6, 3, 4)]
    ]
    assert {k for k in row(x) if k[0] == 3} == {k for k in row(y) if k[0] == 3}
    assert reduce_rows([x, y]) == 2
    for eta in [(1,) * 6, (17, 1, 2, 1, 1, 1), (1, 4, 1, 5, 4, 2)]:
        samples = [tuple(3 * m * t - 1 for t in eta) for m in range(1, 51)]
        assert reduce_rows(samples) == len(samples)
    print("All affine jump comparisons, a collision, and three 50-input chains passed.")


if __name__ == "__main__":
    main()
