"""Exact checks for E6_PARITY_CHAMBERS.md. Python 3.9+, SymPy."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd
from random import Random

import sympy as sp

C = 2 * sp.eye(6)
for i, j in [(1, 3), (3, 4), (4, 2), (4, 5), (5, 6)]:
    C[i - 1, j - 1] = C[j - 1, i - 1] = -1
B = C.inv()
reflections = [sp.eye(6) - C[:, i] * sp.eye(6)[i, :] for i in range(6)]


def orbit(v):
    reps = {tuple(v): sp.eye(6)}
    pending = [tuple(v)]
    while pending:
        x = pending.pop()
        for r in reflections:
            y = tuple(r * sp.Matrix(x))
            if y not in reps:
                reps[y] = r * reps[x]
                pending.append(y)
    return reps


roots = orbit(C[:, 0])
mini = orbit(sp.eye(6)[:, 0])
simple_coeff3 = {x: tuple(int(t) for t in 3 * B * sp.Matrix(x)) for x in mini}
root_parities = {tuple(int(t % 2) for t in x): x for x in roots}
mini_parities = {tuple(int(t % 2) for t in x): x for x in mini}


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def D5(eta):
    _, s, t, a, b, c = eta
    z = s + t
    twice = (z + 2 * (a + b + c), z + 2 * (a + b), z + 2 * a, z, t - s)
    if z % 2:
        return "L"
    return "SQUUQS"[sum((x // 2) % 2 for x in twice)]


kind = {}


def check_orbits():
    assert len(roots) == 72 and len(mini) == 27
    assert len(root_parities) == 36 and len(mini_parities) == 27
    assert not root_parities.keys() & mini_parities.keys()
    for eta in root_parities.keys() | mini_parities.keys():
        labels = {}
        for mu, g in mini.items():
            actual = D5(tuple(g.inv() * sp.Matrix(eta)))
            if eta in root_parities:
                x = dot(simple_coeff3[mu], root_parities[eta])
                expected = {0: "U", 3: "L", -3: "L"}[x]
            else:
                x = dot(simple_coeff3[mu], mini_parities[eta])
                expected = {4: "S", 1: "L", -2: "Q"}[x]
            assert actual == expected
            labels[mu] = actual
        assert Counter(labels.values()) == (
            {"U": 15, "L": 12} if eta in root_parities else {"S": 1, "Q": 10, "L": 16}
        )
        kind[eta] = labels
    print("All 64 parity classes and their D5 projections checked.")


def compare(eta, m, details=False):
    # Return oriented difference modulo three using the two formulas.
    parity = tuple(x % 2 for x in eta)
    if not any(parity):
        return 0
    labels = kind[parity]
    pair = []
    records = []
    for eps in [1, -1]:
        heights = {x: eps * dot(eta, simple_coeff3[x]) for x in mini}
        a = max(heights.values())
        assert list(heights.values()).count(a) == 1
        h = Q(a, 3) - Q(8, m)
        top = labels[max(heights, key=heights.get)]
        ref = "U" if parity in root_parities else "L"
        sub = [heights[x] for x in mini if labels[x] == ref]
        c = max(sub)
        assert sub.count(c) == 1 and (a - c) % 3 == 0
        d = (a - c) // 3
        if ref == "U":
            assert c >= 12 and h > d
            j = int(3 * d < 2 * h <= 4 * d)
        elif top == "L":
            assert d == 0
            j = 1
        elif top == "S":
            k = Q(a - max(heights[x] for x in mini if labels[x] == "Q"), 3)
            assert k > 2 * d and 3 * h > 4 * d
            j = 1 - int(15 * d < 10 * h <= 17 * d)
        else:
            assert top == "Q"
            j = 1 + int(
                any(lo * d < 2 * h <= hi * d for lo, hi in [(4, 6), (9, 11), (17, 20)])
            )
        pair.append(j)
        records.append((ref, top, h, d, j))
    residue = (pair[1] - pair[0]) % 3
    return (residue, records) if details else residue


def test_chambers():
    rng = Random(91223)
    for m in (3, 9, 15, 21, 39):
        for q in range(1, 501, 2):
            eta = (q, 1, 2, 1, 1, 1)
            h = Q(4 * q + 25, 3) - Q(8, m)
            assert compare(eta, m) == -int(3 * q < 2 * h <= 4 * q) % 3
        for _ in range(240):
            p = tuple(rng.randrange(1, 30) for _ in range(6))
            dual = p[5], p[1], p[4], p[3], p[2], p[0]
            assert (compare(p, m) + compare(dual, m)) % 3 == 0
            assert compare(tuple(3 * x for x in p), m) == compare(p, 3 * m)
            assert compare((p[0], p[1], p[2], p[3], p[2], p[0]), m) == 0
    print("Odd-stretch formula, duality, self-duality and reindexing checks passed.")


def quartic():
    # Independent direct Taylor elimination on the repeated triple. Use t for
    # the squared scaling variable and keep degree <=3 after that confluence.
    a, u, v = sp.symbols("a u v")
    P = 3 * a**4 - 3 * a * a * (u * u + v * v) + u**4 + u * u * v * v + v**4

    def jet(z):
        def row(r, k, p, h):
            return [
                ((-1) ** (p * x))
                * comb(h + k, k)
                * sp.Rational(x ** (2 * h + 2 * k), factorial(2 * h + 2 * k))
                * r ** (2 * h)
                for x in z
            ]

        args = [(a, 0, 0), (a, 1, 0), (a, 2, 0), (u, 0, 1), (v, 0, 1)]
        coeff = [0] * 4
        for h in product(range(4), repeat=5):
            if sum(h) > 3:
                continue
            vals = sp.Matrix([row(1, k, p, j) for (_, k, p), j in zip(args, h)])
            scale = sp.prod(r ** (2 * j) for (r, _, _), j in zip(args, h))
            coeff[sum(h)] += vals.det() * scale
        return coeff

    den = jet((4, 3, 2, 1, 0))[1]
    assert den
    profiles = [
        (11, 8, 6, 4, 2),
        (12, 9, 8, 6, 0),
        (13, 11, 6, 3, 1),
        (13, 11, 9, 6, 3),
        (13, 11, 9, 7, 2),
    ]
    for z in profiles:
        a0, a1, a2, a3 = jet(z)
        assert a0 == a1 == a2 == 0
        assert sp.factor(a3 / den / P).is_nonzero
    print("All minority positions reproduce the quartic by direct Taylor determinants.")


def plane_complements(prime):
    # Count projective torus points off both initial forms over splitting fields.
    # The conics split over F_p with -3 square, which also gives the two
    # intersection directions on each relevant boundary line. Pick primes
    # splitting all intersection points including the square roots.
    p = prime

    def forms(a, b, c):
        u, v = b + c, b - c
        X, Y = u * u - 4 * a * a, v * v - 4 * a * a
        return (X * X + X * Y + Y * Y) % p, (X * Y) % p, (u * v) % p

    counts = {}
    for active in ("AB", "AC", "BC", "ABC"):
        letters = ["ABC".index(k) for k in active]
        size = len(letters)
        nQ = nS = 0
        for xs in product(range(1, p), repeat=size - 1):
            triple = [0] * 3
            for k, x in zip(letters, (1,) + xs):
                triple[k] = x
            q, s, g = forms(*triple)
            nQ += int(bool(q * g))
            nS += int(bool(s * g))
        counts[active] = (nQ, nS)
    return counts


def verify_euler():
    x = sp.symbols("x")
    values = []
    # Check the six conic-boundary points and eight conic-line crossings
    # are individually rational before using split polynomial interpolation.
    for p in sp.primerange(7, 300):
        roots = [z for z in range(2, p) if (z * z + z + 1) % p == 0]
        squares = {z * z % p for z in range(1, p)}
        if len(roots) != 2 or any(
            r not in squares or (1 - r) % p not in squares for r in roots
        ):
            continue
        values.append((p, plane_complements(p)))
        if len(values) >= 5:
            break
    assert len(values) >= 4
    for active, expected in {
        "AB": (-2, -2),
        "AC": (-2, -2),
        "BC": (-6, -2),
        "ABC": (16, 8),
    }.items():
        for idx in range(2):
            polynomial = sp.interpolate([(p, c[active][idx]) for p, c in values], x)
            assert sp.degree(polynomial, x) <= len(active) - 1
            assert polynomial.subs(x, 1) == expected[idx], (active, polynomial)
    print(
        "Coordinate-torus Euler entries checked via split arrangement counts at",
        [p for p, _ in values],
    )


def thresholds():
    # For each row integrate over the angular leading C* using primitive
    # (T,angular) order vector and number of roots of the actual binomial
    # on that orbit. Check both sides of every breakpoint separately.
    rows = [
        ((3,), (4, 3, 1), (12, 3, 1), 1),
        ((1,), (4, 2, 1), (12, 2, 1), 2),
        ((1, 1), (4, 2, -6), (12, 2, -2), 1),
        ((3, 1), (4, 2, -2), (12, 2, -2), 2),
        ((6, 3), (8, 6, -1), (24, 6, -1), 2),
        ((3, 1, 1), (4, 2, 16), (12, 2, 8), 1),
        ((6, 3, 3), (8, 6, 2), (24, 6, 2), 1),
    ]
    for top in (1, 2):
        walls = set()
        for row in rows:
            p, h, chi = row[top]
            for i in range(len(row[0]) + 1):
                walls.update(Q(p + sum(t), p - h) for t in combinations(row[0], i))
        cuts = sorted({Q(0), *walls, Q(99)})
        probes = sorted(set(cuts) | {(a + b) / 2 for a, b in zip(cuts, cuts[1:])})
        for d in (1, 2, 3, 5, 6, 9, 10, 18, 90):
            for ratio in probes:
                result = 1
                for row in rows:
                    p, h, chi = row[top]
                    g = gcd(p - h, d)
                    v, z = (p - h) // g, d // g
                    assert v * d + h * z == p * z and gcd(v, z) == 1
                    for bits in product([0, 1], repeat=len(row[0])):
                        if ratio * d * v <= (p + dot(bits, row[0])) * z:
                            result -= chi * row[-1] * v * g * (-1) ** sum(bits)
                if top == 1:
                    expect = 1 + int(
                        2 < ratio <= 3 or 9 < 2 * ratio <= 11 or 17 < 2 * ratio <= 20
                    )
                else:
                    expect = 1 + int(12 < 10 * ratio <= 13) - int(15 < 10 * ratio <= 17)
                assert result % 3 == expect % 3
    print("All Q,S walls, equality cases and intermediate intervals passed.")


if __name__ == "__main__":
    check_orbits()
    test_chambers()
    quartic()
    verify_euler()
    thresholds()
