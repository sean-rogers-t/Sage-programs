"""E7 joint comparison checks with python -B and SymPy.

Evaluate first-layer support functions, compare the first two layers
in the two kinds of polygons against Freudenthal, and check the pin.
"""
from collections import Counter
from functools import lru_cache
from itertools import product, combinations, combinations_with_replacement
import sympy as s
from check_wall_det_end_rays import (
    graph,
    freudenthal,
    orbit,
    shape,
    inverses,
    dot,
    positive,
)

C = graph(7)
den, M = inverses(C)
J = (1, 2, 3, 4, 6)
R = shape(C, J)
factors = ((1, 2, 3, 4), (6,))
omitted = (0, 5)


def octagon(lam):
    a, b = (dot(M[j], lam) for j in omitted)
    result = a < b < 2 * a
    assert result == (any(lam[1:]) and any(lam[:5]))
    return result


def shifts(lam, i):
    # Minuscule tensor decomposition. In the omitted label zero case,
    # its own highest summand cancels by the one-reflection Weyl term.
    d = tuple(-C[i][j] for j in J)
    W = orbit(R, d)
    assert len(W) == (8 if i == 0 else 16)
    assert all(max(map(abs, v)) == 1 for v in W)
    rows = [
        r
        for r in W
        if (lam[i] or r != d) and all(lam[j] + b >= 0 for j, b in zip(J, r))
    ]
    assert rows
    return rows


@lru_cache(None)
def normals(factor, mu):
    D = shape(C, factor)
    den, M = inverses(D)
    coords = [tuple(dot(r, w) for r in M) for w in orbit(D, mu)]
    result = []
    for j in range(len(factor)):
        h = max(w[j] for w in coords)
        face = [w for w in coords if w[j] == h]
        if s.Matrix(face).rank() == len(factor):
            result.append((j, M[j], h, den))
    return result


def facets():
    supports = grow = decay = 0
    for lam in product(range(2), repeat=7):
        if not octagon(lam):
            continue
        supports += 1
        layers = {i: shifts(lam, i) for i in omitted}
        for factor in factors:
            mu = tuple(lam[j] for j in factor)
            if not any(mu):
                continue
            for j, v, h, scale in normals(factor, mu):

                def delta(i):
                    return max(
                        dot(v, [r[J.index(k)] for k in factor]) for r in layers[i]
                    )

                growth = h + sum(dot(M[i], lam) // den * delta(i) for i in omitted)
                if factor == (6,) and not any(lam[1:6]):
                    assert (
                        2 * growth * den
                        == scale * (lam[6] - dot(M[5], lam) / s.Integer(den)) * den
                    )
                    assert growth < 0
                    decay += 1
                else:
                    assert growth > 0
                    grow += 1
    assert supports == 123 and decay and grow
    print(
        "Octagonal supports", supports, "growing facets", grow, "decaying facets", decay
    )


def moments():
    total = 0
    for lam in product(range(2), repeat=7):
        if not octagon(lam) or sum(lam[1:5]) > 1 or (any(lam[1:5]) and lam[6]):
            continue
        weights = freudenthal(C, lam, lambda d: d[0] + d[5] <= 1)
        for i in omitted:
            vals = [
                (w, m)
                for w, m in weights.items()
                if dot(M[i], lam) - dot(M[i], w) == den
            ]
            dim = sum(m for w, m in vals)
            assert dim
            if not lam[6]:
                assert sum(w[6] ** 2 * m for w, m in vals) == dim * int(i == 5)
            if not any(lam[1:5]):
                assert all(
                    2 * sum(w[j] ** 2 * m for w, m in vals) == dim for j in range(1, 5)
                )
        total += 1
    print("Two first layers by Freudenthal", total)


def pin():
    u, t, d, z = s.symbols("u t d z")
    p = u**6 + t * d * u**2
    pu, puu = [p.diff(u, i).subs({u: z, t: z**4}) for i in (1, 2)]
    (k,) = s.solve(puu, d)
    assert s.expand(pu.subs(d, k)) == -24 * z**5
    print("Quarter-order cancellation excluded")


def squares():
    """Retain x,y degrees and one simple pairing in each factor."""

    def row(alpha):
        i, j = [dot(M[k], alpha) // den for k in omitted]
        return i, j - i, -alpha[2], -alpha[6]

    spin, vector = (
        [row(r) for r in positive(C) if dot(M[5], r) == den * d] for d in (1, 2)
    )
    assert (len(spin), len(vector)) == (32, 10)

    def add(items):
        return tuple(map(sum, zip(*items)))

    S = [(x, y, u, 0) for x, y, u, v in spin if v == 1]
    assert len(S) == 16
    wedge = [(x - 2, y - 2, u, v) for x, y, u, v in map(add, combinations(vector, 3))]
    twice = Counter(map(add, product(S, S)))
    twice.subtract(vector)
    twice.subtract(wedge)
    assert min(twice.values()) >= 0 and sum(twice.values()) == 126
    twice = list(twice.elements())
    free = list(map(add, combinations_with_replacement(spin, 2))) + vector

    def layer(weights, d):
        # tensor by [d] on A1 and keep dimension and both moments
        out = Counter()
        for x, y, u, v in weights:
            out[x, y, 0] += d + 1
            out[x, y, 1] += u * u * (d + 1)
            out[x, y, 2] += v * v * (d + 1) + d * (d + 1) * (d + 2) / s.Integer(3)
        return out

    n, m = s.symbols("n m")
    for label in [0, 1, m]:
        data = layer(spin + free, n)
        if label == 0:
            data.subtract(layer(S + list(map(add, product(S, spin))), n + 1))
            data.update(layer(wedge, n + 2))
        elif label == 1:
            data.subtract(layer(twice, n + 2))
        d, e, u, v = (
            s.expand(data[key]) for key in [(1, 0, 0), (2, 0, 0), (2, 0, 1), (1, 1, 1)]
        )
        assert s.expand(2 * data[1, 0, 1]) == d
        a = 2 * label + n
        k = (4 * d**2 / (n + 1) * (1 - s.Rational(1, 2) / a) ** 2 - 8 * e) / (2 * d)
        corner = s.factor(d * k + 2 * u - v)
        if label == 0:
            assert (d, e, u, v) == (8 * n, 37 * n - 35, 40 * (n - 1), 68 * n - 60)
            assert s.cancel(corner + 8 * (n - 1) * (n + 19) / (n + 1)) == 0
        elif label == 1:
            assert (d, e, u, v) == (
                16 * (n + 1),
                102 * n + 32,
                104 * n + 24,
                200 * n + 80,
            )
            assert (
                s.cancel(
                    corner
                    - 16 * (7 * n**3 + 18 * n**2 + 28 * n + 32) / (n + 2) ** 2
                )
                == 0
            )
        else:
            assert (d, e, u, v) == tuple(c * (n + 1) for c in (16, 137, 144, 260))
            assert s.cancel(corner + 8 * (n + 1) * (a * a + 64 * a - 16) / (a * a)) == 0
        if label != 0:
            assert tuple(
                data[i, j, 2].subs(n, 0) for i, j in [(1, 0), (2, 0), (1, 1)]
            ) == ((16, 8, 64) if label == 1 else (16, 288, 512))
            expected = 10 if label == 1 else -s.Rational(9, 4) - 16 / m + 2 / m**2
            assert s.cancel(k.subs(n, 0) - expected) == 0

        for nn in [1, 2] if label == 0 else [0, 1]:
            lam = (0,) * 5 + (2 if label == m else label, nn)
            weights = freudenthal(C, lam, lambda z: z[5] <= 2)
            check = Counter()
            for w, j in weights.items():
                x, y, _, _ = row(tuple(p - q for p, q in zip(lam, w)))
                if x + y:
                    for idx, value in enumerate((1, w[2] ** 2, w[6] ** 2)):
                        check[x, y, idx] += j * value
            for key in set(check) | set(data):
                assert check[key] == s.sympify(data[key]).subs(n, nn)
    print(
        "Square root layers, tensor identities, and six Freudenthal comparisons passed"
    )


if __name__ == "__main__":
    facets()
    moments()
    pin()
    squares()
