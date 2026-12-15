"""Exact finite and infinite-range controls for the last E7 ray. Run with python -B and SymPy."""

from math import comb, prod
from itertools import product
import sympy as s
from check_wall_det_end_rays import graph, positive, matvec, inverses, dot

z = s.Symbol("z")


def poly(x):
    return s.Poly(x, z, domain=s.QQ)


def bound(f, I):
    lo = hi = 0
    for c in f.all_coeffs():
        ends = [a * b for a in (lo, hi) for b in I]
        lo = c + min(ends)
        hi = c + max(ends)
    return lo, hi


def curvature():
    counts = []
    for d in range(1, 16):
        # z=exp(-u), reciprocal Laurent coefficients by D5 harmonic series
        p = poly(sum((-z) ** j * comb(d - abs(j - d) + 7, 7) for j in range(2 * d + 1)))
        a = d * p - poly(z) * p.diff()
        c = a.diff() * p - a * p.diff()
        assert a.gcd(p).degree() == 0
        assert c.gcd(p).degree() == 0
        roots = c.intervals(inf=0, sup=1, eps=s.Rational(1, 10**32))
        counts.append(len(roots))
        for I, m in roots:
            den = bound(p, I)
            assert den[0] * den[1] > 0
            vals = [x / y for x in bound(a, I) for y in den]
            assert (min(vals) > -s.Rational(1, 2) and max(vals) < 0) or (
                min(vals) > d and max(vals) < d + 4 and m == 1
            )
    assert counts == [0, 2] * 7 + [0]
    print("D5 finite curvature tests for d=1..15 passed")


def peaks():
    # One-axis confluent Weyl sums over the root orbit. The positive
    # representatives have length parity given by height drop.
    C = graph(7)
    den, B = inverses(C)
    rr = [tuple(v // den for v in matvec(B, a)) for a in positive(C)]
    assert len(rr) == 63

    def inner(a, b):
        return dot(matvec(C, a), b)

    high = max(rr, key=sum)
    assert sum(high) == 17
    perp = [[b for b in rr if not inner(a, b)] for a in rr]
    assert all(len(bs) == 30 for bs in perp)

    def alternate(index, d):
        value = lambda b: sum(b) + d * b[index]
        top = value(high)
        A = 0
        for a, bs in zip(rr, perp):
            k = value(a)
            A += (
                (-1) ** (17 - sum(a))
                * prod(map(value, bs))
                * (z ** (top + k) - z ** (top - k))
            )
        return poly(A)

    bottom = alternate(0, 0)
    assert bottom.monic() == poly((z - 1) ** 32 * (z**2 - 1))
    previous = None
    for index, d in [(6, 1)] + [(0, d) for d in range(1, 12)]:
        f = alternate(index, d).exquo(bottom)
        k = d * high[index]
        assert f.degree() == 2 * k
        assert all(f.nth(k + j) == f.nth(k - j) >= 0 for j in range(k + 1))
        dim = prod(s.Rational(sum(b) + d * b[index], sum(b)) for b in rr)
        var = s.Rational(3, 7) if index else s.Rational(4 * d * (d + 17), 133)
        assert f(1) == dim
        assert 2 * sum(f.nth(k + j) * j * j for j in range(1, k + 1)) == dim * var
        H = poly(
            sum(2 * f.nth(k + j) * j * s.chebyshevu(j - 1, z) for j in range(1, k + 1))
            / (dim * var)
        )
        G = poly(1 - z * z) * H * H
        critical = poly(z) * H - poly(1 - z * z) * H.diff()
        roots = critical.intervals(inf=-1, sup=1, eps=s.Rational(1, 10**35))
        lo, hi = map(max, zip(*(bound(G, I) for I, _ in roots)))
        assert 0 < lo <= hi and (previous is None or hi < previous)
        previous = lo
    print("Trace-normalized E7 peak chain through d=11 passed")
    orbital(lambda d: alternate(0, d), 17, 33, 11, 3 + 4 * z * (z + 17) / 133)


def orbital(alternate, height, N, first, expected):
    # On this line the 2j-th orbital moments have degree <= 2j in
    # the label. The confluent alternating numerator divided by
    # theta^N gives the normalized transform up to its constant.
    values = []
    for d in range(11):
        f = alternate(d)
        h = height + 2 * d
        derivative = lambda m: sum(f.nth(h + k) * k**m for k in range(1, h + 1))
        values.append(
            [
                derivative(N + 2 * j) / (comb(N + 2 * j, 2 * j) * derivative(N))
                for j in range(6)
            ]
        )
    moments = []
    for j in range(6):
        col = [v[j] for v in values]
        p = 0
        for k in range(11):
            if k > 2 * j:
                assert col[0] == 0
            p += col[0] * prod((z - i) / (i + 1) for i in range(k))
            col = [b - a for a, b in zip(col, col[1:])]
        moments.append(s.expand(p))
    V = moments[1]
    assert s.expand(V - expected) == 0
    for j in range(1, 5):
        num = moments[j + 1].diff(z)
        den = (j + 1) * (2 * j + 1) * V**j * V.diff(z)
        cutoff = s.Rational([975, 2930, 12430, 97000][j - 1], 1000)
        test = (-1) ** (j + 1) * (num - cutoff * den)
        assert min(poly(test.subs(z, z + first)).all_coeffs()) >= 0
    print("Interpolated orbital moment derivative inequalities passed on d>=", first)


def boxes():
    # Map (0,infinity) onto each parameter interval and clear all
    # denominators, one variable at a time on the coefficient array.
    # Strict coefficient positivity includes endpoint values by continuity
    # and checking all corners, since no coefficient is zero.
    x, y, r = s.symbols("x y r")
    w = x * x * (r + y)
    rat = s.Rational
    for delta in [0, rat(103, 100) * y * x * x]:
        L = (
            2
            + delta
            - (4 + delta) * rat(975, 1000) * w / 2
            + (6 + delta) * rat(293, 100) * w**2 / 24
        )
        L -= (8 + delta) * rat(1243, 100) * w**3 / 720
        L += (10 + delta) * 97 * w**4 / 40320
        p = s.Poly(rat(6, 5) * (1 - y * x * x / 2) - x * L, x, y, r)
        for i in range(4):
            bounds = [
                (rat(27 * i, 100), rat(27 * (i + 1), 100)),
                (0, rat(1, 3)),
                (rat(225, 256), 1),
            ]
            terms = p.as_dict()
            for j, (a, b) in enumerate(bounds):
                n = p.degree(j)
                rows = [
                    poly((a + b * z) ** k * (1 + z) ** (n - k)) for k in range(n + 1)
                ]
                out = {}
                for key, c in terms.items():
                    for k in range(n + 1):
                        q = key[:j] + (k,) + key[j + 1 :]
                        out[q] = out.get(q, 0) + c * rows[key[j]].nth(k)
                terms = out
            assert (
                min(
                    terms[key]
                    for key in product(*(range(n + 1) for n in p.degree_list()))
                )
                > 0
            )
    print("All orbital comparison parameter boxes passed")


if __name__ == "__main__":
    curvature()
    peaks()
    boxes()
