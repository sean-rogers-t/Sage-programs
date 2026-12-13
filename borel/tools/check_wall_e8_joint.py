"""Finite D7 curvature and E8 peak comparisons. Run with python -B and SymPy."""
from collections import deque
from math import comb, prod
from itertools import product
from functools import lru_cache
import sympy as s

from check_wall_e7_last_ray import z, poly, bound, orbital, boxes
from check_wall_det_end_rays import graph, positive, matvec, inverses, dot, shape, orbit


def curvature():
    for d in range(1, 34):
        p = poly(
            sum((-z) ** j * comb(d - abs(j - d) + 11, 11) for j in range(2 * d + 1))
        )
        a = d * p - poly(z) * p.diff()
        c = a.diff() * p - a * p.diff()
        assert a.gcd(p).degree() == c.gcd(p).degree() == 0
        roots = c.intervals(inf=0, sup=1, eps=s.Rational(1, 10**70))
        assert d % 2 == 0 or not roots
        for I, m in roots:
            den = bound(p, I)
            assert den[0] * den[1] > 0
            vals = [x / y for x in bound(a, I) for y in den]
            assert (min(vals) > -s.Rational(1, 2) and max(vals) < 0) or (
                min(vals) > d and max(vals) < d + 6 and m == 1
            )
    print("D7 curvature through d=33 passed", flush=True)


def resonance():
    # Test the final candidate slope by squarefreeness of
    # (d-3) z P' +4dP, retaining full degree modulo the prime.
    for d in range(4, 114, 2):
        data = [
            (-1) ** j * comb(d - abs(j - d) + 11, 11) * ((d - 3) * j + 4 * d)
            for j in range(2 * d + 1)
        ]
        for p in (10007, 10009, 10037, 10039, 10061):
            f = s.Poly.from_list(data[::-1], z, modulus=p)
            if f.degree() == 2 * d and f.gcd(f.diff()).degree() == 0:
                break
        else:
            raise AssertionError(d)
    print("D7 last possible slope excluded through d=112", flush=True)


def orbit_table():
    C = graph(8)
    den, B = inverses(C)
    rr = [matvec(B, a) for a in positive(C)]
    assert den == 1 and len(rr) == 120
    top = B[0]
    queue = deque([top])
    sign = {top: 1}
    while queue:
        a = queue.popleft()
        for j, k in enumerate(matvec(C, a)):
            if not k:
                continue
            b = a[:j] + (a[j] - k,) + a[j + 1 :]
            if b in sign:
                assert sign[b] == -sign[a]
                continue
            sign[b] = -sign[a]
            queue.append(b)
    assert len(sign) == 2160
    rows = []
    for a, sg in sign.items():
        h = matvec(C, a)
        perp = [b for b in rr if not dot(h, b)]
        assert len(perp) == 42
        rows.append((sum(a), a[-1], sg, [(sum(b), b[-1]) for b in perp]))

    def alternate(d):
        h = sum(top) + top[-1] * d
        c = [0] * (2 * h + 1)
        for a, b, sg, perp in rows:
            c[h + a + b * d] += sg * prod(i + j * d for i, j in perp)
        return s.Poly.from_list(c[::-1], z, domain=s.QQ)

    return alternate, rr


def peaks():
    alternate, roots = orbit_table()
    bottom = alternate(0)
    assert bottom.monic() == poly((z - 1) ** 64 * (z**2 - 1) ** 14)
    orbital(alternate, 46, 78, 20, 10 + 8 * z * (z + 29) / 248)
    boxes()
    previous = None
    for d in range(1, 21):
        f = alternate(d).exquo(bottom)
        k = 2 * d
        dim = prod(s.Rational(sum(b) + d * b[-1], sum(b)) for b in roots)
        var = s.Rational(8 * d * (d + 29), 248)
        assert f(1) == dim and f.degree() == 2 * k
        assert all(f.nth(k + j) == f.nth(k - j) >= 0 for j in range(k + 1))
        assert 2 * sum(f.nth(k + j) * j * j for j in range(1, k + 1)) == dim * var
        H = poly(
            sum(2 * f.nth(k + j) * j * s.chebyshevu(j - 1, z) for j in range(1, k + 1))
            / (dim * var)
        )
        G = poly(1 - z * z) * H * H
        critical = poly(z) * H - poly(1 - z * z) * H.diff()
        intervals = critical.intervals(inf=-1, sup=1, eps=s.Rational(1, 10**52))
        lo, hi = map(max, zip(*(bound(G, I) for I, _ in intervals)))
        assert 0 < lo <= hi and (previous is None or hi < previous)
        previous = lo
    print("E8 normalized compact peaks through d=20 passed", flush=True)


def jensen():
    C = graph(8)
    _, B = inverses(C)
    J = range(1, 7)
    D = shape(C, J)
    den, N = inverses(D)
    roots = [tuple(k // den for k in matvec(N, v)) for v in positive(D)]

    def dim(lam):
        return prod(s.Rational(sum(b) + dot(b, lam), sum(b)) for b in roots)

    @lru_cache(None)
    def mean(mu, i, active):
        high = tuple(-C[i][j] for j in J)
        shifts = orbit(D, high)
        assert len(shifts) == (32 if i == 0 else 12)
        assert set(sum(shifts, ())) == {-1, 0, 1}
        num = [0] * 6
        total = 0
        for w in shifts:
            top = tuple(a + b for a, b in zip(w, mu))
            if min(top) < 0:
                continue
            n = dim(top)
            if not active and w == high:
                continue
            total += n
            for j, x in enumerate(matvec(N, w)):
                num[j] += n * x
        assert total > 0
        assert total + (
            0 if active else dim(tuple(a + b for a, b in zip(mu, high)))
        ) == len(shifts) * dim(mu)
        return [x / (total * den) for x in num]

    def good(lam):
        a, b = dot(B[0], lam), dot(B[7], lam)
        mu = lam[1:7]
        assert 2 * a > 2 * b > a
        return all(
            a * x + b * y >= 0
            for x, y in zip(mean(mu, 0, lam[0] > 0), mean(mu, 7, lam[7] > 0))
        )

    count = {}
    for lam in product(range(2), repeat=8):
        if not any(lam[1:7]):
            continue
        k = lam[0], lam[7]
        count[k] = count.get(k, 0) + int(good(lam))
    print(
        "Binary inner-support labels passing the sufficient test, by active ends", count
    )
    assert count == {(0, 0): 59, (0, 1): 62, (1, 0): 63, (1, 1): 63}


if __name__ == "__main__":
    jensen()
    curvature()
    resonance()
    peaks()
