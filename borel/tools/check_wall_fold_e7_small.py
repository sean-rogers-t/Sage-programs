"""Exact low-variance checks in WALL_FOLD_E7_PARITY.md.

Run with Python and SymPy. The ordinary and perpendicular-root twist
characters are computed by transverse Weyl denominator cancellation.
"""
import sympy as s
from itertools import product
import math

R = s.Rational
C = 2 * s.eye(7)
for i, j in [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]:
    C[i - 1, j - 1] = C[j - 1, i - 1] = -1
B = C.inv()


def small(bound, labels=(0,) * 7, i=0):
    l = s.Matrix(labels)
    Q = (l.T * B * (l + 2 * s.ones(7, 1)))[0]
    var = 2 * Q / 133
    if var >= bound:
        return
    if var:
        yield labels, var
    for j in range(i, 7):
        yield from small(bound, labels[:j] + (labels[j] + 1,) + labels[j + 1 :], j)


def roots():
    todo = [tuple(int(i == j) for i in range(7)) for j in range(7)]
    seen = set()
    while todo:
        b = todo.pop()
        if b in seen:
            continue
        seen.add(b)
        for i, x in enumerate(C * s.Matrix(b)):
            k = b[:i] + (b[i] - int(x),) + b[i + 1 :]
            if min(k) >= 0 and k not in seen:
                todo.append(k)
    assert len(seen) == 63
    return sorted(seen)


rr = roots()
dot = lambda x, y: sum(a * b for a, b in zip(x, y))
rows = [tuple(map(int, C.row(i))) for i in range(7)]


def cv(x):
    return tuple(dot(r, x) for r in rows)


def pairs(twist):
    # Transport the root axis and twisting coroot modulo twice the lattice.
    a = tuple(map(int, B.row(0)))
    b = next(r for r in rr if dot(r, cv(a)) == 0) if twist else (0,) * 7
    todo = [(a, tuple(x % 2 for x in b), 1)]
    seen = {}
    while todo:
        a, b, sg = todo.pop()
        if (a, b) in seen:
            assert seen[a, b][0] == sg
            continue
        h, k = cv(a), cv(b)
        idx = tuple(i for i, r in enumerate(rr) if not dot(h, r) and not dot(k, r) % 2)
        seen[a, b] = (sg, idx)
        for j in range(7):
            if h[j] == 0 and k[j] % 2 == 0:
                continue
            todo.append(
                (
                    a[:j] + (a[j] - h[j],) + a[j + 1 :],
                    b[:j] + ((b[j] - k[j]) % 2,) + b[j + 1 :],
                    -sg,
                )
            )
    assert (len(seen), len(idx)) == ((3780, 14) if twist else (126, 30))
    return seen


t = s.Symbol("x")


def alternate(d, labels):
    x = tuple(i + 1 for i in labels)
    D = dot(tuple(map(int, B.row(0))), x)
    vals = [0] * (2 * D + 1)
    r = [dot(b, x) for b in rr]
    for (a, b), (sg, idx) in d.items():
        vals[D - dot(a, x)] += sg * (-1) ** dot(b, x) * math.prod(r[i] for i in idx)
    return D, s.Poly.from_list(vals, t, domain=s.QQ)


def polys(tw):
    d = pairs(tw)
    h, q = alternate(d, (0,) * 7)
    # Check the specialized denominator separately via its product.
    a, b = next(iter(d))
    binom = s.Poly(1, t)
    for root in rr:
        m, r = dot(cv(a), root), dot(cv(b), root) % 2
        if m:
            binom *= s.Poly(t**m - (-1) ** r, t)
    assert binom.monic() == q.monic()

    def P(labels):
        g, p = alternate(d, labels)
        v = p.exquo(q)
        assert v.as_expr() != 0 or tw
        return g - h, v

    return P


plain = polys(False)
twist = polys(True)


def bound(p, interval):
    a, b = interval
    c = d = 0
    for x in p.all_coeffs():
        vals = [a * c, a * d, b * c, b * d]
        c, d = x + min(vals), x + max(vals)
    return c, d


def peak(labels, var):
    d, p = plain(labels)
    assert p.degree() == 2 * d and p == s.Poly.from_list(
        list(reversed(p.all_coeffs())), t, domain=s.QQ
    )
    assert p(1) == math.prod(R(dot(a, [l + 1 for l in labels]), sum(a)) for a in rr)
    assert 2 * sum(p.nth(d + j) * j * j for j in range(1, d + 1)) == p(1) * var
    P = s.Poly(
        sum(j * p.nth(d + j) * s.chebyshevu(j - 1, t) for j in range(1, d + 1)), t
    )
    H = P * s.Poly(t, t) - P.diff() * s.Poly(1 - t * t, t)
    G = P * P * s.Poly(1 - t * t, t)
    iv = H.intervals(eps=R(1, 10**26), inf=-1, sup=1)
    top = max(iv, key=lambda s: bound(G, s[0])[0])
    I, k = top
    assert k == 1 and 0 <= I[0] and I[1] < 1
    assert bound(G, I)[0] > 0 and all(
        bound(G, I)[0] > bound(G, J)[1] for J, l in iv if (J, l) != top
    )
    assert bound(H.diff(), I)[0] > 0 and bound(P, I)[0] > 0
    r = R(135, 100) ** 2 / var
    assert I[0] > 1 - r / 2 + r * r / 24, (labels, I, var)
    assert 2 * sum(p.nth(d + j) * j**4 for j in range(1, d + 1)) < 3 * p(1) * var**2
    ix = B * s.Matrix(labels)
    if any(not v.is_integer for v in ix):
        l, w = twist(labels)
        assert l == d
        S = sum(abs((j - d) * w.nth(j)) for j in range(2 * d + 1))
        assert all(
            w.nth(j).is_integer
            and abs(w.nth(j)) <= p.nth(j)
            and (w.nth(j) - p.nth(j)) % 2 == 0
            for j in range(2 * d + 1)
        )
        assert S * S < 4 * bound(G, I)[0], labels
    return d


cases = list(small(4))
assert len(cases) == 243 and min(v for l, v in cases) == R(3, 7)
print("faithful", sum(any(not x.is_integer for x in B * s.Matrix(l)) for l, v in cases))
print("maximum axis height", max(peak(l, v) for l, v in cases))
print("PASS all 243 small E7 weights")
