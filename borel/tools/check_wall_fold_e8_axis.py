"""Exact E8 compact-axis proof in WALL_FOLD_E8_PARITY.md.

Run python tools/check_wall_fold_e8_axis.py with SymPy.
With sage -python, add --modular to independently rerun the small cases
using a residue-field separation test. The standard proof is over Q.
"""
import sys
import sympy as s, math as m
from itertools import product
from math import comb

R = s.Rational
z, u, t = s.symbols("z u t")
A = (
    1,
    R(1, 62),
    R(3, 3875),
    R(1, 16275),
    R(11959, 1765233000) - u / R(10591398000),
    R(4937, 5178016800) - u / R(15534050400),
)


def roots_E8():
    C = 2 * s.eye(8)
    for i, j in [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)]:
        C[i - 1, j - 1] = C[j - 1, i - 1] = -1
    B = C.inv()
    seen = set()
    todo = [tuple(1 * (j == i) for i in range(8)) for j in range(8)]
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        row = C * s.Matrix(p)
        for i, v in enumerate(row):
            q = p[:i] + (p[i] - int(v),) + p[i + 1 :]
            if min(q) >= 0 and q not in seen:
                todo.append(q)
    return B, seen


B, roots = roots_E8()
assert len(roots) == 120
assert [R(sum(sum(x) ** k for x in roots), 620 ** (k // 2)) for k in [2, 4, 6]] == [
    30,
    18,
    15,
]
urho = R(sum(sum(x) ** 8 for x in roots), 620**4)
M = [s.Integer(1)]
for j in range(1, len(A)):
    M.append(
        s.expand(
            A[j] * (62 * (1 + z)) ** j
            - sum(
                s.binomial(2 * j, 2 * k)
                * M[k]
                * A[j - k].subs(u, urho)
                * (62 * z) ** (j - k)
                for k in range(j)
            )
        )
    )
lower = sum(
    (-1) ** i * M[i + 1] * t ** (2 * i + 1) / s.factorial(2 * i + 1) for i in range(4)
)
upper = lower + M[5] * t**9 / s.factorial(9)


def positive(poly):
    """Check positivity on the unit square by the tensor Bernstein basis."""
    p = s.Poly(poly, t, z)
    terms = p.terms()
    nt, nz = p.degree_list()
    b = lambda i, k, n: R(comb(i, k), comb(n, k))
    vals = [
        sum(c * b(i, k, nt) * b(j, l, nz) for (k, l), c in terms)
        for i, j in product(range(nt + 1), range(nz + 1))
    ]
    print("positive Bernstein entries", len(vals), "minimum", min(vals))
    assert min(vals) > 0


h = R(107, 100)
peak = R(605, 1000)
T = R(1815, 1000) + R(1325, 10000) * z
sine = T - z * T**3 / 60 + z**2 * T**5 / 12000 - z**3 * T**7 / 5040000
positive((peak * sine - R(108, 100)).subs(z, 2 * z))
positive((M[2] - h**2 * M[3] / 6).subs(z, 2 * z))
positive((1 - h**2 * M[2] / 6).subs(z, 2 * z))
for U in [R(25, 2), 30]:
    positive((lower.subs(t, 1) - peak).subs(u, U).subs(z, 2 * z))
    positive((-upper.diff(t)).subs(t, h + (R(3, 2) - h) * t).subs(u, U).subs(z, 2 * z))
    positive(
        (peak - upper).subs(t, R(3, 2) + (T - R(3, 2)) * t).subs(u, U).subs(z, 2 * z)
    )


def small(i=0, labels=(0,) * 8):
    """Generate all small weights once in weakly increasing node order."""
    D = sum(
        B[i, j] * labels[i] * (2 + labels[j]) for i, j in product(range(8), repeat=2)
    )
    if D >= 310:
        return
    if D:
        yield labels, R(D, 62)
    for j in range(i, 8):
        yield from small(j, labels[:j] + (1 + labels[j],) + labels[j + 1 :])


def orbit():
    """Store each conjugate of omega_1 and the transverse alternation data."""
    C = B.inv().tolist()
    todo = [tuple(map(int, B.row(0)))]
    seen = set()
    data = []
    while todo:
        v = todo.pop()
        if v in seen:
            continue
        seen.add(v)
        simple = [int(sum(k * x for k, x in zip(row, v))) for row in C]
        signs = [(b, sum(x * y for x, y in zip(b, simple))) for b in roots]
        zero = [b for b, h in signs if h == 0]
        assert len(zero) == 42
        data.append((v, (-1) ** sum(h < 0 for b, h in signs), zero))
        todo.extend(v[:j] + (x - simple[j],) + v[j + 1 :] for j, x in enumerate(v))
    assert len(data) == 2160
    return data


data = orbit()


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def alt(labels):
    x = tuple(i + 1 for i in labels)
    D = dot(data[0][0], x)
    c = [0] * (2 * D + 1)
    for v, sgn, rr in data:
        c[D + dot(v, x)] += sgn * m.prod(dot(a, x) for a in rr)
    return s.Poly.from_list(c, t, domain=s.QQ)


base = alt((0,) * 8)


def bound(p, interval):
    """Rational interval Horner enclosure."""
    a, b = interval
    c = d = 0
    for x in p.all_coeffs():
        vals = [a * c, a * d, b * c, b * d]
        c, d = x + min(vals), x + max(vals)
    return c, d


def peaks(labels, var):
    """Isolate all nonzero absolute extrema and certify a unique upper winner."""
    p = alt(labels).exquo(base)
    d = p.degree() // 2
    assert p.degree() == 2 * d and p == s.Poly.from_list(
        list(reversed(p.all_coeffs())), t, domain=s.QQ
    )
    assert p(1) == m.prod(R(dot(a, [l + 1 for l in labels]), sum(a)) for a in roots)
    assert 2 * sum(p.nth(d + j) * j * j for j in range(1, d + 1)) == p(1) * var
    P = s.Poly(
        sum(j * p.nth(d + j) * s.chebyshevu(j - 1, t) for j in range(1, d + 1)), t
    )
    H = P * s.Poly(t, t) - P.diff() * s.Poly(1 - t * t, t)
    G = P * P * s.Poly(1 - t * t, t)
    iv = H.intervals(eps=R(1, 10**26), inf=-1, sup=1)
    top = max(iv, key=lambda s: bound(G, s[0])[0])
    I, k = top
    assert k == 1 and 0 < I[0] and I[1] < 1
    assert bound(G, I)[0] > 0 and all(
        bound(G, I)[0] > bound(G, J)[1] for J, l in iv if (J, l) != top
    )
    assert bound(H.diff(), I)[0] > 0 and bound(P, I)[0] > 0
    r = R(135, 100) ** 2 / var
    assert I[0] > 1 - r / 2 + r * r / 24, (labels, I, var)
    return d


def check_moments():
    """Recompute the input table from two rows of the alternating sum.
    Weyl invariant dimensions in degrees 0,2,4,6,8,10 are 1,1,1,1,2,2.
    """
    rows = set()
    for labels in [(0,) * 8, (1,) + (0,) * 7]:
        x = tuple(i + 1 for i in labels)
        q = (s.Matrix(x).T * B * s.Matrix(x))[0]
        angle = R(sum(dot(b, x) ** 8 for b in roots), q**4)
        rows.add(angle)
        p = alt(labels)
        n = p.degree() // 2

        def c(k):
            return sum(v * (j[0] - n) ** k for j, v in p.terms()) / s.factorial(k)

        assert all(c(k) == 0 for k in range(78))
        for j, f in enumerate(A):
            assert s.factorial(2 * j) * c(78 + 2 * j) / c(78) == q**j * s.sympify(
                f
            ).subs(u, angle)
    assert len(rows) == 2
    print("Weyl invariant interpolation through degree ten verified")


check_moments()
cases = list(small())
assert len(cases) == 30 and len(set(cases)) == 30
heights = [peaks(l, v) for l, v in cases]
print("All 30 compact tests pass. Maximum axis height", max(heights))
if "--modular" in sys.argv:
    from check_e8_weyl_parity import certificate

    results = [certificate(l) for l, v in cases]
    print("All 30 modular tests pass, primes", sorted({r[2] for r in results}))
