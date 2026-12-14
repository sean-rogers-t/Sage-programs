"""Exact moment and pole controls for the E7 angular pencils in 13,1 and 24,2.

Two independent character calculations and bounded-degree recurrences
for all shifted labels n >= 2. Run python -B tools/check_e7_all_outer.py.
"""

from fractions import Fraction as F
from itertools import product
from math import comb, prod


def add(*terms):
    r = [0] * max(len(a) for a in terms)
    for a in terms:
        for j, b in enumerate(a):
            r[j] += b
    while r and not r[-1]:
        r.pop()
    return r


def mul(*terms):
    q = [1]
    for a in terms:
        if isinstance(a, (int, F)):
            a = [a]
        z = [0] * (len(a) + len(q) - 1)
        for i, b in enumerate(a):
            for j, c in enumerate(q):
                z[i + j] += b * c
        q = z
    return q


def jt(m, n, blue):
    # Jacobi-Trudi on the one-letter specialization.
    def h(t):
        return [comb(t - j + m - 2, m - 2) for j in range(t + 1)]

    if m == 6:
        if not blue:
            return add(mul(h(n), h(n)), mul(-1, h(n + 1), h(n - 1)))
        return add(
            mul(h(n + 1), h(n), h(1)),
            mul(-1, h(n + 1), h(n + 1)),
            mul(-1, h(n + 2), h(n - 1), h(1)),
            mul(h(n + 3), h(n - 1)),
        )
    j = 7 - m
    H = lambda t: comb(t + j - 1, j - 1)
    if not blue:
        return mul(H(n), h(n))
    return add(mul(H(n + 1), h(n), h(1)), mul(j * H(n) - 2 * H(n + 1), h(n + 1)))


def dim(lam):
    d = prod(
        1 + F(a - b, j - i)
        for i, a in enumerate(lam)
        for j, b in enumerate(lam)
        if i < j
    )
    assert d.denominator == 1
    return int(d)


def gl1(lam):
    # Interlacing GL_m -> GL_1 x GL_{m-1}
    out = [0] * (sum(lam) + 1)
    for mu in product(*(range(b, a + 1) for a, b in zip(lam, lam[1:]))):
        out[sum(lam) - sum(mu)] += dim(mu)
    assert sum(out) == dim(lam)
    return add(out)


def branch(m, n, blue):
    if m == 6:
        return gl1((n + blue, n, int(blue), 0, 0, 0))
    j = 7 - m
    row = lambda m, k: (k,) + (0,) * (m - 1)
    hook = lambda m: (n, 1) + (0,) * (m - 2)
    if not blue:
        return mul(dim(row(j, n)), gl1(row(m, n)))
    return add(
        mul(dim(hook(j)), gl1(row(m, n + 1))), mul(dim(row(j, n + 1)), gl1(hook(m)))
    )


def radial(m, d, q, k, y=1):
    return sum(b * (m * i - d) ** k * y**i for i, b in enumerate(q))


def coefficients(values):
    # Newton coefficients of the polynomial part, including the zeroth value.
    out = []
    while values:
        out.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return out


def positive(v):
    return v[0] > 0 and min(v) >= 0


def recover(t, y, r=10):
    # Recover the exact two polynomial parts by applying (E-y)^(r+1).
    p = t.copy()
    for _ in range(r + 1):
        p = [b - y * a for a, b in zip(p, p[1:])]
    # Newton basis binomial(n-2,j), E-y equals (1-y) plus a left shift.
    w = coefficients(p)
    for _ in range(r + 1):
        for i in reversed(range(r + 1)):
            w[i] = (w[i] - (0 if i == r else w[i + 1])) / (1 - y)
    parts = [sum(a * comb(j, i) for i, a in enumerate(w)) for j in range(len(t))]
    z = coefficients([(b - a) / y ** (j + 2) for j, (a, b) in enumerate(zip(parts, t))])
    assert not any(z[r + 1 :])
    return w, z[: r + 1]


def check(m, blue):
    a = 2 if m == 6 else 1
    y = F(-a, m - a)
    p = jt(m, 1, False)
    assert p == branch(m, 1, False)
    assert radial(m, a, p, 2, y) == 0 and radial(m, a, p, 0, y) != 0
    assert radial(m, a, p, 3) == (m - 2 * a) * radial(m, a, p, 2)
    tangent = []
    poles = []
    for n in range(2, 24):
        q = jt(m, n, blue)
        assert q == branch(m, n, blue)
        d = a * (n + int(blue))
        tangent.append(radial(m, d, q, 3) - (m - 2 * a) * radial(m, d, q, 2))
        poles.append(radial(m, d, q, 2, y))
    c = coefficients(tangent)
    assert not any(c[14:])
    assert positive(c)
    f, g = recover(poles, y)
    plus = [a + b for a, b in zip(f, g)]
    minus = [a - b for a, b in zip(f, g)]
    assert positive(plus) and positive(minus)

    def summary(v):
        j = max(i for i, b in enumerate(v) if b)
        assert min(v[: j + 1]) > 0
        return f"{j} / {v[0]}"

    print(
        "size",
        m,
        "second" if blue else "first",
        "degree / initial value",
        summary(c),
        summary(plus),
        summary(minus),
    )
    # Triangular formulas reconstructed from Newton coefficients.
    for j in range(22):
        val = lambda w: sum(comb(j, i) * a for i, a in enumerate(w))
        assert poles[j] == val(f) + y ** (j + 2) * val(g)
        assert tangent[j] == val(c)


if __name__ == "__main__":
    for m, blue in product([3, 4, 6], [False, True]):
        check(m, blue)
