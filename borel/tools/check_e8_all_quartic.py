"""Quartic D6 target test. Run under sage -python from borel."""
from functools import lru_cache, reduce
from itertools import combinations_with_replacement
from random import Random
from sage.all import QQ, vector, matrix, PolynomialRing, prod, binomial
from check_e8_all_competitor import (
    R,
    a,
    b,
    c,
    d,
    e,
    h,
    I,
    VARS,
    inner,
    POWER,
    harmonics,
)

L = [a, b, c, h, d, e]
powr = list(POWER)
for n in (16, 17, 18):
    powr.append(sum((-1) ** (k + 1) * I[k] * powr[n - k] for k in range(1, 7)))


def fourth(H):
    p = H.gradient()
    r = p[5]
    t = [2 * (-1) ** k * sum(I[i - k] * p[i] for i in range(k, 5)) for k in range(5)]
    Y = PolynomialRing(R, "y")
    w = Y(t)
    f = r**4 * (e**2 - 2 * d * h**2) + 4 * r**3 * h * e * t[0]
    for j in range(1, 5):
        for k, z in enumerate((w**j).list()):
            if k + j >= 2 and z:
                f += binomial(4, j) * (r * h) ** (4 - j) * powr[k + j - 2] * z
    return f


@lru_cache(None)
def quartic(l):
    F = harmonics(l)
    Q = harmonics(4 * l - 4)
    k = len(F)
    ix = list(combinations_with_replacement(range(k), 4))
    lines = [tuple(row.count(i) for i in range(k)) for row in ix]
    V = matrix(QQ, [[prod(v[j] for j in t) for t in ix] for v in lines]).inverse()
    Fs = [sum(f * c0 for f, c0 in zip(F, v)) for v in lines]

    def polar(x):
        return [sum(t * y for t, y in zip(v, x)) for v in V]

    sq = polar([inner(f, f) ** 2 for f in Fs])
    fo = polar([fourth(f) for f in Fs])
    return Q, sq, fo, ix


def make(l, u):
    """A square involving u and only lower variables has low weight at least twice wt(u)."""
    Q, x, y, ix = quartic(l)
    F = Q + x + y
    n = len(F)
    data = [f.dict() for f in F]
    terms = sorted(set().union(*(set(row) for row in data)))
    j = VARS.index(u)
    low = [VARS.index(z) for z in L[: L.index(u) + 1]]
    wg = [1, 2, 3, 4, 5, 3]

    def cost(v):
        return sum(v[i] * wg[i] for i in low)

    rows = [m for m in terms if cost(m) < 2 * wg[j] or (u == a and m[0] < 2)]
    M = matrix(QQ, len(rows), n, lambda i, k: data[k].get(rows[i], 0))
    return F, M, j, terms


def form(l, u, field=QQ):
    Q, X, Y, ix = quartic(l)
    F, M, j, terms = make(l, u)
    B = M.right_kernel().basis_matrix()
    r = B.nrows()
    if not r:
        return None
    A = PolynomialRing(field, r, "x")
    y = vector(A, A.gens()) * B.change_ring(A)
    data = {}
    for k, f in enumerate(F):
        for m, v in f.dict().items():
            z = m[j]
            w = tuple(m[:j]) + tuple(m[j + 1 :])
            d0 = data.setdefault(z, {})
            d0[w] = d0.get(w, 0) + field(v) * y[k]
    data = {
        i: {m: f for m, f in d.items() if f} for i, d in data.items() if any(d.values())
    }
    rows = [(v, b) for b in range(2) for v in ix]
    R = {}
    relations = set()
    for i, (t, b) in enumerate(rows):
        for k, (v, c0) in enumerate(rows[: i + 1]):
            X = y[len(Q) + k] * y[len(Q) + i]
            tag = (tuple(sorted(t + v)), b + c0)
            if tag in R:
                relations.add(X - R[tag])
            else:
                R[tag] = X
    return A, data, list(relations), y


def disc(co):
    a, b, c, *tail = co
    if not tail:
        return b**2 - 4 * a * c
    d = tail[0]
    if len(tail) == 1:
        return (
            b * b * c * c
            - 4 * a * c**3
            - 4 * b**3 * d
            - 27 * a * a * d * d
            + 18 * a * b * c * d
        )
    e = tail[1]
    assert len(tail) == 2
    return (
        4 * (12 * a * e - 3 * b * d + c**2) ** 3
        - (
            72 * a * c * e
            + 9 * b * c * d
            - 27 * d * d * a
            - 27 * b * b * e
            - 2 * c**3
        )
        ** 2
    ) / 27


def evaluate(D, m, vals, A):
    out = []
    for k in range(m + 1):
        f = D.get(k, {})
        out.append(
            sum(
                (c0 * prod(v**a0 for a0, v in zip(e0, vals)) for e0, c0 in f.items()),
                A.zero(),
            )
        )
    return out


def small(l, u):
    row = form(l, u)
    if row is None:
        return
    A, D, J, y = row
    q = len(quartic(l)[0])
    m = len(quartic(l)[1])
    assert max(D) <= 3
    for k in range(max(D), 1, -1):
        conditions = J + [z for r in D if r > k for z in D[r].values()]
        rng = Random(554321)
        for _ in range(65):
            conditions.append(
                disc(evaluate(D, k, [QQ(rng.randint(1, 10)) for _ in range(5)], A))
            )
        G = A.ideal(conditions)
        # Necessary conditions imply zero Q and either zero fourth
        # coefficient or the axis case on the odd basis vector.
        H = list(y[:q]) + list(y[q + m :])
        if l == 6:
            assert harmonics(l)[-1] == h
            H.pop()
            H += [y[-1] * (y[-1 - m] + y[-1])]
        for t in H:
            assert G.reduce(t**8) == 0, (l, u, k, t)
        print("degree", l, "variable", u, "degree in variable", k, "passed", flush=True)


def structured(u, field=QQ):
    """Degree ten. Three coefficients of H and projective norm and fourth coefficients."""
    Q, X, Y, ix = quartic(10)
    V = PolynomialRing(field, "x0,x1,x2,r,s")
    x = V.gens()
    y = [c0 * prod(x[j] for j in v) for c0 in x[-2:] for v in ix]
    F, M, j, terms = make(10, u)
    D = {}
    eq = []
    for k, f in enumerate(X + Y):
        for m, v in f.dict().items():
            z = m[j]
            w = tuple(m[:j]) + tuple(m[j + 1 :])
            g = D.setdefault(z, {})
            g[w] = g.get(w, 0) + field(v) * y[k]
    D = {i: {m: f for m, f in d.items() if f} for i, d in D.items() if any(d.values())}
    for row in M:
        eq.append(sum(field(x0) * v for x0, v in zip(row, y)))
    return V, D, [f for f in eq if f], y


def reducing(u, chart, field=QQ):
    V, D, J, y = structured(u, field)
    T = PolynomialRing(field, "x,y,r")
    x, y, r = T.gens()
    b = field(1133)
    if chart == 0:
        sub = [(1 + 9257 * x) / b, x, y, r, 1]
    if chart == 1:
        sub = [9257 / b, 1, y, r, 1]
    if chart == 2:
        sub = [0, 0, 1, r, 1]
    f = V.hom(sub, T)
    A = {k: {m: f(v) for m, v in d.items() if f(v)} for k, d in D.items()}
    return T, {k: g for k, g in A.items() if g}, [f(w) for w in J if f(w)]


def check_ten():
    assert [int(f.monomial_coefficient(e)) for f in harmonics(10)] == [
        -46453,
        379537,
        0,
    ]
    # Normalization r*N^2+M with M=the sum of fourth powers.
    for u in L:
        V, D, J, y = structured(u)
        x0, x1, x2, r, s = V.gens()
        W = V.ideal(J + [s - 1])
        assert W.reduce((1133 * x0 - 9257 * x1) ** 10) == 0 or u == e
        if u in (a, b, c, h):
            assert not W.reduce(x0**12) and not W.reduce(x1**12)
        if u in (a, b, c):
            assert not W.reduce(x2**12)
    for u, t in [(h, 2), (d, 1), (d, 2), (e, 1), (e, 2), (e, 0)]:
        T, D, J = reducing(u, t)
        assert not J
        print("chart", u, t, "degree", max(D), flush=True)
        if max(D) < 2:
            continue
        x, y, r = T.gens()
        k = max(D)
        assert k == 2 or T.ideal(list(D[k].values())).dimension() == -1
        if u == e and t == 0:
            rows = [(0, 0, 1, 0, j) for j in range(-3, 5)]
            rows.extend([(1, 0, 0, 0, 0), (0, 1, 0, 0, 0)])
        elif u == d:
            rows = [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0)]
        else:
            rows = [
                (1, 1, 1, 1, 1),
                (1, 2, 3, 4, 5),
                (-1, -1, 0, -1, 0),
                (1, 0, 1, 1, 3),
                (3, 1, 4, 1, 5),
            ]
        eq = []
        for row in rows:
            cc = evaluate(D, k, list(map(QQ, row)), T)
            v = disc(cc) if k <= 4 else PolynomialRing(T, "z")(cc).discriminant()
            if not v:
                continue
            D0 = T.ideal(eq + [prod(f for f, g in v.factor())])
            eq = list(D0.groebner_basis())
            if D0.dimension() == -1:
                break
        if u == h:
            assert not D0.reduce(r + 1)
        else:
            assert D0.dimension() == -1


def main():
    for l in (4, 6, 8, 10):
        Q, X, Y, ix = quartic(l)
        F = Q + X + Y
        D = [v.dict() for v in F]
        ms = sorted(set().union(*(set(row) for row in D)))
        assert matrix(
            QQ, len(F), len(ms), lambda i, j: D[i].get(ms[j], 0)
        ).rank() == len(F)
        print("independent", l, len(F), flush=True)
        if l == 10:
            check_ten()
        else:
            for u in L:
                small(l, u)
        if l in (6, 10):
            f = harmonics(l)[-1]
            assert f.subs({h: 0}) == 0
            delta = inner(f, f) ** 2 - fourth(f)
            assert reduce(lambda a, b: a.gcd(b), [delta] + list(delta.gradient())) == h
    print("PASS low quartic test. Only radial or the hyperplane through h remains.")


if __name__ == "__main__":
    main()
