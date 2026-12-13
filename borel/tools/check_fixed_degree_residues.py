"""Checks for FIXED_DEGREE_RESIDUES.md. Python 3.9+ with SymPy.

With Sage also try: sage -python tools/check_fixed_degree_residues.py --resultants
"""

from collections import Counter
from functools import lru_cache
from math import factorial, gcd, prod
import sys
import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def cartan(n):
    c = 2 * s.eye(n)
    for i, j in [(1, 3), (2, 4)] + [(i, i + 1) for i in range(3, n)]:
        c[i - 1, j - 1] = c[j - 1, i - 1] = -1
    return c


def order(c):
    # Recognize the simply laced components after any deletion.
    unseen = set(range(c.rows))
    answer = 1
    while unseen:
        component = set()
        todo = [next(iter(unseen))]
        while todo:
            i = todo.pop()
            if i not in unseen:
                continue
            component.add(i)
            unseen.remove(i)
            todo.extend(j for j in unseen if c[i, j])
        m = len(component)
        fork = [
            i for i in component if sum(int(bool(c[i, j] < 0)) for j in component) == 3
        ]
        if not fork:
            answer *= factorial(m + 1)
        else:
            t = fork[0]
            ends = [
                i
                for i in component
                if c[i, t] < 0 and sum(int(bool(c[i, j] < 0)) for j in component) == 1
            ]
            answer *= (
                2 ** (m - 1) * factorial(m)
                if len(ends) >= 2
                else {6: 51840, 7: 2903040, 8: 696729600}[m]
            )
    return answer


def indices():
    for n, expected in [
        (6, [27, 72, 216, 720, 216, 27]),
        (7, [126, 576, 2016, 10080, 4032, 756, 56]),
        (8, [2160, 17280, 69120, 483840, 241920, 60480, 6720, 240]),
    ]:
        c = cartan(n)
        o = [order(c) // order(c.minor_submatrix(i, i)) for i in range(n)]
        assert o == expected
        print("E", n, "orbit sizes", o, "gcd", gcd(*o))
        if n in [6, 8]:
            pair = [1, 3] if n == 6 else [0, 7]
            keep = sorted(set(range(n)) - set(pair))
            mult = order(c) // order(c.extract(keep, keep)) // gcd(*o)
            assert mult == (160 if n == 6 else 126)
    assert [sum(z) for z in cartan(6).inv().tolist()] == [8, 11, 15, 21, 15, 8]


def reflect(c, a):
    assert (a.T * c * a)[0] == 2
    return s.eye(c.rows) - a * a.T * c


def sign_changes(c, r):
    e = s.eye(r)
    b = s.Matrix.hstack(
        *([e[:, i] - e[:, i + 1] for i in range(r - 1)] + [e[:, r - 2] + e[:, r - 1]])
    )
    embed = s.eye(c.rows)[:, list(range(r, 2, -1)) + [2, 1]]
    assert embed.T * c * embed == b.T * b
    for i in range(r - 1):
        a = e[:, i] - e[:, i + 1]
        d = e[:, i] + e[:, i + 1]
        yield reflect(c, embed * b.inv() * a) * reflect(c, embed * b.inv() * d)


def index(gens, cols):
    m = s.Matrix.hstack(*[(g - s.eye(g.rows)) * cols for g in gens])
    diag = smith_normal_form(m.applyfunc(int), domain=s.ZZ).diagonal()
    return sorted(abs(x) for x in diag)


def fixed():
    c = cartan(6)
    g = [reflect(c, s.eye(6)[:, i]) for i in range(6)]
    assert index([g[0] * g[2], g[4] * g[5]], s.eye(6)) == [0, 0, 1, 1, 1, 1]
    c = cartan(7)
    a = list(sign_changes(c, 6))
    assert index(a, s.eye(7)) == [0] + [1] * 6
    assert index(a, c.inv()) == [0] + [1] * 6  # in root basis
    assert all(
        x.q == 1 for x in c.inv()[0, :]
    )  # primitive height gives extra two-torsion on P
    c = cartan(8)
    assert index(list(sign_changes(c, 7)), s.eye(8)) == [0] + [1] * 7
    a = list(sign_changes(c, 6))
    t = s.Matrix([2, 2, 3, 4, 3, 2, 1, 0])
    r = reflect(c, t)
    assert all(g * r == r * g for g in a)
    assert index(a + [r], s.eye(8)) == [0] + [1] * 6 + [2]
    assert all(all(int(x) % 2 == 0 for x in (g - s.eye(8))[0, :]) for g in a + [r])
    print("All fixed-lattice and extra sign tests passed.")


def values():
    assert (918 // 9 + 3) % 3 == 0  # E6 adjoint and d_2/6
    assert (33664 // 4) % 2 == 0 and 7272 % 4 == 0  # E7 adjoint and faithful minimal
    assert (328320 // 240) % 2 == 0  # E8 adjoint, maximum unique in direction 8
    from check_stretch_degree_congruence import A, D

    for m in range(2, 65):
        a, b, c, e = D(5, m), A(5, m), A(1, m) * A(4, m), A(2, m) ** 2 * A(1, m)
        d = -(m - 1) * (2 * 27 * 8 * a + 72 * 11 * b + 2 * 216 * 15 * c + 720 * 21 * e)
        assert (d // 9 + 32 * (m - 1) ** 2) % 3 == 0
    print("Independent E6, E7, E8 degree comparisons passed.")


def restricted_jet(labels):
    # Sum the Weyl numerator along a normal to the repeated angular letters.
    # The first allowed coefficient uses the six tied roots of A2+A2.
    c = cartan(6).tolist()
    c = [list(map(int, row)) for row in c]
    signs = {(0,) * 6: 1}
    pending = [(0,) * 6]
    out = Counter()
    while pending:
        v = pending.pop()
        u = v[1], v[3]
        out[u] += signs[v] * (sum(v) - sum(u)) ** 6
        for i in range(6):
            z = list(v)
            z[i] += labels[i] - sum(x * y for x, y in zip(c[i], v))
            w = tuple(z)
            if w not in signs:
                signs[w] = -signs[v]
                pending.append(w)
    assert len(signs) == 51840
    return {k: v for k, v in out.items() if v}


def resultants():
    # Finite-field controls only. Compute actual two-variable gradient
    # elimination at sample targets independently of all pole formulas.
    from sage.all import PolynomialRing, GF

    C = PolynomialRing(GF(1009), names=("X", "Z"))
    X, Z = C.gens()
    den = C(restricted_jet((1,) * 6))
    for m, q in [(1, 2), (2, 2), (2, 3), (3, 2), (3, 3)]:
        num = C(restricted_jet((m, q, m, m, m, m)))
        P, rem = num.quo_rem(den)
        assert rem == 0
        h = 9 * m + 2 * q - 11
        k = 18 * m + 3 * q - 21
        expected = 6 * (k * (q - 1) + h * (m - 1) + 8 * (h - q) * (m - gcd(m, q)))
        for a, b in [(73, 39), (499, 713)]:
            U = X * P.derivative(X) - h * P - a * X**h * Z**k
            V = Z * P.derivative(Z) - k * P - b * X**h * Z**k
            res = U.resultant(V, Z)
            exps = [int(t[0]) for t in res.dict()]
            assert max(exps) - min(exps) == expected
        print("m,q =", m, q, "resultant span", expected)


if __name__ == "__main__":
    indices()
    fixed()
    values()
    if "--resultants" in sys.argv:
        resultants()
