"""Exact controls for the all-even wall sign argument.

Compare alternant identities to integer weight moments, including confluent
values by interlacing. Also check repeated-factor exclusions on small faces.
No test depends on finite interpolation of the angular obstruction.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod

import sympy as sp


@lru_cache(None)
def weights(shape):
    if not shape:
        return {(): 1}
    out = Counter()
    for row in product(*(range(b, a + 1) for a, b in zip(shape, shape[1:]))):
        boxes = sum(shape) - sum(row)
        for mu, mult in weights(row).items():
            out[mu + (boxes,)] += mult
    return out


def partition(d):
    return tuple(sum(d[i:]) for i in range(len(d) + 1))


def moment(shape, letters):
    coeff = [(w, m * prod(t**a for t, a in zip(letters, w)))
             for w, m in weights(shape).items()]

    @lru_cache(None)
    def raw(*ii):
        return sum(c * prod(w[i] for i in ii) for w, c in coeff)

    return raw


def jets(raw):
    v = raw()

    def a(i):
        return Fraction(raw(i), v)

    def b(i, j):
        return Fraction(raw(i, j), v) - a(i)*a(j)

    def c(i, j, k):
        return (Fraction(raw(i, j, k), v)
                - b(i, j)*a(k) - b(i, k)*a(j) - b(j, k)*a(i)
                - a(i)*a(j)*a(k))

    return a, b, c


def alternant(shape, t):
    ell = [i + x for i, x in enumerate(reversed(shape))]
    m = sp.Matrix([[x**j for x in t] for j in ell])
    return m.inv() * sp.diag(*ell) * m


def test_letters(shape, t):
    I = range(len(t))
    zero = (0,) * len(t)
    B = alternant(shape, t)
    R = alternant(zero, t)
    raw = moment(shape, t)
    a, b, c = jets(raw)
    assert raw() > 0

    def p(M, i, j):
        return M[i, j]*M[j, i]

    def v(M, i, j, k):
        return M[i, j]*M[j, k]*M[k, i]

    def diff(M, i, j):
        return ((M[j, j] - M[i, i]) * p(M, i, j)
                + sum(v(M, i, j, k) for k in I if k not in (i, j)))

    count = 0
    for i in I:
        assert a(i) == B[i, i] - R[i, i]
        for j in I:
            if j == i:
                continue
            s = t[:i] + (t[j],) + t[i+1:]
            assert B[i, j] / R[i, j] == Fraction(moment(shape, s)(), raw()) > 0
            assert b(i, j) == p(R, i, j) - p(B, i, j)
            assert c(i, i, j) == diff(R, i, j) - diff(B, i, j)
            count += 1
    for i, j, k in combinations(I, 3):
        assert v(R, i, j, k) + v(R, i, k, j) == 0
        assert c(i, j, k) == v(B, i, j, k) + v(B, i, k, j)
    return count


def confluence():
    charts = pairs = confluent = 0
    for l in range(2, 6):
        for labels in product([0, 2], repeat=l-1):
            shape = partition(labels)
            for t in combinations_with_replacement((-2, -1, 0, 1, 2), l):
                if t.count(0) <= 1:
                    assert moment(shape, t)() > 0
                    confluent += 1
            for t in ((-3, 1, -1, 2, -5)[:l], (4, 1, -2, -1, 3)[:l]):
                pairs += test_letters(shape, t)
                charts += 1
    # An odd label can reverse the sign of a replacement.
    b = alternant((1, 0), (2, -1))
    r = alternant((0, 0), (2, -1))
    assert b[0, 1]/r[0, 1] == -2
    print("Confluence tests:", confluent, "charts:", charts, "ordered pairs:", pairs)


def small_faces():
    """Gradient-fiber gcd controls, with the monomial and f=0 loci removed."""
    x, y = sp.symbols("x y")
    cases = 0
    for d in [(2, 0), (0, 2), (2, 2), (4, 0), (4, 2), (1, 2), (1, 1)]:
        f = sp.Poly(sum(m*x**i*y**j for (i, j, k), m in weights(partition(d)).items()),
                    x, y, domain=sp.QQ)
        for u, v in [(1, 0), (0, 1), (1, 1), (-1, 0), (2, -1),
                     (sp.Rational(1, 3), sp.Rational(1, 2)), (5, 2)]:
            if sorted([u, v, sum(partition(d)) - u - v], reverse=True) == list(partition(d)):
                continue
            G = (f.diff(x) * x - f*u).gcd(f.diff(y) * y - f*v)
            for p, _ in G.factor_list()[1]:
                assert (f*x*y).rem(p).is_zero
            cases += 1
    for N in range(3, 34):
        d = N - 1
        S = sum(x**i for i in range(N))
        C = sp.Poly(sp.expand(S**2-N*N*x**d), x, domain=sp.QQ)
        # W = S D^2 S - (DS)^2. Remove only the spurious root 1.
        W = sp.Poly(sp.expand(S*x*sp.diff(x*S.diff(x), x) - (x*S.diff(x))**2), x)
        assert W.eval(1) > 0 and W.eval(-1) != 0
        assert W.as_expr().expand() == sp.cancel(C.as_expr()*x/(1-x)**2).expand()
        z = S/N
        residual = (x*S.diff(x))*(z + 1) - S*(N*z - 1)
        assert sp.Poly(residual, x, domain=sp.QQ).rem(W.set_domain(sp.QQ)).is_zero
    print("Rational-gradient face gcd tests:", cases, "string degrees: 2 through 32")


if __name__ == "__main__":
    confluence()
    small_faces()
