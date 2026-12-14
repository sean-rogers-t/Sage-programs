"""Exact controls for the inverse cycle determinant.

Uses a pure-power deformation, no toric elimination package.
"""
from sage.all import PolynomialRing, QQ, matrix
from itertools import product
from functools import lru_cache

R = PolynomialRing(QQ, names="Z,U,V,a,b,s")
Z, U, V, a, b, s = R.gens()


def test(eq, expected, p):
    d = 4
    inds = list(product(range(d), repeat=2))

    @lru_cache(None)
    def reduce(i, j):
        if i < d and j < d:
            return {(i, j): R.one()}
        k = int(i < d)
        out = {}
        for (x, y), c in eq[k].items():
            v = i + x - (k == 0) * d
            w = j + y - (k == 1) * d
            for pair, g in reduce(v, w).items():
                out[pair] = out.get(pair, 0) - s * c * g
        return out

    A = matrix(R, len(inds))
    for k, (i, j) in enumerate(inds):
        A[k, k] += Z
        for x, y, l in [(i + 1, j, U), (i, j + 1, V)]:
            for pair, g in reduce(x, y).items():
                A[k, inds.index(pair)] += l * g
    assert A.nrows() == 16
    print("det", flush=True)
    u = A.det()
    print("terms", len(u.dict()), u.degree(s))
    P = u.coefficient({s: u.degree(s)})
    assert not P.degree(s) > 0

    def lc(w):
        return P.coefficient({w: P.degree(w)})

    Q = R(1)
    for w in (Z, U, V):
        L = P.gcd(lc(w))
        print("boundary in", w, L.factor())
        Q = (Q * L) // Q.gcd(L)
    B = P // Q
    assert Q * B == P
    assert (
        B * expected.coefficient({Z: p}) == expected * B.coefficient({Z: p})
        and B.degree(Z) == p
    )
    print("torus degree", p)
    # Compare the recovered discriminant with elimination of the primary coordinate.
    discriminant = expected.polynomial(Z).discriminant()
    if p == 2:
        assert discriminant == ((1 + b - a) ** 2 + 4 * a) * (U + V) ** 2
    else:
        assert (
            discriminant
            == (
                (a + b) ** 2 * a**2 * b**2
                - 4 * a**3 * b**3
                + 4 * (a + b) ** 3
                - 27
                - 18 * a * b * (a + b)
            )
            * (U + V) ** 6
        )


# F from t1+t2+t1*t2. Add extraneous components by clearing with y,x.
eq = [{(1, 1): 1, (1, 2): 1, (0, 1): -a}, {(1, 1): 1, (2, 1): 1, (1, 0): -b}]
w = Z + V * (b - a)
test(eq, w**2 - (1 + b - a) * (U + V) * w - a * (U + V) ** 2, 2)
# A2 defining character. Clear with xy.
eq = [{(2, 1): 1, (1, 1): -a, (0, 0): -1}, {(1, 2): 1, (1, 1): -b, (0, 0): -1}]
w = Z + U * a + V * b
test(
    eq, w**3 - (a + b) * w**2 * (U + V) + a * b * w * (U + V) ** 2 + (U + V) ** 3, 3
)
