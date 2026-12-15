"""E7 shared-chain deformation. Run with sage -python.

Enumerate the root norm equation and verify both layers on the centered
common chain. Check the pencil on its exact kernel in closed form, then
test the fixed pole and absolute irreducibility witnesses.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from sage.all import QQ, ZZ, GF, PolynomialRing, matrix, vector, diagonal_matrix

EDGES = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (4, 2)]
ROOTS = [
    r
    for r in product(*(range(d + 1) for d in (2, 2, 3, 4, 3, 2, 1)))
    if sum(a * a for a in r) - sum(r[i - 1] * r[j - 1] for i, j in EDGES) == 1
]
assert len(ROOTS) == 63
DATA = [
    ("23", "4567", "23 123"),
    ("25", "431", "25 256 257 2567"),
    ("35", "42", "35 135 356 357 1356 1357 3567 13567"),
]


def chain_terms(chain, x):
    return [prod(x[int(c)] for c in chain[:k]) for k in range(len(chain) + 1)]


def e2(u):
    return sum(a * b for a, b in combinations(u, 2))


def root_check():
    P = PolynomialRing(ZZ, "x", 7)
    x = (None, *P.gens())
    for pair, chain, keys in DATA:
        i, j = map(int, pair)
        u = chain_terms(chain, x)
        T, E = sum(u), e2(u)
        subs = {x[int(c)]: 0 for c in chain}
        for s in keys.split():
            S = set(map(int, s))
            sat = {
                2: "",
                3: "" if 1 in S else "1",
                5: "" if 6 in S else "6" if 7 in S else "67",
            }
            p = x[i] * sum(chain_terms(sat[i], x))
            q = x[j] * sum(chain_terms(sat[j], x))
            grades = Counter()
            for r in ROOTS:
                v = sum(r[t - 1] for t in S)
                if v <= 2:
                    grades[v] += prod(x[t] ** r[t - 1] for t in range(1, 8))
                if v == 2:
                    assert r[i - 1] < 2 and r[j - 1] < 2
            # Other active letters are independent of this common chain.
            rem = grades[1] - (p + q) * T
            assert rem == rem.subs(subs)
            # Grade-two roots are p*q*e2 plus a polynomial affine in T.
            other = grades[2] - p * q * E
            a = other.subs(subs)
            b, r = (other - a).quo_rem(T - 1)
            assert not r and b == b.subs(subs)
            # After centering, terms constant on the chain cannot depend
            # on either i or j. The remaining grade-two terms involve
            # one of the parents exactly once.
            assert not (a - b).derivative(x[i]) and not (a - b).derivative(x[j])
            assert b == x[i] * b.derivative(x[i]) + x[j] * b.derivative(x[j])
            # The only other terms in grade one use neither parent.
            assert not rem.derivative(x[i]) and not rem.derivative(x[j])
            print(s, "chain", chain, "satellites", sat[i], sat[j], "layers passed")

    # Coefficient of E2 after the shared sum vanishes, normalized by B^2.
    L = PolynomialRing(QQ, "w", 4)
    T, E, A, B = L.gens()
    for d, e in product(range(2), repeat=2):
        expr = ((1 - 2 * A) + (1 - 2 * B)) * (T**2 - 2 * E) / 2 - E
        expr -= (d * (1 - A) + e * (1 - B)) * (T**2 - E)
        c = -3 + d + e + (2 - d) * A + (2 - e) * B
        assert c.subs({A: 0, B: 0}) and E not in (expr - c * E).variables()


def pencil(m):
    # This identity works even before imposing the product-one equation.
    R = PolynomialRing(QQ, "u", m + 1)
    u = R.gens()[:-1]
    h = R.gen(m)
    d = [a * (h + a) for a in u]
    W = matrix(R, m, m - 2)
    for i in range(m - 2):
        W[0, i], W[1, i], W[2 + i, i] = u[1] - u[2 + i], u[2 + i] - u[0], u[0] - u[1]
    assert not vector(R, u) * W and not vector(R, [1] * m) * W
    f = sum(
        (u[i] - u[j]) ** 2 * prod(d[k] for k in range(m) if k not in (i, j))
        for i, j in combinations(range(m), 2)
    )
    assert (W.transpose() * diagonal_matrix(R, d) * W).det() == (u[0] - u[1]) ** (
        2 * m - 6
    ) * f
    D = matrix(R, m, m)
    for i, j in combinations(range(m), 2):
        for a, b in product((i, j), repeat=2):
            D[a, b] += u[i] * u[j]
    assert (
        not W.transpose()
        * (D - diagonal_matrix(R, [a * sum(u) - 2 * a**2 for a in u]))
        * W
    )

    A = PolynomialRing(QQ, "z")
    z = A.gen()
    K = A.fraction_field()
    L = PolynomialRing(K, "H")
    H = L.gen()
    v = [K(z), *map(K, range(1, m - 1))]
    v.append(1 / prod(v))
    assert prod(v) == 1
    g = sum(
        (v[i] - v[j]) ** 2
        * prod(v[k] * (H + v[k]) for k in range(m) if k not in (i, j))
        for i, j in combinations(range(m), 2)
    )
    assert g.degree() == m - 2
    den = A((g[m - 3] / g[m - 2]).denominator())
    assert den.degree() > 0 and not den.gcd(z * sum(v).numerator()).degree()
    if m >= 4:
        B = PolynomialRing(QQ, "H")
        one = B([a(1) for a in g.list()])
        assert not one(-1) and one.derivative()(-1)
        four = B([a(4) for a in g.list()]).change_ring(GF(17))
        assert four.degree() == m - 2 and not four.roots()
        print("m", m, "at 1", one, "at 4 mod17", four)
    print("pole denominator", den.monic())


if __name__ == "__main__":
    root_check()
    for m in (3, 4, 5):
        pencil(m)
    print("PASS E7 14 shared-chain deformations")
