"""Verify the E6 shared-chain deformation pencil. Runs under sage -python.

Reconstruct using the norm equation in simple coefficients, not the
reflection orbit in check_e6_all_vertex. Angles use the root lattice
except during the log-restriction calculation.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from sage.all import QQ, ZZ, PolynomialRing, matrix, vector, diagonal_matrix

CONNECTIONS = [(1, 3), (3, 4), (4, 5), (5, 6), (4, 2)]
# The bounds are the coordinates of the highest root.
ROOTS = [r for r in product(*(range(d+1) for d in (1, 2, 2, 3, 2, 1)))
         if sum(x*x for x in r)
         - sum(r[i-1]*r[j-1] for i, j in CONNECTIONS) == 1]
assert len(ROOTS) == 36

# root support, two attachment nodes, common defining chain,
# and the exterior active letters
DATA = [
    ('23', '23', '456', ''), ('123', '23', '456', '1'),
    ('35', '35', '42', ''), ('135', '35', '42', '1'),
    ('1356', '35', '42', '16')
]


def root_check():
    P = PolynomialRing(ZZ, 'x', 6)
    x = (None, *P.gens())
    for s, pair, chain, exterior in DATA:
        i, j = map(int, pair)
        sat = {2: 0, 3: int('1' not in s), 5: int('6' not in s)}
        u = [P.one()]
        for a in chain:
            u.append(u[-1]*x[int(a)])
        T = sum(u)
        E = sum(a*b for a, b in combinations(u, 2))
        terms = {2: x[2], 3: x[3]*(1+sat[3]*x[1]),
                 5: x[5]*(1+sat[5]*x[6])}
        p, q = terms[i], terms[j]
        expected1 = (p+q)*T + sum(x[int(c)] for c in exterior)
        expected2 = p*q*E
        for c in exterior:
            a = 3 if c == '1' else 5
            expected2 += x[int(c)]*terms[a]*T
        actual = Counter()
        for r in ROOTS:
            active_cost = sum(r[int(k)-1] for k in s)
            actual[active_cost] += prod(x[k]**r[k-1] for k in range(1, 7))
        assert actual[1] == expected1 and actual[2] == expected2

        # At pI+qJ=0 with I,J satellite characters, p^2 I^2 =
        # q^2 J^2 = -pq I J. Check every boundary-label indicator.
        L = PolynomialRing(QQ, 'r', 4)
        T, E, A, B = L.gens()
        # A,B denote I^{-2}, J^{-2} when satellites exist.
        for d, e in product(range(2), repeat=2):
            a, b = sat[i]*A, sat[j]*B
            expr = ((1-2*a)+(1-2*b))*(T**2-2*E)/2-E
            expr -= (d*(1-a)+e*(1-b))*(T**2-E)
            c = -3+d+e+(2-d)*a+(2-e)*b
            assert c and E not in (expr-c*E).variables()
        print(s, 'root layers and four coefficients passed')


def pencil(m):
    # Compare the minors with the actual restriction to a rational
    # basis of ker(1,u). Clear the first coordinate pair determinant.
    P = PolynomialRing(QQ, 't', m)
    u = P.gens()[:-1]
    h = P.gens()[-1]
    u = (*u, 1/prod(u))
    d = [z*(h+z) for z in u]
    f = sum((u[i]-u[j])**2 * prod(d[k] for k in range(m) if k not in (i, j))
            for i, j in combinations(range(m), 2))
    R = P.fraction_field()
    W = matrix(R, m, m-2)
    for i in range(m-2):
        W[0, i], W[1, i], W[2+i, i] = u[1]-u[2+i], u[2+i]-u[0], u[0]-u[1]
    assert not vector(R, u)*W and not vector(R, [1]*m)*W
    assert (W.transpose()*diagonal_matrix(R, d)*W).det() == (u[0]-u[1])**(2*m-6)*f
    # Independent log Hessian of the exterior square character.
    D = matrix(R, m, m)
    for i, j in combinations(range(m), 2):
        for a, b in product((i, j), repeat=2):
            D[a, b] += u[i]*u[j]
    assert not W.transpose()*(D-diagonal_matrix(R, [z*sum(u)-2*z**2 for z in u]))*W
    # Establish poles of the monic normalization and irreducibility
    # on the product-one angular torus via two one-variable slices.
    A = PolynomialRing(QQ, 'z')
    z = A.gen()
    L = PolynomialRing(A.fraction_field(), 'H')
    H = L.gen()
    spec = [L(z), *map(L, range(1, m-1)), H]
    t = [L(P(a.numerator())(*spec))/L(P(a.denominator())(*spec)) for a in u]
    g = L(P(f.numerator())(*spec))/L(P(f.denominator())(*spec))
    g = L(g)
    assert g.degree() == m-2
    ratio = g[m-3]/g[m-2]
    den = A(ratio.denominator())
    den = den//den.gcd(z**den.degree())
    assert den.degree() > 0 and not den.gcd(A(L(sum(t))[0].numerator())).degree()
    if m == 4:
        d = A(g.discriminant().numerator())
        assert d.degree() == 8 and d[0] and not d.gcd(d.derivative()).degree()
        assert not A(g.discriminant().denominator()).gcd(d).degree()
    print('m', m, 'pencil, pole and irreducibility passed')


if __name__ == '__main__':
    root_check()
    for size in (3, 4):
        pencil(size)
