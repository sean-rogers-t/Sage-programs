"""Independent checks for the F4 wall session. Run with sage -python.

Use actual characters to test two consecutive edge layers. Use the entire
angular Hessian on a different line, without conic parametrization or a
Wronskian, to recover the nonzero branch values up to sixth powers.
"""

from collections import Counter
from itertools import combinations_with_replacement
from sage.all import (
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    WeylCharacterRing,
    vector,
    matrix,
    CyclotomicField,
    lcm,
    prod,
)


def angular(k):
    # Work at another good prime and direction. In homogeneous A2 letters
    # (x,y,1), each angular weight has log exponents (i-l,j-l).
    K = GF(1000033)
    R = PolynomialRing(K, names="x,y")
    x, y = R.gens()
    weights = []
    for i in range(k + 1):
        for j in range(k + 1 - i):
            l = k - i - j
            weights.append((x**i * y**j, i - l, j - l))
    A = sum(w for w, g, h in weights)
    G = sum(w * g for w, g, h in weights)
    H = sum(w * h for w, g, h in weights)
    # Gradient equations Fw=a FX and FY=b FX determine w^-1/w
    # from the first equation and a projective conic from the second.
    a, b = 11, 5
    relation = H - b * G
    # Compute the whole leading Hessian, multiplying both A1 levels
    # by common units to avoid denominators.
    M = matrix(R, 3, 3)
    for sign in [-1, 1]:
        for w, g, h in weights:
            v = vector(R, [sign, g, h]).column()
            M += w * (A + sign * a * G) * v * v.transpose()
    # On the ratio torus away from zero output and poles.
    numer = 64 * (A * G) ** 6
    denom = (x * y) ** (2 * k) * (A**2 - a**2 * G**2) ** 3

    # A different denominator-free direct computation of the inverse
    # length at FX=1. No base points occur on the line/conic by the
    # upper bound once the affine open length attains 12 k^2.
    def algebra(f, size):
        ideal = R.ideal([relation, f])
        assert ideal.vector_space_dimension() == size
        # Compute the chart algebra by a cyclic separating element.
        basis = ideal.normal_basis()

        def mul(w):
            return matrix(
                K,
                [
                    [z.monomial_coefficient(t) for t in basis]
                    for z in [ideal.reduce(w * t) for t in basis]
                ],
            )

        assert mul(numer * denom).is_invertible()
        return mul

    mul = algebra(numer - denom, 12 * k * k)
    assert mul(x + 17 * y).charpoly().is_squarefree()
    # Remove base factors from the true critical determinant on the conic
    # by saturation. No reparametrization of that conic is used.
    ideal = R.ideal([relation, M.det()]).saturation(R.ideal(numer * denom))[0]
    assert ideal.vector_space_dimension() == 4 * k * k + 3 * k - 2
    basis = ideal.normal_basis()

    def mult(w):
        rows = []
        for t in basis:
            v = ideal.reduce(w * t)
            rows.append([v.monomial_coefficient(z) for z in basis])
        return matrix(K, rows)

    C = mult(denom).inverse() * mult(numer)
    p = C.charpoly()
    assert p.is_squarefree() and p[0]
    # No pair of distinct critical values has ratio of small cyclotomic
    # degree. Check all at once by powering the multiplication matrix.
    N = lcm(list(range(1, 2 * len(basis) * (len(basis) - 1) + 1)))
    assert (C**N).charpoly().is_squarefree()
    print("Independent full Hessian on angular line passed, k =", k, flush=True)


def weights(type_, labels):
    A = WeylCharacterRing(type_, style="coroots")
    cor = A.space().simple_coroots()
    C = A.cartan_type().cartan_matrix().inverse()
    for w, m in A(*labels).weight_multiplicities().items():
        b = C * (
            vector(labels)
            - vector([w.inner_product(cor[i]) for i in range(1, len(labels) + 1)])
        )
        yield tuple(map(ZZ, b)), m


def edge(i, d):
    # Full F4 weight multiplicities over the indicated cyclotomic field.
    # This catches replacing S_2 by (1+x)^2 at the short central node.
    k = 4 - i
    h = 3 - k
    f = CyclotomicField(d)
    for x in [f.gen()]:
        M = sum(x**j for j in range(h))
        got = Counter()
        for v, m in weights(["F", 4], [d * int(j == i) for j in range(1, 5)]):
            p, j, q, r = v if i == 2 else v[::-1]
            if p + q <= 2:
                got[(p, q, q - 2 * r)] += m * x**j
        got = {u: c for u, c in got.items() if c}
        expected = {(0, 0, 0): 1, (2, 0, 0): -x}
        if i == 3:
            for b in [2, 0, -2]:
                c = -x * (1 + x + x * x)
                if c:
                    expected[0, 2, b] = c
        assert got == expected, (got, expected)
    print("Actual F4 internal layers passed", i, d, flush=True)


def mirror(t, P, q):
    # Independent direct bordered moment at x=xi, z=2, u small.
    # Bourbaki C3 or B3 simple letters are ordered u,z,x.
    K = CyclotomicField(P)
    xi = K.gen()
    R = PolynomialRing(K, "u")
    u = R.gen()
    H = matrix(R, 4, 4)
    for (a, b, c), m in weights([t, 3], [0, q - 1, P - 1]):
        if a > 2:
            continue
        w = vector(R, [1, c, b, a]).column()
        H += m * xi**c * ZZ(2) ** b * u**a * w * w.transpose()
    assert H[0, 0][0] == 0 and H[0, 1][0]
    C = H.det()
    assert C.valuation() == 2 and C[2] == -H[0, 1][0] ** 2 * (
        H[0, 0][1] * H[2, 2][1] - H[0, 2][1] ** 2
    )
    print("Rank-three sine case by full weight moments passed", t, P, q, flush=True)


if __name__ == "__main__":
    for i in [2, 3]:
        angular(4 - i)
        for d in [2, 3]:
            edge(i, d)
    mirror("C", 5, 5)
    mirror("B", 6, 3)
