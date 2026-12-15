"""Exact F4 internal-ray checks. Run with Sage's Python from borel."""
from sage.all import (
    QQ,
    GF,
    PolynomialRing,
    matrix,
    prod,
    vector,
    RootSystem,
    WeylCharacterRing,
    ZZ,
)


def pencil(k, field, a=7, c=3):
    R = PolynomialRing(field, "t")
    t = R.gen()

    # E(1+v,1+tv)=0. Linear t instead for degree one.
    def terms(x, y, v):
        p = lambda f: sum(
            f(i, j) * x**i * y**j for i in range(k + 1) for j in range(k + 1 - i)
        )
        P = p(lambda i, j: 1)
        G = p(lambda i, j: 2 * i + j - k)
        H = p(lambda i, j: i + 2 * j - k)
        return [P, G, H, H - c * G][v]

    if k == 1:
        x = t
        y = -terms(x, 0, 3) / (terms(x, 1, 3) - terms(x, 0, 3))
    else:
        # homogeneous quadratic coefficient ignores terms of degree <2
        q = sum(
            (i + 2 * j - k - c * (2 * i + j - k)) * t**j
            for i in range(k + 1)
            for j in [k - i]
        )
        w = terms(2, 1 + t, 3) - q
        x = 1 - w / q
        y = 1 - w * t / q
    assert terms(x, y, 3) == 0
    P = terms(x, y, 0)
    G = terms(x, y, 1)
    f = 64 * (P * G) ** 6 / ((x * y) ** (2 * k) * (P**2 - a**2 * G**2) ** 3)
    U, V = f.numerator(), f.denominator()
    print(k, field, "degrees", U.degree(), V.degree(), flush=True)
    assert max(U.degree(), V.degree()) == 12 * k * k
    H = U.derivative() * V - U * V.derivative()
    H = H // H.gcd(U * V)
    assert H.degree() == 4 * k * k + 3 * k - 2
    assert H.gcd(U * V).degree() == 0
    A = R.quotient(H.monic())
    w = A(U) / A(V)
    M = matrix(
        [
            [(w * A(t) ** i).lift()[j] for j in range(H.degree())]
            for i in range(H.degree())
        ]
    )
    f = M.charpoly()
    assert f.is_squarefree() and f[0] and f[f.degree() - 1]
    if field == QQ:
        from sage.all import lcm

        T, Z = PolynomialRing(GF(1000003), names="T,Z").gens()
        q = f.change_ring(GF(1000003))
        assert q.degree() == f.degree() and q[0] and q.is_squarefree()
        G = q(Z).resultant(q(T * Z), Z).univariate_polynomial()
        x = G.parent().gen()
        G, rem = G.quo_rem((x - 1) ** f.degree())
        assert not rem
        N = 2 * f.degree() * (f.degree() - 1)
        multiple = lcm(list(range(1, N + 1)))
        assert G.gcd(pow(x, multiple, G) - 1).degree() == 0
    print("good", flush=True)


def D(f, x):
    return x * f.derivative(x)


def Hess(f, L):
    return matrix([[D(D(f, x), y) for y in L] for x in L])


def grad(f, L):
    return vector([D(f, x) for x in L])


def h(n, L):
    from itertools import combinations_with_replacement

    return sum(prod(s) for s in combinations_with_replacement(L, n))


def smoothing():
    ring = PolynomialRing(QQ, names="w,x,y")
    w, x, y = ring.fraction_field().gens()
    Z = [x, y, 1 / (x * y)]
    A = w + 1 / w
    for k in [1, 2]:
        B = h(k, Z)
        H = Hess(B, [x, y])
        g = grad(B, [x, y])
        R = g * H.adjugate() * g
        L = B * H.det() - R
        assert Hess(A * B, [w, x, y]).det() == A * (A * A * L + 4 * R)
        assert L.numerator().gcd((B * H.det()).numerator()).is_monomial()
        Q = -h(k, [z * z for z in Z]) + h(2, [1 / z for z in Z]) if k == 2 else -h(2, Z)
        n = vector([g[1], -g[0]])
        test = n * Hess(Q, [x, y]) * n
        T = PolynomialRing(QQ, "t")
        t = T.gen()

        def spec(f):
            v = f.numerator()(1, 2, t)
            return v // t ** v.valuation()

        assert spec(B).degree() > 0 and spec(B).is_squarefree()
        assert spec(B).gcd(spec(H.det())).degree() == 0
        assert spec(R).degree() == (10 if k == 2 else 4)
        assert spec(test).gcd(spec(R)).degree() == 0


def layers():
    from collections import Counter
    from itertools import combinations_with_replacement, product

    rs = RootSystem(["F", 4])
    C = rs.cartan_type().cartan_matrix()
    roots = list(rs.root_lattice().positive_roots())
    W = [(1, 0), (-1, 1), (0, -1)]
    for i, p, q, r, k in [(2, 1, 3, 4, 2), (3, 4, 2, 1, 1)]:
        h = 3 - k
        assert C[i - 1, q - 1] == -h and C[q - 1, i - 1] == -k
        assert list(C.inverse().column(i - 1)) == (
            [3, 6, 8, 4] if i == 2 else [2, 4, 6, 3]
        )
        label = lambda b, j: -sum(C[j - 1, t - 1] * b[t] for t in range(1, 5))

        def X(n):
            return [
                tuple(map(sum, zip(*w))) for w in combinations_with_replacement(W, n)
            ]

        for level in [1, 2]:
            got = Counter(
                (label(b, p), label(b, q), label(b, r)) for b in roots if b[i] == level
            )
            expected = (
                Counter((a, b, c) for a, (b, c) in product([-1, 1], X(k)))
                if level == 1
                else Counter(
                    (a, -b, -c)
                    for a, (b, c) in product([0] if i == 2 else [-2, 0, 2], X(k))
                )
            )
            assert got == expected
        pq = Counter(
            (b[i], b[p], b[q], label(b, r)) for b in roots if b[p] + b[q] in [1, 2]
        )
        expect = [(e, 1, 0, 0) for e in [0, 1]] + [
            (e, 0, 1, l) for e in range(h + 1) for l in [-1, 1]
        ]
        expect.extend((e, 1, 1, l) for e in range(1, h + 1) for l in [-1, 1])
        expect.extend([(1, 0, 2, l) for l in [-2, 0, 2]] if h == 1 else [(2, 0, 2, 0)])
        assert pq == Counter(expect)
        # Multiply the two Taylor layers at a nontrivial d-th root x.
        x, z, u, v = PolynomialRing(QQ, names="x,z,u,v").fraction_field().gens()
        P = z + 1 / z
        M = sum(x**j for j in range(h))
        S = lambda j: sum(x**b for b in range(j + 1))
        Y = S(1) * u + S(h) * v * P
        roots2 = x * M * u * v * P + (
            x * v * v * (P * P - 1) if h == 1 else x * x * v * v
        )
        sq = (
            Y**2
            + (1 + x * x) * u * u
            + sum(x ** (2 * b) for b in range(h + 1)) * v * v * (P * P - 2)
        ) / 2
        assert roots2 + sq - Y**2 + u * v * S(h + 1) * P + v * v * S(2 * h) == -x * (
            u * u + (h - 1) * S(2) * v * v * (P * P - 1)
        )


def curvature():
    d, v = PolynomialRing(QQ, names="d,v").fraction_field().gens()
    n = d + 1
    x = (1 - n * v) / (v * v - n * v)
    p = (n * v - 1) / (v + 1)
    assert p - 6 * d + 11 * d / (v + 1) == (2 - 10 * d) * (QQ(1) / 2 - 1 / (v + 1))
    delta = p - 6 * d + 7 * d / (v + 1) + 4 * d * x / (1 + x)
    H = (5 * d - 1) * (v + 1 / v) - (6 * d * d - 2)
    assert (delta / H).numerator().gcd(
        (v * (v - 1) * (v + 1)).numerator()
    ).degree() == (delta / H).numerator().degree()
    t = PolynomialRing(QQ, "t").gen()
    S = sum(t**j for j in range(10))
    W = S * D(D(S, t), t) - D(S, t) ** 2
    assert W.gcd(S * S - 110 * S + 100).degree() == 0
    assert [j for j in range(2, 10) if 44 % (5 * j - 1) == 0] == [9]


def lower():
    z, u, v, c, t, h = PolynomialRing(QQ, names="z,u,v,c,t,h").fraction_field().gens()
    P = z + 1 / z
    L = [u, v, z]
    U = u + v * P
    for delta, R in [(0, QQ(8) / 3), (h, QQ(4) / 3)]:
        Q = u * u + delta * v * v * (P * P - 1)
        Y = grad(U, L).column()
        H = t * Hess(U, L) - Hess(Q, L) + c * Y * Y.transpose()
        N = matrix([[-R, 1, 0], [0, 0, 1]])
        f = (N * H * N.transpose()).det()
        assert f(1, u, v, c, t, h) == (
            t * (R * R * u + 2 * v)
            - 4 * R * R * u * u
            - 12 * delta * v * v
            + c * (-R * u + 2 * v) ** 2
        ) * 2 * v * (t - 4 * delta * v)
        if delta == 0:
            assert prod(4 - l * (1 + R) ** 2 for l in (QQ(1) / 2, 1)) > 0
        if delta == 0:
            assert (
                f(z, u, v, c, 0, h)
                == -4 * R**2 * u * u * c * v * v * (z - 1 / z) ** 2
            )
        else:
            assert (
                f(z, 0, v, c, 2 * h * v * P, h)
                == 4 * v**4 * h * (c - 2 * h) * (z - 1 / z) ** 2
            )


def sign():
    x, y = PolynomialRing(QQ, names="x,y").fraction_field().gens()
    for d in range(1, 13):
        Q = h(d, [1, x, y])
        G = Q * Hess(Q, [x, y]).det() - (
            grad(Q, [x, y]) * Hess(Q, [x, y]).adjugate() * grad(Q, [x, y])
        )
        if d % 2 == 1:
            assert (G / y)(-1, 0)
        else:
            m = d // 2
            assert (G / y)(-1 - y, y).derivative(y)(x, 0) == m * (m + 1) * (
                4 - m
            ) - m * m
    # Read the last B2 face and transverse layer directly from a B3 character.
    A = WeylCharacterRing(["B", 3], style="coroots")
    C = A.cartan_type().cartan_matrix().inverse()
    cor = A.space().simple_coroots()
    terms = [0, 0]
    for w, m in A(0, 0, 2).weight_multiplicities().items():
        b = C * (
            vector([0, 0, 2]) - vector([w.inner_product(cor[i]) for i in range(1, 4)])
        )
        if b[0] < 2:
            terms[ZZ(b[0])] += m * x ** ZZ(b[2]) * y ** ZZ(b[1])
    Q = terms[0]
    G = Q * Hess(Q, [x, y]).det() - (
        grad(Q, [x, y]) * Hess(Q, [x, y]).adjugate() * grad(Q, [x, y])
    )
    assert G(-1, y) == 8 * y * y * (y * y - y + 1)
    assert terms[1](-1, y) == y * y


if __name__ == "__main__":
    smoothing()
    layers()
    curvature()
    lower()
    sign()
    for k in [1, 2]:
        pencil(k, GF(1009))
        pencil(k, QQ)
    assert 24 * (6 * 12 * 16 * 8) * 2**4 < 7 * 2 ** (44 - 5)
    print("F4 internal determinant, line and conic tests passed.")
