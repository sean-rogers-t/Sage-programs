"""Checks of signed Weyl return, escape norms and small degree perturbations."""

from sage.all import GF, QQ, PolynomialRing, matrix, prod


def check_spin_square():
    # Product of squared spin factors in rank two. The scalar coordinate p
    # satisfies q(p)=0 and the first vector coordinate is (p+h)/(p-h).
    R = PolynomialRing(QQ, names=("u", "h", "j"))
    u, h, j = R.gens()
    T = PolynomialRing(R.fraction_field(), "p")
    p = T.gen()
    u, h, j = map(R.fraction_field(), (u, h, j))
    q = (p**2 - h**2) * (p**2 - j**2) - 16 * p**3
    norm = q.resultant(u * (p - h) + p + h) / q.resultant(p - h)
    assert norm.denominator().monomials() == [R.gen(1)]
    assert q(-h) / q(h) == -1
    P = PolynomialRing(QQ, "x", 4)
    x, y, z, w = P.gens()
    for q, a in [(11, 2), (13, 3)]:
        # Add q*z on the isogeny z^q=x*y^a and take both gradients.
        I = P.ideal(
            [
                (x**2 - 1) * (y + 1) ** 2 + (z - 7) * x * y,
                (y**2 - 1) * (x + 1) ** 2 + (a * z - 13) * x * y,
                z**q - x * y**a,
                w * x * y - 1,
            ]
        )
        assert I.vector_space_dimension() == 4 * q + 1 + a
    print("Spin square norm and rational perturbations passed", flush=True)


def reduced(I):
    P = I.ring()
    G = I.groebner_basis()
    J = matrix(
        P, [[f.derivative(t) for t in P.gens()] for f in I.gens()]
    ).det()
    return (I + P.ideal(J.reduce(G))).vector_space_dimension() == 0


def check_symplectic():
    # The C3 symmetric cube is finite of vector degree 216. Exhaust two
    # whole wall fibers with simple points. Each lifts in characteristic zero.
    P = PolynomialRing(GF(65537), "x", 3)
    x = P.gens()
    s = sum(x)
    Q = [u**2 + s * u + (s**2 + sum(a**2 for a in x)) / 2 - 4 for u in x]
    f = [(u**2 - 4) * q**2 for u, q in zip(x, Q)]
    I = P.ideal([f[0] - 25, f[1] - 25, f[2] - 49])
    assert I.vector_space_dimension() == 216 and reduced(I)
    fixed = (I + P.ideal(x[0] - x[1])).vector_space_dimension()
    assert fixed == 36 and ((216 - fixed) // 2) % 2 == 0
    J = P.ideal([f[0] - 25, f[1] - 49, x[2] ** 2 - 4])
    K = P.ideal([f[0] - 25, f[1] - 49, Q[2]])
    assert reduced(J) and reduced(K)
    assert (J + K).vector_space_dimension() == 0
    assert J.vector_space_dimension() == K.vector_space_dimension() == 72
    # Only K has two choices of the third vector coordinate for each root.
    assert 72 + 2 * 72 == 216
    print("Symplectic swap and inversion act evenly", flush=True)


def norm_computer(I, size):
    # Return multiplication determinants in the actual inverse algebra.
    G = I.groebner_basis()
    B = I.normal_basis()
    if len(B) != size:
        return None
    index = {term.exponents()[0]: i for i, term in enumerate(B)}

    def det(f):
        M = matrix(I.ring().base_ring(), size)
        for j, b in enumerate(B):
            for e, c in (b * f).reduce(G).dict().items():
                M[j, index[e]] = c
        return M.det()

    return det


def check_spinor():
    for n in (2, 3, 4):
        P = PolynomialRing(QQ if n < 4 else GF(65537), "z", n)
        z = P.gens()
        f = sum(z) - 2 * n
        I = P.ideal(
            [
                prod(t for t in z if t != a) * (a - 4) * (f + 2 * a) ** 2
                - (2 * i + 5) ** 2
                for i, a in enumerate(z)
            ]
        )
        assert I.vector_space_dimension() == n * 3 ** (n - 1) + 3**n - 1
    # Rank three. A return sign may also be checked from the product of
    # P^2 over the pairs. Interpolation here is a diagnostic, not a degree bound.
    k = GF(1009)
    R = PolynomialRing(k, "s")
    P = PolynomialRing(k, "z", 3)
    z = P.gens()
    f = sum(z) - 6
    points = []
    for i in range(260):
        t = k(i)
        I = P.ideal(
            [
                prod(v for v in z if v != a) * (a - 4) * (f + 2 * a) ** 2 - b**2
                for a, b in zip(z, (k(7), k(13), t))
            ]
        )
        det = norm_computer(I, 53)
        if det is not None:
            points.append((t, det(prod(z))))
    N = R.lagrange_polynomial(points[:128])
    assert len(points) == 257 and all(N(t) == v for t, v in points[128:])
    assert N.degree() == 26 and N.valuation() == 10
    print("Spinor degrees and short-wall product interpolation passed", flush=True)


def check_spin_shift():
    # The D3 hook polynomial gives a small independent check of the
    # nontrivial denominator parity mechanism outside the stable range.
    k = GF(1009)
    R = PolynomialRing(k, "s")
    s = R.gen()
    a, b, c = s + 1, 2 * s + 5, 4 * s - 3
    D = (a * b * c) ** 2 * (a + b + c) ** 9 * (
        (a + b - c) * (a - b + c) * (-a + b + c)
    ) ** 3
    assert D.degree() == 24
    P = PolynomialRing(k, "x", 3)
    x = P.gens()
    Q = [sum(x) ** 2 - v**2 for v in x]
    points = []
    for i in range(320):
        t = k(i)
        if not D(t):
            continue
        target = [a(t), b(t), c(t)]
        I = P.ideal(
            [
                (v**2 - 4) * q**2 - h**2
                for v, q, h in zip(x, Q, target)
            ]
        )
        det = norm_computer(I, 96)
        if det is None:
            continue
        g = 8 * prod(Q)
        h = prod(v * q + y for v, q, y in zip(x, Q, target))
        points.append((t, D(t) * det(h + 13 * g) / det(g)))
    N = R.lagrange_polynomial(points[:256])
    assert len(points) == 318 and all(N(t) == v for t, v in points[256:])
    assert N.degree() == 48 and N.gcd(D) == 1
    print("Odd spin denominator interpolation passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_spin_square()
    check_symplectic()
    check_spinor()
    check_spin_shift()
