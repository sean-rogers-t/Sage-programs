"""Exact checks of singular rank-two vertices. Run with sage -python."""

from sage.all import (
    QQ,
    ZZ,
    CartanMatrix,
    NumberField,
    PolynomialRing,
    WeylCharacterRing,
    matrix,
    vector,
)


def weights(typ, d):
    W = WeylCharacterRing(typ, style="coroots")
    roots = list(W.space().simple_coroots())
    C = CartanMatrix(typ).change_ring(QQ).inverse()
    lam = (d, 0) if typ == "B2" else (0, d)
    for mu, c in W(*lam).weight_multiplicities().items():
        dynkin = vector(QQ, [mu.inner_product(a) for a in roots])
        i, j = map(ZZ, C * dynkin)
        # B in orthogonal coordinates. G in short and long simple roots.
        yield ((i, j - i) if typ == "B2" else (i, j)), c


def jet(typ, d):
    R = PolynomialRing(QQ, "a")
    a = R.fraction_field().gen()
    m = d if typ == "B2" else 2 * d
    terms = []
    for (i, j), c in weights(typ, d):
        radial, tangent = (i, j) if typ == "B2" else (j, 3 * j - 2 * i)
        terms.append((m - radial, tangent, c * a**tangent))
    assert min(g for g, t, f in terms) == 0
    assert sum(f for g, t, f in terms if g == 0) == 1
    # Extract the actual radial and tangential moments from weight sums,
    # then compare the two normalized displacement coefficients.
    b = sum((m - 1) * f / m for g, t, f in terms if g == 1)
    h = sum(t * f for g, t, f in terms if g == 1)
    k = sum(t * f for g, t, f in terms if g == 2) + (1 / QQ(m) - 1) * b * h
    deriv = a * h.derivative()
    assert deriv.numerator().is_squarefree()
    c = a + 1 / a
    w = a - 1 / a
    if typ == "B2":
        assert h == w
        assert (k - (1 - (1 - 1 / QQ(m)) ** 2) * h).numerator() % (
            c.numerator()
        ) == 0
        return

    assert h == (3 * c**2 - 2) * w
    assert deriv == c * (9 * c**2 - 26)
    coeff = (
        QQ(14) / 27
        if d == 1
        else QQ(10) / 27 + (1 - (1 - 1 / QQ(m)) ** 2) * QQ(160) / 27
    )
    assert coeff
    assert (k - coeff * c * w).numerator() % ((9 * c**2 - 26).numerator()) == 0


def direct(typ, d):
    # Work over the field of definition of one critical point with x=2.
    # This check uses the full torus ideal, independent of edge gluings.
    wt = list(weights(typ, d))
    R = PolynomialRing(QQ, "t")
    t = R.fraction_field().gen()
    H = sum(
        c * QQ(2) ** i * t**j * matrix(QQ, [[i * i, i * j], [i * j, j * j]])
        for (i, j), c in wt
    )
    f = H.det().numerator().monic()
    assert f.degree() == 6 and f.is_irreducible()
    K = NumberField(f, "b")
    b = K.gen()
    kernel = H.apply_map(lambda g: g(b)).kernel()
    assert kernel.dimension() == 1
    v = kernel.basis()[0]
    assert sum(
        c * QQ(2) ** i * b**j * (i * v[0] + j * v[1]) ** 3 for (i, j), c in wt
    )

    P = PolynomialRing(K, "z", 3)
    x, y, w = P.gens()
    A = max(-i for (i, j), c in wt)
    B = max(-j for (i, j), c in wt)
    F = sum(
        c * x ** (i + A) * y ** (j + B) * vector(K, [i, j]) for (i, j), c in wt
    )
    target = F.subs({x: 2, y: b}) / (2**A * b**B)
    # Differentiate the cleared fiber equations, including their right
    # sides. On the torus their Jacobian has the same singular locus.
    eq = list(F - target * x**A * y**B) + [w * x * y - 1]
    J = matrix(P, [[g.derivative(z) for z in (x, y, w)] for g in eq]).det()
    assert P.ideal(eq + [J]).vector_space_dimension() == 1
    print(typ, d, "one ordinary fold over the tested target", flush=True)


def angular(d):
    R = PolynomialRing(QQ, "p")
    p = R.gen()
    T = PolynomialRing(R, "x")
    x = T.gen()
    disc = sum((j - p) * x**j for j in range(d + 1)).discriminant()
    assert disc.degree() == 2 * d - 2 and disc.is_squarefree()
    assert disc.derivative()(0) / disc(0) == d + 1 + 6 / QQ(d)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in range(1, 9):
        jet("G2", d)
        if d > 1:
            jet("B2", d)
    print("Vertex displacement checks passed", flush=True)
    for d in range(2, 13):
        angular(d)
    print("Angular discriminant checks passed", flush=True)
    direct("B2", 2)
    direct("G2", 1)
