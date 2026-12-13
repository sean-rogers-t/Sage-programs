"""Independent F4 checks by full Weyl sums and exact rank-three moments."""

from sage.all import (
    RootSystem,
    WeylCharacterRing,
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    CyclotomicField,
    matrix,
    vector,
    prod,
    gcd,
)


def orbit(d):
    C = RootSystem(["F", 4]).cartan_type().cartan_matrix()
    q = C.inverse() * vector(d)
    out = {tuple(ZZ(i) for i in q): 1}
    todo = list(out)
    while todo:
        w = todo.pop()
        for j in range(4):
            a = list(w)
            a[j] -= C[j] * vector(w)
            t = tuple(a)
            if t not in out:
                out[t] = -out[w]
                todo.append(t)
            else:
                assert out[t] == -out[w]
    assert len(out) == 1152
    return out


def evaluate(d, i, p):
    # All derivatives of both alternants before dividing.
    # Fourth transverse derivatives suffice to read through quadratic order
    # of each Hessian entry with one series parameter.
    K = GF(1009)
    root = K.multiplicative_generator() ** ((K.order() - 1) // p)
    assert root.multiplicative_order() == p
    y = [K(a) for a in [3, 13, 19, 23]]
    y[i] = root
    t = PolynomialRing(K, "t").gen()

    def jet(c):
        vals = [matrix(K, 5, 5) for _ in range(3)]
        for a, s in orbit(c).items():
            z = s * prod(u**e for u, e in zip(y, a))
            v = vector(K, [1] + list(a)).column()
            M = z * v * v.transpose()
            for k, u in enumerate([1, a[i], K(a[i]) ** 2 / 2]):
                vals[k] += u * M
        return sum(t**k * m for k, m in enumerate(vals))

    A = jet(d)
    B = jet([1] * 4)
    a, b = A[0, 0], B[0, 0]
    assert b[0]
    C = A[1:, 0]
    D = B[1:, 0]
    H = (
        b * b * A[1:, 1:]
        - a * b * B[1:, 1:]
        - b * (C * D.transpose() + D * C.transpose())
        + 2 * a * D * D.transpose()
    )
    assert H.det().valuation() == 2 * int(
        gcd(d if i < 2 else [2 * d[0], 2 * d[1], d[2], d[3]]) % p == 0
    )
    print("full F4 shifted labels", d, "node", i + 1, "order", p, flush=True)


def moments(typ, d, xi, order, expected):
    # Take an entire three-variable face by direct irreducible weights.
    # Chain order x,z,u starts at the special end.
    A = WeylCharacterRing([typ, 3], style="coroots")
    C = A.cartan_type().cartan_matrix().inverse()
    cor = A.space().simple_coroots()
    ordinary = [j - 1 for j in reversed(d)]
    K = xi.parent()
    R = PolynomialRing(K, names="z,u")
    z, u = R.gens()
    H = matrix(R, 4, 4)
    for w, c in A(*ordinary).weight_multiplicities().items():
        e = C * (
            vector(ordinary) - vector([w.inner_product(cor[j]) for j in range(1, 4)])
        )
        a, b, h = map(ZZ, reversed(list(e)))
        v = vector(R, [1, a, b, h]).column()
        H += c * xi**a * z**b * u**h * v * v.transpose()
    G = H.det()
    assert G and min(x[1] for x in G.dict()) == order
    if expected is not None:
        # Directly recover the two leading orders of the specialized face.
        S = R.fraction_field()
        g = H[0, 0](z, 0)
        assert not g
        h = d[2]
        c = lambda i: H[0, 0].coefficient({u: i})
        assert c(h + 1) / c(h) == 1 + z**2 / expected
        # Compare the full threshold identity, including the scalar sign.
        scale = S(c(h))
        assert len(scale.numerator().dict()) == 1
        a = S(H[0, 1](z, 0)) / scale
        v = S(c(h + 1)) / scale
        D = lambda f: z * f.derivative(z)
        g = -(h * h * a * a * D(D(v)) + 2 * h * a * D(a) * D(v) + D(a) ** 2 * v)
        assert G.coefficient({u: order}) == g * scale**4
    print("rank three", typ, d, "order", order, flush=True)


def special_short():
    # C3 with x between y,z. The borderline omitted layer does vanish,
    # but the full three-variable moment survives.
    A = WeylCharacterRing(["C", 3], style="coroots")
    C = A.cartan_type().cartan_matrix().inverse()
    cor = A.space().simple_coroots()
    for R in [3, 5]:
        ordinary = [R - 1, 1, 0]
        y, z = PolynomialRing(QQ, names="y,z").gens()
        H = matrix(y.parent(), 4, 4)
        for w, c in A(*ordinary).weight_multiplicities().items():
            e = C * (
                vector(ordinary)
                - vector([w.inner_product(cor[j]) for j in range(1, 4)])
            )
            a, b, h = map(ZZ, e)
            v = vector(y.parent(), [1, a, b, h]).column()
            H += c * (-1) ** b * y**a * z**h * v * v.transpose()
        assert not H[0, 0].coefficient({z: 1}) and H.det()
    print("vanishing first layer but nonzero C3 determinant", flush=True)


def single_bond():
    # Test both parities using direct A2 moments.
    A = WeylCharacterRing(["A", 2], style="coroots")
    C = A.cartan_type().cartan_matrix().inverse()
    cor = A.space().simple_coroots()
    x, y = PolynomialRing(QQ, names="x,y").gens()
    for P in range(2, 7):
        for R in range(2, 6):
            labels = [P - 1, R - 1]
            H = matrix(x.parent(), 3, 3)
            for w, c in A(*labels).weight_multiplicities().items():
                i, j = map(
                    ZZ,
                    C
                    * (
                        vector(labels)
                        - vector([w.inner_product(cor[a]) for a in (1, 2)])
                    ),
                )
                v = vector(x.parent(), [1, i, j]).column()
                H += c * x**i * y**j * v * v.transpose()
            F = H[0, 0]
            G = H.det()
            if P % 2:
                W = H[:2, :2].det()(-1, 0)
                assert 4 * W == P**2 - 1
                assert (
                    G.coefficient({y: 2})(-1, 0)
                    == 4 * W * F.coefficient({y: 2})(-1, 0) - 1
                    != 0
                )
            elif R % 2:
                assert G(-1, y)
            else:
                B = F.derivative(x)(-1, y)
                D = lambda f: y * f.derivative(y)
                assert G.derivative(x)(-1, y) == -B * (B * D(D(B)) - D(B) ** 2) != 0
    print("single bond, sign and first normal coefficient", flush=True)


if __name__ == "__main__":
    single_bond()
    w = CyclotomicField(3).gen()
    moments("C", [2, 2, 1], QQ(-1), 3, -1)
    moments("C", [2, 4, 3], QQ(-1), 7, -1)
    moments("B", [3, 3, 1], w, 3, w)
    moments("B", [3, 3, 2], w, 5, w)
    moments("C", [4, 2, 3], QQ(-1), 6, None)
    moments("B", [6, 3, 2], w, 4, None)
    special_short()
    for d, i, p in [
        ([1, 1, 2, 2], 2, 2),
        ([2, 1, 4, 2], 3, 2),
        ([3, 2, 2, 3], 2, 2),
        ([2, 2, 2, 2], 1, 2),
        ([3, 3, 3, 3], 2, 3),
        ([4, 4, 2, 2], 1, 4),
        ([2, 2, 4, 4], 2, 4),
        ([1, 2, 3, 3], 3, 3),
        ([3, 2, 2, 2], 1, 2),
        ([1, 2, 1, 2], 2, 2),
        ([2, 1, 2, 1], 1, 3),
    ]:
        evaluate(d, i, p)
