"""Independent truncated Weyl alternants for the stretched edge tests."""
from itertools import permutations
from sage.all import (
    GF,
    matrix,
    QQ,
    ZZ,
    RootSystem,
    CartanMatrix,
    PolynomialRing,
    Permutation,
    prod,
    vector,
)

F = GF(1009)
R = PolynomialRing(F, "e")
e = R.gen()
limit = 23


def cut(f):
    return R(f).truncate(limit)


def inv(f):
    return f.inverse_mod(e**limit)


def signed_words(typ, active, labels, directions):
    root = RootSystem(typ).root_lattice()
    A = CartanMatrix(typ)
    k = A.inverse() * vector(QQ, labels)
    words = []
    for w in root.weyl_group():
        powers = tuple(map(ZZ, k - w.matrix() * k))
        degree = sum(powers) - powers[active]
        if degree >= limit:
            continue
        coeff = (-1) ** w.length() * prod(y**p for y, p in zip(directions, powers))
        words.append((F(coeff) * e**degree, powers))
    return words


def test(
    typ,
    m,
    d,
    k,
    dual,
    order,
    ordinary,
    earlier=False,
    fork=False,
    corrections=None,
    shifted=None,
    late_u=None,
):
    A = CartanMatrix(typ)
    rank = A.nrows()
    x0 = F.multiplicative_generator() ** ((1009 - 1) // order)
    assert x0.multiplicative_order() == order
    h = [m] * rank
    if dual:
        if typ == "F4":
            h = [m, m, 2 * m, 2 * m]
        elif typ.startswith("C"):
            h = [2 * m] * (rank - 1) + [m]
        else:
            h[-1] = 2 * m
    labels = shifted or [v * (1 + d * int(i == k)) for i, v in enumerate(h)]
    a = list(map(F, A.inverse() * vector(QQ, [l - 1 for l in labels])))
    dirs = [F(v) for v in [2, 3, 5, 7, 11][:rank]]
    dirs[k] = F.one()
    if late_u is not None:
        dirs[0] = F(late_u)
    N = signed_words(typ, k, labels, dirs)
    D = signed_words(typ, k, [1] * rank, dirs)

    def evaluate(w):
        x = R(x0)

        def derivatives(x, full):
            xp = [R.one()]
            for _ in range(max(p[k] for _, p in N + D)):
                xp.append(cut(x * xp[-1]))

            def terms(rows):
                vals = [(cut(f * xp[p[k]]), p) for f, p in rows]

                def get(*indices):
                    return sum(f * prod(p[i] for i in indices) for f, p in vals)

                return get

            n, b = terms(N), terms(D)
            u = inv(b())
            f = cut(n() * u)

            def df(i):
                return cut((n(i) - f * b(i)) * u)

            if not full:
                return f, df(k)
            assert f == w
            grad = [df(i) for i in range(rank)]
            M = []
            for i in range(rank):
                row = []
                for j in range(rank):
                    f2 = cut(
                        (n(i, j) - grad[i] * b(j) - grad[j] * b(i) - f * b(i, j)) * u
                    )
                    row.append(f2 - a[i] * grad[j] - a[j] * grad[i] + a[i] * a[j] * f)
                M.append(row)
            total = R.zero()
            for p in permutations(range(rank)):
                t = R(Permutation([i + 1 for i in p]).signature())
                for i, j in enumerate(p):
                    t = cut(t * M[i][j])
                total += t
            return total

        for _ in range(5):
            f, g = derivatives(x, False)
            x = cut(x - x * (f - w) * inv(g))
        return derivatives(x, True)

    if late_u is not None:
        assert typ == "F4" and k == 2 and order == 3
        c, b, _, ay = a
        U, T, _, Y = dirs
        h, q, P, p = labels
        L = 1 + x0
        Bstar = -F(P) / (1 - x0)
        Cz = Bstar * q * q * (x0 ** (2 * q) - 1) / P
        Cy = Bstar * p * p * (x0**p - 1) / P
        Z = Cy * Y ** (p - 1) / L
        G = -c * Z * (b - ay + (12 * ay / P if p == 2 else 0)) * Y * T
        if q == p + 1:
            G += ay * c * Cz * T**q
        residue = G**2 / (b**4 * Z * L * Y)
        scale = e ** (p - 1)
        derivative = (
            evaluate(scale * (Z + 1))[2 * p] - evaluate(scale * (Z - 1))[2 * p]
        ) / 2
        v = evaluate(scale * Z)
        assert v.valuation() > 2 * p
        t1 = -v[2 * p + 1] / derivative
        v = evaluate(scale * (Z + e * t1))
        assert v.valuation() > 2 * p + 1
        t2 = -v[2 * p + 2] / derivative
        return t2 * U, residue

    def compare(power, poly):
        ratios = []
        for z in map(F, [1, 2, 3, 4, 5, 6]):
            data = evaluate(z * e**power)
            assert data and poly(z)
            ratios.append((data.valuation(), data[data.valuation()] / poly(z)))
        assert len(set(ratios)) == 1
        print(
            typ,
            m,
            d,
            k,
            order,
            "scale",
            power,
            "determinant order",
            ratios[0][0],
            flush=True,
        )

    S = sum(x0**j for j in range(h[k]))
    L = [sum(x0**j for j in range(1 - A[k, i])) if i != k else 0 for i in range(rank)]
    for power, arrivals, tail in ordinary:
        # Each arrival is a path starting immediately after the active vertex.
        P = {
            path[-1]: S * h[path[-1]] ** 2 * prod(dirs[i] ** h[i] for i in path)
            for path in arrivals
        }
        for j, factor in (corrections or {}).items():
            if j in P:
                P[j] *= factor(x0)

        def restricted(z):
            v = {i: z * L[i] * dirs[i] - P.get(i, 0) for i in tail}
            return sum(a[i] ** 2 * prod(v[j] for j in tail if j != i) for i in tail)

        compare(power, restricted)
    if earlier == "triple":
        assert typ == "D4" and k == 1
        idx = [0, 2, 3]
        b = vector(F, [a[i] for i in idx])
        Y = vector(F, [dirs[i] for i in idx])
        H = F(labels[k]) / 2

        def triple(z):
            Z = z / H
            B = matrix(
                F,
                3,
                3,
                lambda i, j: int(i == j)
                * Y[i]
                * (
                    Z**2
                    + Z
                    * (
                        (6 if labels[idx[i]] > 2 else 2 - 8 / F(labels[k])) * Y[i]
                        - sum(Y)
                    )
                    - (9 / H if labels[idx[i]] == 3 else 0) * Y[i] ** 2
                )
                - Z * Y[i] * Y[j],
            )
            return b.dot_product(B.adjugate() * b)

        compare(1, triple)
    elif earlier:
        i, j = k - 1, k + 1
        y, z = dirs[i], dirs[j]
        u, v = a[i], a[j]
        E = v * v * y + u * u * z
        delta = int(not (typ == "F4" or (typ.startswith("B") and k == rank - 2)))
        sigma = int(delta or not dual)
        Q = 4 * v * v * y * y + 4 * delta * u * u * z * z - (u - v) ** 2 * y * z
        V = v * v * y**m + sigma * u * u * z**m
        H = F(m * (d + 1)) / 2
        compare(
            1,
            lambda c: c ** (rank - 3)
            * ((c / H) ** 2 * E + (c / H) * Q - (m * m * V / H if m == 3 else 0)),
        )
        if m > 3:
            compare(m - 2, lambda c: c ** (rank - 3) * ((c / H) * Q - m * m * V / H))
    if shifted == [2, 6, 3, 2]:
        # The near blue cost is 5. The last leaf is still to arrive.
        coeff = 9 * (1 + x0) * F(3) / 6 * dirs[0] ** 2 * dirs[2] ** 3
        compare(
            4,
            lambda t: a[2] ** 2 * t * dirs[3]
            + a[3] ** 2 * (t * L[2] * dirs[2] - coeff),
        )
    if fork == "gap":
        assert labels == [2, 7, 3, 3]
        u, y, z = dirs[0], dirs[2], dirs[3]
        L = 1 + x0
        b = a[2]
        g = (1 + x0**2) / 2
        c = 9 * (1 - x0**3) / (1 - x0)
        cu = 4 * (1 - x0**2) / (1 - x0)
        d0 = b * b * L * (y + z)
        d1 = (
            b * b * (4 * g * (y * y + z * z) + x0 * u * (y + z)) - 4 * b * L * L * y * z
        )
        n1 = -2 * b * L * (z * y**3 + y * z**3)
        r = c * b * b * (y**3 + z**3) / d0
        t = (c * n1 - r * d1) / d0 + r * L * (u + y + z)
        t -= (
            (a[0] / b) ** 2 * (r * L * y - c * y**3) ** 2 / (cu * u * u * L * (y + z))
        )
        v0 = evaluate(e**2 * r)
        v1 = evaluate(e**2 * r + e**3 * t)
        assert v0 and v1.valuation() > v0.valuation()
        print("D4 gap-one correction", t, flush=True)
    elif fork:
        i, j = rank - 2, rank - 1
        y, z = dirs[i], dirs[j]
        b = a[i]
        assert b == a[j]
        gamma = dirs[1] * (1 + x0)
        U = S * m * m * dirs[1] ** m
        N0 = b * b * (y**m + z**m)
        N1 = -2 * b * (z * y**m + y * z**m)
        D0 = b * b * (y + z)
        D1 = b * b * (2 * y * y + 2 * z * z + gamma * (y + z)) - 4 * b * y * z
        slope = sum(L[j] * dirs[j] for j in range(rank))
        z0 = U * N0 / D0
        z1 = U * ((N1 - N0 * D1 / D0) / D0 + slope * N0 / D0)
        A0 = evaluate(e ** (2 * m - 1) * z0)
        A1 = evaluate(e ** (2 * m - 1) * (z0 + e * z1))
        assert A0 and A1.valuation() > A0.valuation()
        print("fork root correction", z1, flush=True)


def late_test(labels):
    # Read the e^(p+1) coefficient from the original four by four determinant.
    # Interpolate U times this coefficient from nonzero U and test its constant.
    values = [
        test("F4", 1, 0, 2, False, 3, [], shifted=labels, late_u=i) for i in range(1, 6)
    ]
    actual = sum(
        (-1) ** (i - 1) * [5, 10, 10, 5, 1][i - 1] * values[i - 1][0]
        for i in range(1, 6)
    )
    assert actual != 0 and all(x[1] == actual for x in values), (actual, values)
    print("late vanishing layer", labels, "residue", actual, flush=True)


if __name__ == "__main__":
    test(
        "A5",
        3,
        1,
        2,
        False,
        2,
        [(2, [[1], [3]], [0, 1, 3, 4]), (5, [[1, 0], [3, 4]], [0, 4])],
        earlier=True,
    )
    test("A4", 5, 1, 1, False, 2, [(4, [[0], [2]], [0, 2, 3])], earlier=True)
    test(
        "A5",
        2,
        1,
        2,
        False,
        4,
        [(1, [[1], [3]], [0, 1, 3, 4]), (3, [[1, 0], [3, 4]], [0, 4])],
    )
    test(
        "D4",
        3,
        1,
        0,
        False,
        2,
        [(2, [[1]], [1, 2, 3]), (5, [[1, 2], [1, 3]], [2, 3])],
        fork=True,
    )
    test("B4", 2, 2, 0, True, 3, [(1, [[1]], [1, 2, 3]), (3, [[1, 2]], [2, 3])])
    test("C4", 2, 2, 0, True, 3, [(3, [[1]], [1, 2, 3]), (7, [[1, 2]], [2, 3])])
    # Delayed C terminal entry and its normalized mixed derivative.
    test(
        "C4",
        2,
        3,
        2,
        False,
        4,
        [(1, [[1]], [0, 1, 3]), (3, [[1, 0], [1, 3]], [0, 3])],
        corrections={3: lambda x: F(1) / 2},
    )
    test("C5", 2, 1, 3, False, 4, [(3, [[2, 1], [2, 4]], [0, 1, 4])])
    # A single zero first layer, arriving alone in the dual stretch.
    test("C4", 2, 2, 2, True, 3, [(1, [[3]], [0, 1, 3]), (3, [[1]], [0, 1])])
    # A transformed short terminal active node with h=2.
    test(
        "B4",
        3,
        2,
        3,
        False,
        9,
        [(2, [[2]], [0, 1, 2]), (5, [[2, 1]], [0, 1])],
        corrections={i: lambda x: 1 + x**3 for i in [1, 2]},
    )
    # Both double-bond versions of the cubic shared-layer test.
    test("B4", 3, 1, 2, True, 2, [], earlier=True)
    test("B4", 3, 1, 2, False, 2, [], earlier=True)
    # Both branch-point null pencils and the ordinary triple tie in D4.
    test("D4", 3, 1, 1, False, 2, [], earlier="triple")
    test("D4", 5, 1, 1, False, 2, [], earlier="triple")
    test("D4", 2, 1, 1, False, 4, [(1, [[0], [2], [3]], [0, 2, 3])])
    # The delayed F4 branch across the double bond in either stretch.
    test(
        "F4",
        2,
        3,
        2,
        False,
        4,
        [(1, [[3]], [0, 1, 3]), (3, [[3, 1]], [0, 1])],
        corrections={1: lambda x: F(1) / 2},
    )
    test("F4", 2, 1, 1, True, 4, [(1, [[0]], [0, 2, 3]), (5, [[0, 2]], [2, 3])])
    test("F4", 3, 1, 1, True, 2, [], earlier=True)
    test("F4", 3, 1, 1, False, 2, [], earlier=True)
    test("D4", 1, 0, 1, False, 7, [], fork="gap", shifted=[2, 7, 3, 3])
    test("D4", 1, 0, 1, False, 2, [], earlier="triple", shifted=[3, 4, 5, 7])
    test("D4", 1, 0, 1, False, 2, [], earlier="triple", shifted=[2, 8, 3, 5])
    test("A4", 1, 0, 1, False, 3, [], shifted=[2, 6, 3, 2])
    late_test([2, 4, 3, 2])
    late_test([2, 5, 3, 4])
