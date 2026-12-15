"""Exact checks of delayed paths, leaf pole and shared layers."""

from sage.all import (
    CartanMatrix,
    CyclotomicField,
    Graph,
    PolynomialRing,
    QQ,
    RootSystem,
    binomial,
    matrix,
    vector,
)


def low_rows(typ, labels, center, cap):
    """Actual Weyl matrices, pruning by monotonicity of shifted deficits."""
    A = CartanMatrix(typ)
    W = RootSystem(typ).root_lattice().weyl_group()
    S = list(W.simple_reflections())
    top = A.inverse() * vector(QQ, labels)
    seen = {W.one()}
    stack = [W.one()]
    while stack:
        w = stack.pop()
        q = list(map(int, top - w.matrix() * top))
        t = q[center]
        q[center] = 0
        if sum(q) > cap:
            continue
        yield tuple(q), t, int(w.matrix().det())
        for s in S:
            v = s * w
            if v not in seen and v.length() == w.length() + 1:
                seen.add(v)
                stack.append(v)


def displacement(typ, labels, center, order):
    """Solve x = zeta * (1 + u) without using the independence polynomial."""
    A = CartanMatrix(typ)
    n = len(labels)
    adj = lambda i, j: A[i, j] < 0
    g = Graph(
        [list(range(n)), [(i, j) for i in range(n) for j in range(i) if adj(i, j)]],
        format="vertices_and_edges",
    )
    multiplier = (
        lambda j: 2 if typ.startswith("C") and j == n - 1 and center < n - 1 else 1
    )
    blue = [i for i, p in enumerate(labels) if multiplier(i) * p % order == 0]
    comp = g.subgraph(blue).connected_component_containing_vertex(center, sort=False)
    frontier = [i for i in range(n) if i not in blue and any(adj(i, j) for j in comp)]
    h = min(labels[i] for i in frontier)
    nearest = [i for i in frontier if adj(center, i) and labels[i] == h]
    assert nearest
    paths = {j: g.shortest_path(center, j)[1:] for j in range(n) if j != center}
    cost = {
        j: sum(labels[i] for i in path) + (h if path[0] in blue else 0)
        for j, path in paths.items()
    }
    cap = max(cost.values()) + 1
    K = CyclotomicField(order)
    z = K.gen()
    R = PolynomialRing(K, "Y", n)
    rows = list(low_rows(typ, labels, center, cap))
    # Coefficients at x=zeta*(1+u) as polynomials in the full transverse variables.
    coeff = [R.zero() for _ in range(cap // 2 + 1)]
    for q, t, s in rows:
        a = R({q: K(s) * z**t})
        for j in range(min(t, (cap - sum(q)) // 2) + 1):
            coeff[j] += binomial(t, j) * a

    def numerator(u):
        value = R.zero()
        for c in reversed(coeff):
            value = R(
                {q: a for q, a in (value * u + c).dict().items() if sum(q) <= cap}
            )
        return value

    assert coeff[0].constant_coefficient() == 0
    assert coeff[1].constant_coefficient() == -labels[center]
    u = R.zero()
    for _ in range(cap):
        correction = numerator(u)
        if not correction:
            break
        u += correction / K(labels[center])
    assert not numerator(u)
    delayed = []
    for j, path in paths.items():
        terms = {q: a for q, a in u.dict().items() if q[j] > 0}
        assert min(map(sum, terms)) == cost[j]
        assert all(q[j] != labels[j] + 1 for q in terms)
        base = [labels[i] if i in path else 0 for i in range(n)]
        v = path[0]
        lead = R({q: a for q, a in terms.items() if sum(q) == cost[j]})
        if v not in blue:
            assert lead == R(
                {tuple(base): (z ** (-A[center, v] * labels[v]) - 1) / labels[center]}
            )
        else:
            for k in nearest:
                unit = (z ** (-A[center, k] * h) - 1) / labels[center]
                powers = base.copy()
                powers[k] += h
                lead -= R(
                    {tuple(powers): unit * (-A[center, v]) * labels[v] / labels[center]}
                )
            if lead:
                assert len(path) >= 2 and path[1] in nearest_frontier(
                    labels, frontier, h
                )
                powers = base.copy()
                powers[v] += h
                assert list(map(tuple, lead.dict())) == [tuple(powers)]
                delayed.append((j + 1, lead))
    print(
        typ, "center", center + 1, "order", order, "costs", cost, "mixed ties", delayed
    )


def nearest_frontier(labels, frontier, h):
    return [i for i in frontier if labels[i] == h]


def leaf_identity():
    # Differentiate the two-variable restricted determinant quotient independently.
    R = PolynomialRing(QQ, names=("a", "b", "l", "c", "gy", "gz", "t", "e", "q", "v"))
    a, b, l, c, gy, gz, t, e, q, v = R.gens()
    # Work at Z'=1,Y=q, q=-a^2*l/b^2. Let c denote C*q^t.
    # C' is fixed by exact leading cancellation. The quotient at that pole is t*c/q.
    K = R.fraction_field()
    cp = -b * b * c / (a * a)
    u = vector(K, [b - e * l, -a + e * q])
    N = matrix(K, [[c, 0], [0, cp]])
    D = matrix(K, [[q + 4 * e * gy * q * q, 0], [0, l + 4 * e * gz]])
    actual = (u.dot_product((N - (t * c / q) * D) * u)).derivative(e).subs({e: 0})
    expected = (
        2
        * c
        / q
        * (
            b * q * (-l + b * q / a)
            - t * (2 * b * b * gy * q * q + 2 * a * a * gz - (a + b) * l * q)
        )
    )
    assert actual == expected
    # Nonreal roots with positive t and (1+zeta)^t rational magnitude
    # have orders 3,4,6. Check the three symbolic evaluations.
    z = CyclotomicField(3).gen()
    assert (-(1 + z)) ** 3 == 1
    for k, g in [(4, 0), (6, QQ(1) / 3)]:
        z = CyclotomicField(k).gen()
        assert (1 + z * z) / (1 + z) ** 2 == g
    print("one-immediate leaf quotient and phase checks passed")


def shared_tests():
    R = PolynomialRing(QQ, names=("x", "y", "g", "d", "z", "u"))
    x, y, g, d, z, u = R.gens()
    f = (
        1 - x**8 - y**2 + x**10 * y**2 + x**8 * y**10 - x**10 * y**10
    ) / ((1 - x) * (1 - y) * (1 - x * y))
    at = {x: -QQ(1) / 3, y: 2}
    assert f.subs(at) == QQ(2816) / 2187 and (1 + x + x * y).subs(at) == 0
    D = lambda v, i: i * v.derivative(i)
    H = matrix(
        R.fraction_field(),
        [[D(D(f, i) / f, j).subs(at) for i in (x, y)] for j in (x, y)],
    )
    assert H.det() == -QQ(18225) / 10903552
    # Two-coordinate sections and mixed cubic specialization.
    C = (z * z + z * (4 * x - y) - d * x * x) * (z + g * y - x) - z * x * y
    assert C.subs({z: u * x}).derivative(x).subs({x: 0}) == -u * g * y * y
    v = R(C.subs({z: u * (g * y - x)}) / (g * y - x))
    assert v.subs({x: g * y}) == g * y * y * (-d * g * (u + 1) - u)
    P = x
    assert (P**3 * (1 + (18 / P) * (-8 / P) * (1 - 8 / P))) == P**3 - 144 * P + 1152
    assert P**3 - 144 * P + 1152 == (P - 8) ** 2 * (P + 16) + 48 * P + 128
    print("shared cubic and exceptional (8,2) face checked")


def double_faces():
    roots = [
        tuple(v.to_vector()) for v in RootSystem("C3").root_lattice().positive_roots()
    ]
    assert sum(QQ(2) ** b * (-QQ(1) / 3) ** a for a, b, c in roots if c == 1) != 0
    for typ, labels, d, m in [("B2", [4, 3], 1, 2), ("C2", [3, 5], 2, 3)]:
        K = CyclotomicField(m)
        zeta = K.gen()
        R = PolynomialRing(K, "x,z")
        x, z = R.gens()

        def alt(a):
            return sum(c * x**t * z ** q[1] for q, t, c in low_rows(typ, a, 0, 100))

        f = R(alt(labels) / alt([1, 1]))
        D = lambda u, v: v * u.derivative(v)
        B = matrix(
            R.fraction_field(), [[D(D(f, u) / f, v) for u in (x, z)] for v in (x, z)]
        )
        p = R(f**3 * B.det()).subs({x: zeta})
        assert min(q[1] for q in p.dict()) == labels[1]
        # Direct orbit sums, for representative polygons and internal orbits.
        A = CartanMatrix(typ)
        W = RootSystem(typ).root_lattice().weyl_group()
        l = 6
        top = A.inverse() * vector(QQ, [l, 0])
        for j in range(4):
            start = A.inverse() * vector(QQ, [l - 2 * j, 0])
            exps = [tuple(map(int, top - w.matrix() * start)) for w in W]
            assert all(a >= 0 and b >= 0 for a, b in exps)
            f = sum(x**a * z**b for a, b in exps)
            assert f == sum(
                x ** (l + a - d * b) * z ** (2 * l // d - b) for a, b in exps
            )
        print(typ, "face pole and reversed powers checked")


if __name__ == "__main__":
    leaf_identity()
    shared_tests()
    displacement("A4", [2, 6, 3, 2], 1, 3)
    displacement("D5", [2, 3, 6, 2, 2], 2, 3)
    displacement("E6", [2, 2, 3, 3, 3, 2], 3, 3)
    double_faces()
    displacement("B4", [2, 2, 4, 4], 2, 4)
    displacement("B4", [2, 4, 4, 3], 1, 4)
    displacement("C4", [2, 3, 3, 2], 1, 3)
    displacement("C4", [2, 2, 5, 3], 2, 5)
    # The weakened C gcd condition allows a blue long terminal.
    displacement("C4", [2, 2, 4, 2], 2, 4)
    displacement("C5", [2, 2, 2, 4, 2], 3, 4)
