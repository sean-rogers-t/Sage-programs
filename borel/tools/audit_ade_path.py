"""Characteristic-zero checks for the independent-support determinant theorem."""

from sage.all import (
    CartanMatrix,
    Graph,
    PolynomialRing,
    QQ,
    RootSystem,
    binomial,
    matrix,
    prod,
    vector,
)


def plus(*parts):
    result = {}
    for poly in parts:
        for b, c in poly.items():
            result[b] = result.get(b, 0) + c
    return {b: c for b, c in result.items() if c}


def scale(a, f):
    return {b: a * c for b, c in f.items() if a * c}


def times(f, g):
    out = {}
    for b, c in f.items():
        for d, e in g.items():
            if not b & d:
                out[b | d] = out.get(b | d, 0) + c * e
    return {b: c for b, c in out.items() if c}


def edge_check(typ, labels, k):
    """Enumerate low terms by actual Weyl matrices and solve without log A."""
    A = CartanMatrix(typ)
    n = len(labels)
    W = RootSystem(typ).root_lattice().weyl_group()
    S = list(W.simple_reflections())
    highest = A.inverse() * vector(QQ, labels)
    seen = {W.one()}
    stack = [W.one()]
    rows = []
    while stack:
        w = stack.pop()
        q = list(map(int, highest - w.matrix() * highest))
        if any(q[i] > labels[i] for i in range(n) if i != k):
            continue
        assert all(q[i] in (0, labels[i]) for i in range(n) if i != k)
        b = sum(1 << i for i in range(n) if i != k and q[i])
        rows.append((b, q[k], int(w.matrix().det())))
        for s in S:
            v = s * w
            if v not in seen and v.length() == w.length() + 1:
                seen.add(v)
                stack.append(v)
    # Also compare the entire low numerator, leaving the edge variable free.
    expected = []
    for b in range(1 << n):
        if b & (1 << k):
            continue
        support = [i for i in range(n) if b & (1 << i)]
        if any(A[i, j] for i in support for j in support if i < j):
            continue
        t = labels[k] - sum(A[k, i] * labels[i] for i in support)
        expected += [(b, 0, (-1) ** len(support)), (b, t, -((-1) ** len(support)))]
    assert sorted(rows) == sorted(expected)

    # Solve x = -(1 + u) degree by degree in square-zero variables.
    assert labels[k] % 2 == 0

    def numerator(u):
        powers = [{0: QQ.one()}]
        for _ in range(n - 1):
            powers.append(times(u, powers[-1]))
        total = {}
        for b, t, sign in rows:
            xp = plus(*(scale(binomial(t, j), v) for j, v in enumerate(powers)))
            total = plus(total, times({b: sign * (-1) ** t}, xp))
        return total

    u = {}
    for j in range(1, n):
        update = numerator(u)
        assert all(int(b).bit_count() >= j for b in update)
        u = plus(
            u,
            scale(
                QQ(1) / labels[k],
                {b: c for b, c in update.items() if int(b).bit_count() == j},
            ),
        )
    assert not numerator(u)
    g = Graph(
        [list(range(n)), [(i, j) for i in range(n) for j in range(i) if A[i, j]]],
        format="vertices_and_edges",
    )
    for j in range(n):
        if j == k:
            continue
        path = g.shortest_path(k, j)[1:]
        b = sum(1 << i for i in path)
        assert u.get(b, 0) == QQ((-1) ** labels[path[0]] - 1) / labels[k]
    print(typ, "edge", k + 1, "low Weyl terms", len(rows))


def f4():
    R = RootSystem("F4").root_lattice()
    roots = [tuple(v.to_vector()) for v in R.positive_roots()]
    for y, z, expected in [(0, 2, [1]), (1, 1, [1]), (0, 1, [0, 1])]:
        assert sorted(b for a, b, c, d in roots if (a, c, d) == (y, z, 1)) == expected
    A = CartanMatrix("F4")
    for d in (1, 3, 7):
        top = A.inverse() * vector(QQ, [1, 1, d + 1, 1])
        denom, num = {}, {}
        for w in R.weyl_group():
            u, z, x, y = map(int, top - w.matrix() * top)
            if max(u, z, y) > 1:
                continue
            bit = u + 2 * z
            c = w.matrix().det() * (-1) ** x
            if y == 0:
                assert c
                denom = plus(denom, {bit: -x * c})
            else:
                num = plus(num, {bit: c})
        g = scale(1 / QQ(denom[0]), plus(denom, {0: -denom[0]}))
        inv = scale(1 / QQ(denom[0]), plus({0: 1}, scale(-1, g), times(g, g)))
        assert times(inv, denom) == {0: 1}
        coeff = times(num, inv)
        assert coeff[2] == coeff[3] == coeff[0] * QQ(2) / (d + 1)
    print("F4 spectator roots and delayed mixed derivatives checked")


def face():
    R = PolynomialRing(QQ, "t", 4)
    t = R.gens()
    pairs = [a * b for i, a in enumerate(t) for b in t[:i]]
    f = prod(a + b for i, a in enumerate(t) for b in t[:i]) * sum(p**2 for p in pairs)
    pt = (1, 2, 3, -QQ(11) / 6)
    assert sum(pairs)(*pt) == 0 and f(*pt) == -QQ(302575) / 324

    def D(g, j):
        return t[j] * g.derivative(t[j])

    H = matrix(
        QQ,
        3,
        3,
        lambda i, j: (f * D(D(f, i), j) - D(f, i) * D(f, j))(*pt) / f(*pt) ** 2,
    )
    assert H.det() == -QQ(24296184352934412336) / 39098314029604375
    print("D4 face log Hessian", H.det())


def quartic():
    R = PolynomialRing(QQ, names=("c", "s", "t", "Z", "x", "y"))
    c, s, t, z, x, y = R.gens()
    a = z * z - s * z + c * t
    q = a * a + s * a * (5 * z - c * s) + t * (5 * z - c * s) ** 2 - t * z * z
    assert (
        q.subs({s: x + y, t: x * y})
        == (z * z + z * (4 * x - y) - c * x * x) * (z * z + z * (4 * y - x) - c * y * y)
        - z * z * x * y
    )
    disc = q.derivative(t).subs({t: 0}) ** 2 - 4 * c * c * q.subs({t: 0})
    assert (
        disc.subs({z: 0}) == 0
        and disc.derivative(z).subs({z: 0}) == -4 * c**3 * s**3
    )
    assert 16 * q.subs({t: s * s / 4}) == (4 * z * z + 4 * s * z - c * s * s) * (
        4 * z * z + 8 * s * z - c * s * s
    )
    print("quartic discriminant and norm checked")


if __name__ == "__main__":
    face()
    f4()
    quartic()
    for typ, labels in [
        ("D5", [3, 3, 3, 6, 6]),
        ("E6", [6, 6, 3, 3, 3, 6]),
        ("E7", [3, 6, 6, 3, 6, 3, 6]),
        ("E8", [6, 3, 3, 6, 3, 6, 3, 6]),
        # Adjacent support, testing both zero and nonzero path coefficients.
        ("A5", [4, 6, 3, 2, 7]),
    ]:
        for k, h in enumerate(labels):
            if h == 6:
                edge_check(typ, labels, k)
