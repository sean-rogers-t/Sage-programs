"""Exact tests for WALL_FOLD_F4_END.md. Run with sage -python."""

from collections import Counter
from itertools import combinations, combinations_with_replacement

from sage.all import (
    GF,
    PolynomialRing,
    QQ,
    RootSystem,
    WeylCharacterRing,
    ZZ,
    matrix,
    prod,
)


def logd(f, z):
    return z * f.derivative(z)


def matrix2(f, letters):
    return matrix([[logd(logd(f, z), w) for z in letters] for w in letters])


def h(r, letters):
    return sum(prod(c) for c in combinations_with_replacement(letters, r))


def first_layer():
    R = PolynomialRing(QQ, names="a,b,c")
    letters = R.fraction_field().gens()
    X = [t + 1 / t for t in letters]
    P = prod(X) + sum(X)
    J = R(matrix2(P, letters).det() * prod(letters) ** 3)
    assert J.degree() == 14
    mod = J.change_ring(GF(11))
    assert mod.degree() == 14
    assert [(f.degree(), e) for f, e in mod.factor()] == [(14, 1)]
    assert mod(1, 2, 7) == 0 and any(f(1, 2, 7) for f in mod.gradient())

    P = prod(X)
    Y = [t * t + 1 / t**2 for t in letters]
    assert matrix2(P, letters).det() == 16 * P * (sum(Y) - 2)
    Q = prod(Y) + sum(a * b for a, b in combinations(Y, 2)) + 3 * sum(Y) + 5
    assert (P**2 + prod(Y)) / 2 + sum(Y) + 1 == Q
    # Compute both Schur perturbations at an algebraic intersection independently.
    from sage.all import QQbar as K, vector

    z = [K(-1).sqrt(), ((3 + K(5).sqrt()) / 2).sqrt(), ((1 + K(-3).sqrt()) / 2).sqrt()]

    def ev(f):
        return f.numerator()(*z) / f.denominator()(*z)

    M = matrix2(P, letters).apply_map(ev)
    assert M.rank() == 2
    v = vector(K, [0, 5 / ev(logd(Y[1], letters[1])), -3 / ev(logd(Y[2], letters[2]))])
    assert not M * v
    assert not sum(a * ev(logd(P, t)) for a, t in zip(v, letters))
    for f, ans in ((sum(Y) + 2, 12), (Q, 36)):
        assert v * matrix2(f, letters).apply_map(ev) * v == ans


def layers():
    rs = RootSystem(["F", 4])
    R = rs.root_lattice()
    roots = list(R.positive_roots())
    C = rs.cartan_type().cartan_matrix()

    def pair(beta, i):
        return sum(beta[j] * C[i - 1, j - 1] for j in range(1, 5))

    for i, j, l, m, k in ((1, 2, 3, 4, 2), (4, 3, 2, 1, 1)):
        assert C.inverse()[i - 1, i - 1] == 2 and C.inverse()[j - 1, i - 1] == 3
        cmap = lambda beta: (-pair(beta, l), -pair(beta, m))
        weights = [(1, 0), (-1, 1), (0, -1)]

        def sums(points):
            return [tuple(map(sum, zip(*s))) for s in points]

        P = sums(combinations_with_replacement(weights, k))
        Sym = sums(combinations_with_replacement(P, 2))
        Alt = sums(combinations(P, 2))
        Cart = sums(combinations_with_replacement(weights, 2 * k))
        extra = [(-a, -b) for a, b in P] if k == 2 else []
        assert Counter(Sym) == Counter(Cart + extra)
        if k == 2:
            A = WeylCharacterRing(["A", 2], style="coroots")
            mult = A(2, 1).weight_multiplicities()
            diff = lambda w: (w[0] - w[1], w[1] - w[2])
            assert Counter(Alt) == Counter({diff(w): m for w, m in mult.items()})
        one = [(r, c) for r in range(2) for c in P]
        two = (
            [(1, c) for c in extra]
            if k == 2
            else [(r, c) for r in range(3) for c in Alt]
        )
        for n, w in ((1, one), (2, two)):
            assert Counter(
                (beta[i], cmap(beta)) for beta in roots if beta[j] == n
            ) == Counter(w)
        assert C[j - 1, l - 1] == -(3 - k)

        # Centering the three free angular variables in C3 or B3.
        def triple(beta):
            if i == 1:
                a, b, c = (-pair(beta, h) for h in (4, 3, 2))
                return a + b + c, b + c, c
            a, b, c = (-pair(beta, h) for h in (1, 2, 3))
            return 2 * a + 2 * b + c, 2 * b + c, c

        from itertools import product

        expected = list(product((-1, 1), repeat=3))
        units = [
            tuple(a * int(r == s) for s in range(3)) for r in range(3) for a in (-1, 1)
        ]
        if i == 1:
            expected += units
        else:
            assert Counter(triple(b) for b in roots if b[i] == 2) == Counter(
                [tuple(2 * a for a in w) for w in units] + [(0, 0, 0)]
            )
        assert Counter(triple(b) for b in roots if b[i] == 1) == Counter(expected)


def edge():
    t, c = PolynomialRing(QQ, names="t,c").fraction_field().gens()
    y = t ** (-3)

    def D(r, d, v):
        # Differentiate complete symmetric polynomials by the weights.
        return sum(
            sum(v[j] for j in js) ** d * prod([t, t, t ** (-2)][j] for j in js)
            for js in combinations_with_replacement(range(3), r)
        )

    for k in (1, 2):
        for v in ((1, 1, -2), (1, -1, 0)):
            G = D(k, 1, v)
            H = D(k, 2, v)
            N = D(2 * k, 2, v)
            if v[2] == 0:
                assert G == 0
                assert N / H / t**k == (
                    4 + y
                    if k == 1
                    else (40 + 20 * y + 8 * y * y + 2 * y**3) / (8 + 2 * y)
                )
            elif k == 1:
                assert G / t == 2 - 2 * y and H / t == 2 + 4 * y
                assert N / t**2 == 12 + 2 * y + 16 * y * y
            else:
                assert (
                    G / t**2 == 6 - 2 * y - 4 * y * y
                    and H / t**2 == 12 + 2 * y + 16 * y * y
                )
                assert N / t**4 == 80 + 4 * y + 12 * y * y + 50 * y**3 + 64 * y**4
                Y = PolynomialRing(t.parent(), "Y").gen()
                G0, H0 = 6 - 2 * Y - 4 * Y**2, 12 + 2 * Y + 16 * Y**2
                N0 = 80 + 4 * Y + 12 * Y**2 + 50 * Y**3 + 64 * Y**4
                assert ((N0 - c * G0**2) % H0)[0] == (1775 - 1269 * c) / 16


def ambient():
    """Check two actual adjacent-layer expansions separately from the root calculations."""
    A = WeylCharacterRing(["F", 4], style="coroots")
    ic = matrix(QQ, A.cartan_type().cartan_matrix()).inverse()
    for i, j, l, m, k in ((1, 2, 3, 4, 2), (4, 3, 2, 1, 1)):
        for d in (1, 2, 3):
            labels = [d * int(h == i) for h in range(1, 5)]
            mult = A(*labels).weight_multiplicities()
            # Use ambient simple coroot labels to read deficits and the A2 weights.
            coroots = A.space().simple_coroots()
            from sage.all import vector, CyclotomicField

            P = [
                tuple(map(sum, zip(*s)))
                for s in combinations_with_replacement(((1, 0), (-1, 1), (0, -1)), k)
            ]
            Q = [
                tuple(map(sum, zip(*s)))
                for s in combinations_with_replacement(
                    ((1, 0), (-1, 1), (0, -1)), 2 * k
                )
            ]
            got = Counter()
            V = Counter()
            xi = CyclotomicField(d).gen()
            for w, mult_w in mult.items():
                lab = vector(QQ, [w.inner_product(coroots[h]) for h in range(1, 5)])
                e = ic * (vector(labels) - lab)
                key = (lab[l - 1], lab[m - 1])
                if e[j - 1] == 1:
                    got[(e[i - 1], key)] += mult_w
                if d > 1 and e[j - 1] == 2:
                    V[key] += mult_w * xi ** ZZ(e[i - 1])
            assert got == Counter((p, q) for p in range(1, d + 1) for q in P)
            if d > 1:
                assert {t: v for t, v in V.items() if v} == {
                    t: -xi * v for t, v in Counter(Q).items()
                }


def branch():
    """Check the chosen normal, first velocities, cubic, hull and degree estimates."""
    from sage.all import Polyhedron, vector
    from itertools import product

    R = PolynomialRing(QQ, names="a,b,c")
    letters = R.fraction_field().gens()
    for i in (1, 4):
        X = [t + 1 / t for t in letters]
        P = prod(X)
        if i == 1:
            P += sum(X)
            Q1 = (
                1
                + sum(t * t - 2 for t in X)
                + sum(t * u for t, u in combinations(X, 2))
                + 3
            )
            Q = (
                1
                + (P**2 + prod(t * t - 2 for t in X) + sum(t * t - 2 for t in X)) / 2
            )
            ratio = (QQ(9) / 40, QQ(17) / 16)
            # Reduce in the quotient by a+a^-1 squared minus 7/3.
            f = 3 * (letters[0] ** 2 + 1) ** 2 - 7 * letters[0] ** 2
        else:
            X = [t * t + t ** (-2) for t in letters]
            Q1 = 2 + sum(X)
            Q = Q1 - 1 + (P**2 + prod(X)) / 2
            ratio = (QQ(9) / 32, QQ(43) / 32)
            f = 3 * (letters[0] ** 4 + 1) - 2 * letters[0] ** 2

        def vanishes(g):
            k = R(g.numerator()).subs({R.gen(1): R.gen(0), R.gen(2): R.gen(0)})
            return not k.quo_rem(R(f))[1]

        M = matrix2(P, letters)
        assert all(vanishes(w) for w in M * vector([1] * 3))
        assert not vanishes(M[0, 0] - M[0, 1])

        def diagonal(H):
            return sum(logd(H, t) for t in letters)

        assert not vanishes(P * diagonal(P))
        for H, c in zip((Q1, Q), ratio):
            assert vanishes(diagonal(H) - c * P * diagonal(P))
    y, x, z, b = PolynomialRing(QQ, names="y,x,z,b").gens()
    d = (b**3 - (x + 64) * b * b + z * b - y).discriminant(b)
    for k, val in ((3, -4 * 64**3 * y), (4, 64**2 * (z * z - 12 * x * y))):
        assert (
            sum(
                d.monomial_coefficient(m) * m
                for m in d.monomials()
                if 3 * m.degree(y) + m.degree(x) + 2 * m.degree(z) == k
            )
            == val
        )
    R = RootSystem(["F", 4]).ambient_space()
    for v in (R.fundamental_weights()[1], R.fundamental_weights()[4]):
        P = Polyhedron(vertices=[w.to_vector() for w in v.orbit()])
        assert 48 * P.volume() == (384 if v == R.fundamental_weights()[1] else 96)
        for h in P.inequalities():
            assert all(h.eval(w) in {0, h.b(), 2 * h.b()} for w in P.vertices())
    assert 7 * 2 ** (20 - 5) > 96 * 2**4 and 2**12 - 1 > 96 * 2**4
    assert 7 * 2 ** (188 - 5) > 384 * 2**4


if __name__ == "__main__":
    first_layer()
    layers()
    edge()
    branch()
    ambient()
    print(
        "F4 end rays: Hessian, smoothing, layers, branch data and both edge tests passed."
    )
