"""Independent E6/E7 audit of critical germs and the lifted E7 Weyl return.

Run with sage -python from the borel directory. All computations are exact.
No stored facet, sign or Hessian data are read from the other checks.
"""

from itertools import combinations, product

from sage.all import (
    CartanMatrix,
    GF,
    NumberField,
    PolynomialRing,
    QQ,
    ZZ,
    identity_matrix,
    matrix,
    vector,
    zero_matrix,
)


def orbit(n):
    """Dynkin labels, simple reflections and fundamental coweight coordinates."""
    c = matrix(ZZ, CartanMatrix(["E", n]))
    start = identity_matrix(ZZ, n).column(0 if n == 6 else 6)
    weights = {tuple(start)}
    queue = [start]
    while queue:
        v = queue.pop()
        for i, h in enumerate(v):
            if h:
                w = v - h * c.column(i)
                if tuple(w) not in weights:
                    weights.add(tuple(w))
                    queue.append(w)
    assert len(weights) == {6: 27, 7: 56}[n]
    return c, [vector(ZZ, w) for w in sorted(weights)]


def germ(n, c, weights):
    # In E6 use the facet opposite omega1. In E7 use the first simple coroot.
    d = n - 1
    twice_center = -identity_matrix(ZZ, n).column(0) if n == 6 else c.column(0)
    axes = [(u - v) / 2 for u, v in combinations(weights, 2) if u + v == twice_center]
    assert len(axes) == d
    frame = matrix(QQ, axes + [twice_center / 2]).transpose()
    columns = [frame.inverse() * w for w in weights]
    h, k = (2, 3) if n == 6 else (1, 1)
    assert {h * w[-1] for w in columns} == {h, h - k, h - 2 * k}

    # Put s_d=R^2 and s_i=1 elsewhere. Compute the first jets of
    # the whole homogenized character gradient and log Hessian by summing
    # its weights in the adapted frame. There is no half-spin simplification.
    t = PolynomialRing(QQ, "t").gen()
    K = NumberField(t**4 + 2 * QQ(1) / (d - 1) * t**2 + 1, "R")
    R = K.gen()
    s = R**2
    assert s + 1 / s == -2 * QQ(1) / (d - 1)
    jets = []
    for sheet in [1] if n == 6 else [1, -1]:
        p = [vector(K, n), vector(K, n)]
        H = [zero_matrix(K, n), zero_matrix(K, n)]
        dH = zero_matrix(K, n)
        for w in columns:
            level = int((h - h * w[-1]) / k)
            if level > 1:
                continue
            mon = R ** ZZ(2 * w[d - 1]) * sheet**level
            u = vector(K, w)
            summand = mon * u.column() * u.row()
            p[level] += mon * u
            H[level] += summand
            if level == 0:
                dH += u[d - 1] * summand
        assert H[0].rank() == n - 1
        b = H[0].right_kernel().basis()[0]
        b = b / b[-1]
        assert p[0][-1] != 0 and b * p[0] == 0
        assert all(b[i] == 0 for i in range(d - 1)) and b[d - 1] != 0
        adj = H[0].adjugate()
        # The determinant varies in the last tangent direction. The projective
        # kernel has nonzero component there, so the fold is transverse.
        den = (adj * dH).trace()
        assert den != 0
        motion = -(adj * H[1]).trace() / den
        jet = p[1] + motion * H[0].column(d - 1)
        # The reduced angular conormal coefficient divided by the leading
        # radial coefficient. E6 has exponent 3-2=1. E7 has exponent 1-1=0.
        ratio = b * jet
        assert ratio and ratio == b * p[1]
        jets.append(ratio)
    if n == 7:
        assert jets[0] == -jets[1]
    print("E%d angular/radial coefficients" % n, jets)


def e7_returns(c, weights):
    # r is the first simple coroot. lambda is the last fundamental
    # coweight in the simple-coroot basis. D=2*lambda is integral.
    D = vector(ZZ, 2 * c.inverse().column(6))
    alpha = c.column(0)
    assert (
        matrix(GF(2), c.augment(identity_matrix(ZZ, 7).column(6).column())).rank() == 7
    )
    facet = [w for w in weights if w[0] == 1]
    assert len(facet) == 12
    exps = [tuple(map(int, (w - facet[0])[1:])) for w in facet]
    # Work with 1,i,-1,-i represented by pairs. A point p is the tuple m of
    # exponents of i on omega2 through omega7. Test all p^2=z restricted
    # to r-perp. This counts 20 distinct zeros of the face polynomial and
    # its logarithmic gradient, exhausting the known total.
    real, imag = [1, 0, -1, 0], [0, 1, 0, -1]
    points = []
    for bits in product(range(2), repeat=6):
        m = tuple((int(d) + 2 * b) % 4 for d, b in zip(D[1:], bits))
        ind = [sum(a * b for a, b in zip(m, e)) % 4 for e in exps]
        if any(
            sum(table[t] * v for t, v in zip(ind, row))
            for table in (real, imag)
            for row in [(1,) * 12] + list(zip(*exps))
        ):
            continue
        assert all(t % 2 == 0 for t in ind)
        Hess = sum(
            real[t] * vector(e).column() * vector(e).row() for t, e in zip(ind, exps)
        )
        assert Hess.det() != 0
        points.append(m)
    assert len(set(points)) == 20
    for m in points:
        inv = tuple((-v) % 4 for v in m)
        assert inv in points and inv != m

    # k=<nu,r> integral and u=2*nu integral. beta=u-k*alpha.
    # Each phase exponent is 2*k + m.beta - u.D modulo four.
    # The total is periodic in u modulo four even when individual exponents
    # need modulo eight in the first coordinate. Check the larger modulus.
    tested = 0
    for k in range(4):
        for tail in product(range(4), repeat=6):
            u = (2 * k,) + tail
            beta = tuple(v - k * int(a) for v, a in zip(u, alpha))
            assert beta[0] == 0
            offset = 2 * k - sum(v * int(d) for v, d in zip(u, D))
            signs = [
                (offset + sum(a * b for a, b in zip(m, beta[1:]))) % 4 for m in points
            ]
            assert set(signs) <= {0, 2}
            assert sum(signs) % 4 == 0
            tested += 1
    print(
        "E7 return phases", len(points), "points,", tested, "tests, correction rank 7"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for rank in (6, 7):
        cartan, orbit_weights = orbit(rank)
        germ(rank, cartan, orbit_weights)
        if rank == 7:
            e7_returns(cartan, orbit_weights)
