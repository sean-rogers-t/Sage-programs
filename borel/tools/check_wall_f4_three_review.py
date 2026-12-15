"""Independent mirror and crossing tests with Sage, using different points."""
from random import Random
from sage.all import (
    GF,
    PolynomialRing,
    PowerSeriesRing,
    identity_matrix,
    vector,
    matrix,
    block_matrix,
    prod,
    gcd,
)

from check_wall_f4_phase_review import root, jet, act, A

K = GF(269)
all_roots = list(root.positive_roots())
eye = identity_matrix(K, 4)


def full(i, j, k, b):
    # Stack actual differences, quotient by the common radial line.
    y = vector(K, [5, 2, 3, 7])
    p = []
    for w in [[], [i], [j], [k]]:
        B = [vector(K, act(v, w)) for v in all_roots if v[i] or v[j] or v[k]]
        H = jet(B, y)[2]
        T = matrix(
            K,
            [
                act(
                    sum(
                        root.simple_roots()[l] * int(A.inverse()[l - 1, r - 1])
                        for l in range(1, 5)
                    ),
                    w,
                )
                for r in [i, j, k]
            ],
        ).transpose()
        p.append(H.solve_right(T))
    L = matrix(K, [v - y * (v[0] / y[0]) for v in eye.rows()]).transpose()
    assert matrix(K, [r for v in p[1:] for r in (L * (v - p[0])).rows()]).rank() == 3
    if b not in (2, 3):
        return
    # Direct determinant after varying the three linear forms.
    R = PolynomialRing(K, names="x,z,t")
    v = sum(x * eye[a - 1].change_ring(R) for x, a in zip(R.gens(), [b, i, k]))
    D = v * y
    B = [vector(K, act(r, [])) for r in all_roots]
    _, g, H = jet(B, y)
    M = v.column() * g.row() + g.column() * v.row() + D * H
    Q, rem = M.det().quo_rem(D**2)
    assert not rem and Q.total_degree() == 2 and Q(0, 0, 1)
    assert (
        matrix(
            K, [[Q.derivative(x).derivative(z) for x in R.gens()] for z in R.gens()]
        ).rank()
        == 3
    )


def minors(H, l, e):
    # Bordered moments avoid differentiating inverses.
    F = H.base_ring()
    M = block_matrix([[H, l.column()], [l.row(), matrix(F, 1, 1)]])
    w = vector(F, list(e) + [0])
    N = block_matrix([[M, w.column()], [w.row(), matrix(F, 1, 1)]])
    return M.det(), N.det()


def crossing(B, e, h, k, seed):
    rng = Random(seed)
    found = {}
    d = PowerSeriesRing(K, "d", default_prec=2).gen()
    for trial in range(15000):
        y = vector(K, [rng.randrange(1, K.order()) for _ in range(3)])
        try:
            _, g, H = jet(B, y)
        except ZeroDivisionError:
            continue
        if not H.det():
            continue
        l = g - e / (e * y)
        for j, v in enumerate(minors(H, l, e)):
            if j in found or v:
                continue
            if not j and not e * H.solve_right(l):
                continue
            if j and (not l * H.solve_right(l) or not k * l):
                continue
            t = y + d * (e + 3 * h + 7 * k)
            W = [b.change_ring(t.base_ring()) for b in B]
            _, g0, H0 = jet(W, t)
            l0 = g0 - e.change_ring(t.base_ring()) / (e * t)
            if minors(H0, l0, e)[j][1]:
                found[j] = list(y)
        if len(found) == 2:
            return found
    raise AssertionError(found)


def reduced(B, e, h, seed):
    rng = Random(seed)
    R = PolynomialRing(K, "z")
    z = R.gen()
    d = PolynomialRing(K, "d").gen()
    P = e - z * h
    cuts = []
    good = False
    for trial in range(300):
        y = vector(K, [rng.randrange(1, K.order()) for _ in range(3)])
        try:
            _, g, H = jet(B, y)
        except ZeroDivisionError:
            continue
        D = P * y
        if not H.det() or D.degree() != 1:
            continue
        F = -D * g - P
        M = block_matrix(
            [
                [matrix(R, [[2 * D]]), F.row()],
                [F.column(), D * H + P.column() * g.row() + g.column() * P.row()],
            ]
        )
        C, rem = M.det().quo_rem(D**2)
        assert not rem
        if C.degree() != 2 or not C[0] or not C.is_squarefree() or C.gcd(D).degree():
            continue
        cuts.append(C)
        for u, _ in C.roots():
            N = matrix(K, 4, 4, [f(u) for f in M.list()]).right_kernel()
            assert N.dimension() == 1
            n = N.basis()[0]
            assert not n[0]
            v = e - u * h
            # Cubic variation of linear numerator divided by all mirror roots.
            a = prod(r * y + d * (r * n[1:]) for r in B)
            if ((v * y + d * (v * n[1:])) * a.inverse_mod(d**4) % d**4)[3]:
                good = True
        if good and not gcd(cuts).degree():
            return
    raise AssertionError(cuts)


def check(i, j, b):
    k = 10 - i - j - b
    full(i, j, k, b)

    def cut(v):
        return vector(K, [n for a, n in enumerate(v, 1) if a != b])

    e = cut(eye[i - 1])
    h = e - A[j - 1, i - 1] * cut(eye[j - 1])
    B = [v for r in all_roots if (v := cut(act(r, [])))]
    assert len(B) == 23
    reduced(B, e, h, 80 + b)
    print((i, j, b), crossing(B, e, h, cut(eye[k - 1]), 330 + b), flush=True)


if __name__ == "__main__":
    for triple in [(3, 2, 4), (2, 3, 1), (2, 1, 3), (3, 4, 2)]:
        check(*triple)
