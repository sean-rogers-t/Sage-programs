"""E7 flat-face tests. Compute Schur jets and the multiplication operator independently."""

from itertools import product
import sympy as sp


def schur(lam, x):
    h = [sp.Integer(1)]
    for _ in range(max(lam) + len(lam) - 1):
        h.append(sp.Integer(0))
    for v in x:
        for j in range(1, len(h)):
            h[j] += v * h[j - 1]
    return (
        sp.Matrix(
            len(lam), len(lam), lambda i, j: h[lam[i] + j - i] if lam[i] + j >= i else 0
        )
        .det(method="berkowitz")
        .expand()
    )


def check(n, k, d):
    g = n - k - 1
    l = n - 1 + d
    b = list(range(g + 1)) + list(range(g + d + 1, l + 1))
    x = sp.symbols("x:" + str(n))
    F = schur([d] * k, x)
    Z = schur([d] * k + [1], x)
    D = [f * F.diff(f) for f in x]
    D2 = [[f * q.diff(f) for f in x] for q in D]
    Z1 = [f * Z.diff(f) for f in x]
    T = sp.diag(*b)
    for p in (
        list(range(1, n + 1)),
        [1] * n,
        [1] * (n - 1) + [3],
        [1, 1] + [2] * (n - 2),
    ):
        # Work in the standard basis first.
        t = sp.Symbol("t")
        P = sp.Poly(sp.prod(t - i for i in p), t)
        R = sp.zeros(n)
        for j in range(n - 1):
            R[j + 1, j] = 1
        for j in range(n):
            R[j, n - 1] = -P.nth(j)
        W = sp.Matrix.hstack(*[(R**j).col(0) for j in b])
        M = W.inv() * R * W
        C = M - T * M + M * T
        assert all(C.col(j) == sp.zeros(n, 1) for j in range(n) if j not in (g, n - 1))

        def ev(f):
            return f.xreplace(dict(zip(x, p)))

        h = ev(F)
        z = ev(Z)
        assert h == W.det() and M[g, g] == z / h
        tau = [ev(a) / h for a in D]
        H = sp.Matrix(n, n, lambda i, j: ev(D2[i][j]) / h - tau[i] * tau[j])
        for a in range(n):
            assert (M**a * C)[g, g] == sum(
                p[i] ** a * (ev(Z1[i]) / h - tau[i] * z / h) for i in range(n)
            )
            for m in (0, 1, 2):
                defect = (M**a * C * M**m * C).trace() - (M ** (a + 1)).trace() * (
                    M ** (m + 1)
                ).trace()
                assert defect == sum(
                    p[i] ** a * p[j] ** m * (p[i] - p[j]) ** 2 * H[i, j]
                    for i, j in product(range(n), repeat=2)
                )
        # Independently test the contracted Lie identity including coincident letter corrections.
        for i in range(n):
            s = H[i, i] + tau[i] ** 2
            for j in range(n):
                if j == i:
                    continue
                s += (
                    p[i] * (tau[i] - tau[j]) / (p[i] - p[j])
                    if p[i] != p[j]
                    else H[i, i] - H[i, j]
                )
            assert s == (d + n - k) * tau[i]
    print(
        n,
        k,
        d,
        "Jacobi-Trudi vs companion multiplication, mixed and coincident moment identities",
    )


for args in ((3, 1, 3), (4, 2, 2), (4, 2, 3), (5, 2, 3), (5, 3, 2)):
    check(*args)
