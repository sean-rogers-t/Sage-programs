"""Independent traces, differential identities and D7 singular controls.

Run sage -python tools/check_e8_all_d7_zeros.py.
"""
from sage.all import QQ, matrix, prod, PolynomialRing, QuadraticField


def symmetric(x, m, traces=True):
    """Symmetric powers with traces removed directly in vector traces."""
    R = x[0].parent()
    f = [R(i == 0) - R(i == 2 and traces) for i in range(m + 1)]
    for t in x:
        f[1] += t * f[0]
        for j in range(2, m + 1):
            f[j] += t * f[j - 1] - f[j - 2]
    return f


def chebyshev(X, N):
    a, b = X.parent()(2), X
    for i in range(1, N):
        a, b = b, X * b - a
    return b


def identity(n, m):
    R = PolynomialRing(QQ, n, "x")
    x = R.gens()
    Z = PolynomialRing(R, "Z")
    t = Z.gen()
    B = prod(t - u for u in x)
    N = m + n - 1
    T = chebyshev(t, N)
    Q, r = T.quo_rem(B)
    F = symmetric(x, m)
    f = F[m]
    assert f == r[n - 1]

    def L(g):
        return (
            (t * t - 4) * g.derivative().derivative() + t * g.derivative() - N * N * g
        )

    assert L(T) == 0
    assert L(r) == -L(Q * B)
    trace = R(0)
    # Direct derivatives of f, independent of the quotient.
    grad = [f.derivative(u) for u in x]
    H = [[w.derivative(u) for w in grad] for u in x]
    for i, u in enumerate(x):
        # Test one diagonal and mixed entry via permutation symmetry.
        if i == 0:
            assert grad[i] == Q(u)
            assert H[i][i] == 2 * Q.derivative()(u)
        trace += (u**2 - 4) * H[i][i] + u * grad[i]
        for j in range(i):
            v = x[j]
            assert (u - v) * H[i][j] == grad[i] - grad[j]
            trace += 2 * ((u + v) * grad[j] + (u * u - 4) * H[i][j])
    assert trace == m * (m + 2 * n - 2) * f
    h = symmetric(x, m, traces=False)
    h2 = h[m - 2] if m >= 2 else R(0)
    assert sum(grad) == N * h[m - 1]
    weighted = sum(u * g for u, g in zip(x, grad))
    assert weighted == m * f + 2 * N * h2
    rows = sum((u * u - 4) * sum(w) for u, w in zip(x, H))
    assert rows + (n - 1) * weighted + sum(x) * sum(grad) == trace
    g = grad[0]
    u = x[0]
    a = h[m - 1].derivative(u)
    assert sum(H[0]) == N * a
    assert 2 * F[m - 1].derivative(u) == (4 - u * u) * a + u * (g - h[m - 1]) - 2 * h2
    if m >= 2:
        assert g + F[m - 2].derivative(u) == u * F[m - 1].derivative(u) + F[m - 1]


def singular(n, m, x, rank):
    R = PolynomialRing(QQ, n, "x")
    y = R.gens()
    f = symmetric(y, m)[m]
    assert f(*x) == 0
    g = [f.derivative(t)(*x) for t in y]
    assert all((t * t - 4) * v == 0 for t, v in zip(x, g))

    # Congruently divide the free rows and columns by t_i-1/t_i.
    def entry(i, j):
        if x[i] ** 2 == 4 or x[j] ** 2 == 4:
            return x[i] * g[i] if i == j else 0
        return f.derivative(y[i]).derivative(y[j])(*x)

    K = x[0].parent()
    H = matrix(K, n, n, entry)
    assert H.rank() == rank and sum(bool(v) for v in H.rows()) == rank
    print("D", n, "label", m, "rank", rank)


def main():
    for n in (4, 6, 7):
        for m in range(1, 9):
            identity(n, m)
    print("Polynomial identities passed.")
    a = QuadraticField(5, "a").gen()
    c = QuadraticField(3, "c").gen()
    b = (1 + a) / 2
    singular(7, 2, list(map(QQ, [2, 2, -2, -2, 0, 0, 0])), 7)
    singular(7, 4, [b] * 3 + [1 - b] * 3 + [-2], 6)
    singular(7, 6, [c, -c, 2, -2, 1, -1, 0], 7)
    singular(6, 1, list(map(QQ, [2, 2, 2, -2, -2, -2])), 6)
    singular(6, 4, [c, c, -c, -c, 0, 0], 6)


if __name__ == "__main__":
    main()
