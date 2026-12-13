"""Full 4x4 determinant on each moved root and the obstructing direction."""

from itertools import permutations

from sage.all import CartanMatrix, CyclotomicField, PolynomialRing, QQ, prod, vector
from audit_regular_ade import low_rows


def det(M):
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))
        * prod(M[i][a] for i, a in enumerate(p))
        for p in permutations(range(len(M)))
    )


def check(labels, center, order):
    i, j, k, l = (1, 0, 2, 3) if center == 2 else (2, 3, 1, 0)
    q = labels[k]
    height = CartanMatrix("F4").inverse() * vector(QQ, [t - 1 for t in labels])
    N = 20
    K = CyclotomicField(order)
    zeta = K.gen()
    YY = PolynomialRing(K, "Y")
    Y = YY.gen()
    B = YY.quotient(Y**N, "y")
    y = B.gen()
    DD = PolynomialRing(B, "D")
    D = DD.gen()
    R = DD.quotient(D ** (q + 1), "d")
    d = R.gen()

    def rows(labels):
        ans = []
        for a, t, sign in low_rows("F4", labels, i, N + q):
            b = list(a)
            b[i] = t
            if b[j] < N and b[k] + b[l] <= q:
                ans.append((b, sign))
        return ans

    num = rows(labels)
    den = rows([1] * 4)
    H = PolynomialRing(K, ["X", "Y"])
    X, V = H.gens()

    def face(rows):
        return sum(s * X ** b[i] * V ** b[j] for b, s in rows if not b[k] + b[l])

    g = face(num) // face(den)
    dx = lambda f: X * f.derivative(X)
    dy = lambda f: V * f.derivative(V)
    h = (
        det(
            [
                [g, dx(g), dy(g)],
                [dx(g), dx(dx(g)), dx(dy(g))],
                [dy(g), dx(dy(g)), dy(dy(g))],
            ]
        )
        // V
    )

    def solve(f):
        x = B(zeta)
        for _ in range(6):
            x -= f(x, y) / f.derivative(X)(x, y)
        assert not f(x, y)
        return x

    def actual(x, U):
        # All four derivatives in the original basis, without Schur elimination.
        def moments(rows, shift):
            terms = [
                (
                    s * x ** b[i] * R(y ** b[j]) * d ** b[k] * (d * R(U)) ** b[l],
                    [b[t] - shift[t] for t in range(4)],
                )
                for b, s in rows
            ]
            return lambda *idx: sum(v * prod(b[t] for t in idx) for v, b in terms)

        a = moments(num, height)
        b = moments(den, [0] * 4)
        # Invert a unit in the two truncated directions.
        inv = R(1 / b().lift()[0].lift()[0])
        for _ in range((N + q).bit_length() + 1):
            inv *= 2 - b() * inv
        assert inv * b() == 1
        f = inv * a()
        F = [inv * (a(t) - f * b(t)) for t in range(4)]
        M = [
            [
                inv * (a(t, r) - F[t] * b(r) - F[r] * b(t) - f * b(t, r))
                for t in range(4)
            ]
            for r in range(4)
        ]
        return det(M).lift()

    for name, root, power in [("g", solve(g), q), ("K", solve(h), 2)]:
        L = 1 + root + root * y
        if center == 3:
            L += root**2 * (1 + y + y**2)
        bad = -((height[l] / height[k]) ** 2) * L
        x = R(root)
        J = actual(x, bad)
        assert all(not J[t] for t in range(power)) and J[power]
        # Replace x by x+d to differentiate the linear coefficient along x.
        assert actual(x + d, bad)[2] == J[2]
        okay = bad + 1
        T = actual(x, okay)
        assert all(not T[t] for t in range(power))
        assert actual(x + d, okay)[2] != T[2]
        print(
            labels,
            center,
            name,
            "obstruction at d^%d y^%d" % (power, J[power].lift().valuation()),
            flush=True,
        )


if __name__ == "__main__":
    check((2, 3, 3, 2), 2, 3)
    check((2, 3, 3, 2), 3, 3)
    check((2, 3, 12, 2), 3, 3)
    check((3, 2, 4, 3), 3, 4)
    check((2, 3, 4, 2), 2, 3)
