"""Second E6 angular audit from the full signed orbit and a separate prime."""
from collections import defaultdict
from math import comb, factorial
from fractions import Fraction as Q
import sympy as s

E = ((1, 3), (3, 4), (4, 5), (5, 6), (2, 4))
C = s.Matrix(
    6, 6, lambda i, j: 2 * int(i == j) - int((i + 1, j + 1) in E or (j + 1, i + 1) in E)
)
B = tuple([j for j in range(6) if C[i, j] < 0] for i in range(6))


def reflect(x, i):
    return x[:i] + (sum(x[j] for j in B[i]) - x[i],) + x[i + 1 :]


def frame():
    inv = C.inv()
    rho = tuple(map(int, inv * s.ones(6, 1)))
    a = tuple(map(int, 3 * inv[:, 5]))
    b = tuple(map(int, inv[:, 1]))
    S = {rho}
    stack = [(rho, a, b, 1)]
    while stack:
        r, x, y, k = stack.pop()
        yield (sum(r), r[5], r[4] - r[5]), (sum(x), x[5], x[4] - x[5]), (
            sum(y),
            y[5],
            y[4] - y[5],
        ), k
        for i in range(6):
            u = reflect(r, i)
            if u not in S:
                S.add(u)
                stack.append((u, reflect(x, i), reflect(y, i), -k))
    assert len(S) == 51840


def group(M, v, p):
    # Coefficient in the rho direction, before specializing n.
    T = defaultdict(list)
    for row in M:
        T[row[v]].append((row[0], row[-1]))

    def evaluation(n, b):
        return [
            (
                r + n * a + b * c,
                sum(sg * (t + n * f + b * g) ** p for (t, f, g), sg in L),
            )
            for (r, a, c), L in T.items()
        ]

    return evaluation


def test():
    M = list(frame())
    assert len(M) == 51840
    top = group(M, 1, 20)
    root = group(M, 2, 15)

    def A(n, b):
        row = top(n, b)
        return [Q(sum(d * a**j for a, d in row), factorial(j)) for j in range(16, 22)]

    def D(n, b):
        row = root(n, b)
        # log(i)+iu, Taylor coefficients lie in i times the reals.
        return [
            Q(
                sum(d * a**j * (0, 1, 0, -1)[(a + j) % 4] for a, d in row),
                factorial(j),
            )
            for j in range(3)
        ]

    U = A(0, 0)
    V = D(0, 0)

    def quotient(y, x):
        c = []
        for i in range(len(x)):
            c.append((y[i] - sum(c[k] * x[i - k] for k in range(i))) / x[0])
        return c

    assert quotient(A(1, 0), U) == [27, 0, 36, 0, 18, 6]
    assert quotient(D(1, 0), V) == [15, -12, 0]

    def nozero(t):
        # In variable j=0,1,..., prove no nonnegative integral root
        # by the signs of forward differences at zero.
        assert t[0] != 0
        while t:
            assert t[0] >= 0
            t = [v - u for u, v in zip(t, t[1:])]

    for b in (0, 1):
        T = [quotient(A(n, b), U) for n in range(2 + b, 44 + b)]
        nozero([24 * w[4] - 12 * w[2] for w in T])
        nozero([120 * w[5] - 20 * w[2] for w in T])
        for i in range(2 + b, 6 + b):
            nozero([quotient(D(n, b), V)[2] for n in range(i, i + 72, 4)])
    print("PASS full Weyl alternant jets")


def minuscule():
    # Recover w omega6 from the same regular words.
    tr = tuple(map(int, 3 * C.inv()[:, 5]))
    seen = {tr}
    stack = [tr]
    while stack:
        w = stack.pop()
        for i in range(6):
            y = reflect(w, i)
            if y not in seen:
                seen.add(y)
                stack.append(y)
    W = [tuple(map(int, C * s.Matrix(a) / 3)) for a in seen]
    assert len(W) == 27
    return W


def compressed(x, p, W):
    # If q != 0 take the restriction to x perpendicular directly.
    a = C * s.Matrix(x)
    if not sum(k * g for k, g in zip(a, x)) % p:
        return None
    j = next(i for i, t in enumerate(a) if t % p)
    e = s.eye(6)
    B = a[j] * e - e[:, j] * a.T
    B.col_del(j)
    J = B.T * C * B
    S = s.Matrix(W)
    v = [t**3 % p for t in S * s.Matrix(x)]
    M = S * B
    T = M.T * s.diag(*v) * M
    return s.Poly((J.inv_mod(p) * T).charpoly().as_expr(), modulus=p)


def border_review():
    W = minuscule()
    p = 31
    x = [-6, 14, 15, 4, -2, 9]
    assert (s.Matrix(x).T * C * s.Matrix(x))[0] % p == 0
    assert sum(sum(i * j for i, j in zip(x, w)) ** 5 for w in W) % p
    f = compressed([-15, -6, -3, 6, 8, 15], p, W)
    h = compressed([-4, -2, 10, 1, 3, -14], p, W)
    assert f.degree() == 5 and h.eval(13) == 0 and h.diff().eval(13) != 0
    z = s.Poly(f.gens[0], f.gens[0], modulus=p)
    t = z
    for j in range(5):
        t = (t**p) % f
        assert j >= 2 or (t - z).gcd(f).degree() == 0
    assert t == z
    print("PASS second angular border on the orthogonal complement modulo 31")


if __name__ == "__main__":
    test()
    border_review()
