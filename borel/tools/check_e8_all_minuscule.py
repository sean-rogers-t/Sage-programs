"""Compare angular E6 pencils on the edge 78 in the E8 calculation."""
from collections import Counter
from math import prod, factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import sympy as sp

A = sp.Matrix(
    [
        [
            2 * int(i == j) - int(str(i) + str(j) in "13 31 34 43 24 42 45 54 56 65")
            for j in range(1, 7)
        ]
        for i in range(1, 7)
    ]
)
G = A.inv()


def pair(x, y):
    return sum(u * v for u, v in zip(x, y))


def orbit(v):
    O = {v}
    queue = [v]
    while queue:
        z = queue.pop()
        for i, a in enumerate(z):
            if a:
                t = tuple(z[j] - a * int(A[i, j]) for j in range(6))
                if t not in O:
                    O.add(t)
                    queue.append(t)
    return sorted(O)


def omega(j):
    return tuple(int(k == j) for k in range(1, 7))


R = [tuple(map(int, G * sp.Matrix(x))) for x in orbit(omega(2))]
R = [x for x in R if min(x) >= 0]
assert len(R) == 36 and max(map(sum, R)) == 11
W = orbit(omega(6))
assert len(W) == 27


@lru_cache(None)
def rows(j):
    out = []
    for u in orbit(omega(j)):
        rs = [v for v in R if not pair(v, u)]
        assert len(rs) == (20 if j == 6 else 15)
        vec = G * sp.Matrix(u) * (3 if j == 6 else 1)
        assert all(x.is_Integer for x in vec)
        out.append(((-1) ** sum(pair(v, u) < 0 for v in R), tuple(map(int, vec)), rs))
    return out


@lru_cache(None)
def numerator(j, n, b):
    # Labels n omega_6 or (n+1)omega_6-alpha_6.
    Y = (1, 1, 1, 1, 1 + b, 1 + n - b)
    C = Counter()
    for sig, v, rs in rows(j):
        C[pair(v, Y)] += sig * prod(pair(r, Y) for r in rs)
    return {k: m for k, m in C.items() if m}


def moments(n, b):
    def jets(N):
        return [
            F(sum(m * (t**k) for t, m in N.items()), factorial(k)) for k in range(22)
        ]

    D = jets(numerator(6, 0, 0))
    V = jets(numerator(6, n, b))
    assert not any(D[:16] + V[:16]) and D[16]
    a = []
    for k in range(6):
        a.append((V[16 + k] - sum(D[16 + k - i] * a[i] for i in range(k))) / D[16])
    assert all((t * factorial(i)).denominator == 1 for i, t in enumerate(a))
    return [int(t * factorial(i)) for i, t in enumerate(a)]


def radial(n, b):
    def jets(N):
        a = []
        for k in range(3):
            q = [sum(m * t**k for t, m in N.items() if t % 4 == i) for i in range(4)]
            a.append((q[0] - q[2], q[1] - q[3]))
        return a

    D = jets(numerator(2, 0, 0))
    V = jets(numerator(2, n, b))
    assert D[0][0] == 0 and D[0][1]
    # The character and second Euler derivative are real, first imaginary.
    assert not any(D[0][::2] + D[1][1:] + D[2][::2] + V[0][::2] + V[1][1:] + V[2][::2])
    a = F(V[0][1], D[0][1])
    h = F(D[1][0] * a - V[1][0], D[0][1])
    p = F(V[2][1] - 2 * h * D[1][0] - a * D[2][1], D[0][1])
    return a, h, p


def block(x):
    rows = sp.Matrix(W)
    a = rows * sp.Matrix(x)
    T = rows.T * sp.diag(*[t**3 for t in a]) * rows
    l = A * sp.Matrix(x)
    u = sp.symbols("u")
    B = (u * A - T).row_join(l)
    return B.col_join(l.T.row_join(sp.Matrix([[0]]))).det(method="domain-ge")


def positive(name, v):
    c = []
    while v:
        c.append(v[0])
        v = [b - a for a, b in zip(v, v[1:])]
    assert c[0] > 0 and min(c) >= 0
    print(name, "degree", max(i for i, a in enumerate(c) if a), "initial", c[0])


def all_labels():
    assert moments(1, 0) == [27, 0, 72, 0, 432, 720]
    assert radial(1, 0) == (15, 12, 0)
    for b in [0, 1]:
        t = [moments(n, b) for n in range(2 + b, 44 + b)]
        for k, c in [(4, 6), (5, 10)]:
            positive(("jet", b, k), [s[k] - c * s[2] for s in t])
        for n0 in range(2 + b, 6 + b):
            positive(
                ("pole", b, n0), [-radial(n, b)[2] for n in range(n0, n0 + 4 * 18, 4)]
            )


def tangent():
    u = sp.symbols("u")
    p = 29
    assert A.det() == 3 and sp.Matrix(W).T * sp.Matrix(W) == 6 * A
    for i, x in enumerate(
        [[-4, -9, 7, -6, 9, 2], [6, -11, 10, 5, -2, -4], [5, 12, 12, -12, -13, 8]]
    ):
        q = sp.Poly(block(x), u, modulus=p)
        if i == 0:
            assert q.degree() == 4 and pair(x, A * sp.Matrix(x)) % p == 0
        elif i == 1:
            assert q.degree() == 5 and q.is_irreducible
        else:
            assert q.eval(14) == 0 and q.diff().eval(14) != 0
        print("border", q)


if __name__ == "__main__":
    all_labels()
    tangent()
    print("PASS E6 exceptional angular block in E8")
