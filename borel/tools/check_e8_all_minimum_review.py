"""Independent E8 degree gap. Pure Python with SymPy, no Sage required."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial

from sympy import Matrix, Rational, Symbol, diff, eye, expand, gcd, ones


def cartan(n):
    C = 2 * eye(n)
    for i, j in ((1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)):
        if max(i, j) <= n:
            C[i - 1, j - 1] = C[j - 1, i - 1] = -1
    return C


costs = (5, 10, 15, 12, 9, 6, 3)


def chain(d):
    """Angular lower bound for every lift of a capped A7 label."""
    D = max(d)
    for row in (d, d[::-1]):
        for i, p in enumerate(row):
            if not p:
                continue
            k = 1
            while i + k < 7 and not row[i + k]:
                k += 1
            D = max(D, 1 + (2**k - 1) * (p - 1))
            if row[i : i + 2] == (1, 1):
                D = max(D, 3)
            if row[i : i + 2] in [(2, 1), (3, 1)]:
                D = max(D, 7)
            if row[i : i + 3] == (1, 1, 0):
                D = max(D, 5)
            if row[i : i + 6] == (1, 1, 0, 0, 0, 0):
                D = max(D, 8)
            if i > 0 and not row[i - 1] and p == 1 and k >= 2:
                D = max(D, 4 if k == 2 else 11)
    if d == (1, 0, 0, 0, 0, 0, 1):
        D = max(D, 9)
    return D


def sweep():
    low = None
    for d in product(range(5), repeat=7):
        if not any(d) or (sum(d) == 1 and (d[0] or d[-1])):
            continue
        H = sum(x * y for x, y in zip(costs, d))
        if H * max(d) > 66:
            continue
        val = H * chain(d)
        assert val >= 66, (d, H, val)
        if low is None or val <= low[0]:
            low = val, d
    assert low == (66, (0, 0, 0, 0, 0, 1, 0))
    print("A7 bound for all capped patterns", low)


def schur(m, p):
    """At (x,1,...,1), differentiate h_{p+1}h_1-h_{p+2} from monomials."""
    x = Symbol("x")

    def complete(j):
        from itertools import combinations_with_replacement

        A = B = 0
        for u in combinations_with_replacement(range(m), j):
            a = x ** u.count(0)
            A += a
            B += a * (u.count(1) - u.count(2)) ** 2
        return A, B

    a, b = complete(p + 1)
    c, e = complete(p + 2)
    f = a * (x + m - 1) - c
    u = b * (x + m - 1) + 2 * a - e
    R = expand(m * x * diff(f, x) - (p + 2) * f)
    g = gcd(R, (x - 1) * x * f * u * diff(R, x))
    assert gcd(R, diff(R, x)).as_poly(x).degree() == 0
    count = R.as_poly(x).degree() - g.as_poly(x).degree()
    checks = {
        (3, 2): 5 * x**2 + 9 * x + 6,
        (3, 3): 7 * x**2 + 8 * x + 10,
        (4, 1): 5 * x + 8,
        (7, 1): 11 * x + 35,
    }
    assert (R.as_poly(x) // g.as_poly(x)).monic() == checks[m, p].as_poly(x).monic()
    assert count == (2 if m == 3 else 1)
    return 1 + m * count


def chains():
    for m, p in [(3, 2), (3, 3), (4, 1), (7, 1)]:
        print("A chain", m - 1, "p", p, "angular", schur(m, p))
    for a, b, s in [(2, 2, -1), (3, 2, -2)]:
        m = a + b
        t = Matrix([1] * a + [s] * b)
        G = Matrix([u * (sum(t) - u) for u in t])
        assert G == G[0] * ones(m, 1) and G[0]
        Q = G[0] * eye(m) + t * t.T - Matrix.diag(*(u * u for u in t))
        A = eye(m)[:, : m - 1] - eye(m)[:, m - 1] * ones(1, m - 1)
        assert (A.T * Q * A).det()
    # A7 adjoint at a single negative vector letter.
    t = Matrix([-1] + [1] * 7)
    Q = sum(t) * Matrix.diag(*t) - t * t.T
    assert (
        sum(t) ** 2 - 1 == 35 and Q.rank() == 7 and Q * ones(8, 1) == Matrix.zeros(8, 1)
    )


C = cartan(7)
A = tuple(tuple(map(int, C.row(i))) for i in range(7))
inv = C.inv()


def shifted(v, j, m):
    return tuple(z - m * u for z, u in zip(v, A[j]))


def orbit(v):
    queue = [v]
    seen = {v}
    for u in queue:
        for j, z in enumerate(u):
            if z:
                w = shifted(u, j, z)
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
    return seen


def fundamental(i):
    return tuple(int(i == j + 1) for j in range(7))


@lru_cache(None)
def weights(i):
    """Demazure along a reduced expression of w0."""
    f = Counter({fundamental(i): 1})
    v = (1,) * 7
    length = 0
    while max(v) > 0:
        j = v.index(max(v))
        v = shifted(v, j, v[j])
        g = Counter()
        for u, count in f.items():
            m = u[j]
            for k in range(m + 1) if m >= 0 else range(m + 1, 0):
                g[shifted(u, j, k)] += count if m >= 0 else -count
        f = Counter({u: n for u, n in g.items() if n})
        length += 1
    assert length == 63 and v == (-1,) * 7
    expected = Counter(orbit(fundamental(i)))
    if i == 1:
        expected[(0,) * 7] = 7
    else:
        expected.update({u: 6 for u in orbit(fundamental(7))})
    assert f == expected and sum(f.values()) == {1: 133, 2: 912}[i]
    return f


def witness(i, j, z0, expected):
    """Compute stationary coefficients and Hessian at t+t^-1=z0."""
    f = weights(i)
    row = inv.row(j - 1)
    z = Symbol("z")
    g = Counter()
    mkeys = [k for k in range(1, 8) if k != j]
    Q = {k: Counter() for k in mkeys}
    first = [Counter() for _ in range(7)]
    second = [[Counter() for _ in range(7)] for _ in range(7)]
    for u, n in f.items():
        b = sum(u0 * t for u0, t in zip(u, row))
        assert b.is_Integer
        g[int(b)] += n
        for k in range(7):
            first[k][int(b)] += n * u[k]
            for m in range(7):
                second[k][m][int(b)] += n * u[k] * u[m]
        for k in mkeys:
            Q[k][int(b)] += n * u[k - 1] ** 2
    t = [2, z]
    for _ in range(2, max(g) + 1):
        t.append(expand(z * t[-1] - t[-2]))

    def poly(data):
        assert all(data[-k] == v for k, v in data.items())
        return expand(data[0] + sum(data[k] * t[k] for k in range(1, len(t))))

    # Direct first moments vanish and the full seven-dimensional Hessian is invertible.
    U = [0, 1]
    for _ in range(2, max(g) + 1):
        U.append(z0 * U[-1] - U[-2])
    for A0 in first:
        assert all(A0[-k] == -v for k, v in A0.items())
        assert sum(A0[k] * U[k] for k in range(1, len(U))) == 0
    assert Matrix(7, 7, lambda k, m: poly(second[k][m]).subs({z: z0})).det() != 0
    F = poly(g)
    assert diff(F, z).subs({z: z0}) == 0 and z0 < -2
    H0 = (z0**2 - 4) * diff(F, z, 2).subs({z: z0})
    H = tuple(poly(Q[k]).subs({z: z0}) / 2 for k in mkeys)
    root_count = len(orbit(fundamental(j)))
    data = (F.subs({z: z0}), H0, H, root_count)
    print("E7", i, j, z0, F, data)
    assert data == expected and all(H) and H0 and data[0]
    return root_count


def angular():
    P = witness(1, 3, -4, (25, -216, (-108,) + (36,) * 5, 2016))
    Q = witness(
        1,
        2,
        Rational(-5, 2),
        (Rational(-35, 4), Rational(63, 2), (Rational(-27, 4),) * 6, 576),
    )
    U = witness(2, 3, -3, (-38, 480, (-400,) + (-25,) * 5, 2016))
    return P + Q, U


def bounds():
    n1, n2 = angular()
    W = 696729600
    O1 = W // (2**6 * factorial(7))
    O2 = W // factorial(8)
    O3 = W // (2 * factorial(7))
    O5 = W // (factorial(5) * factorial(4))
    O8 = W // 2903040
    assert (O1, O2, O3, O5, O8) == (2160, 17280, 69120, 241920, 240)
    B = cartan(8).inv()
    assert B.det() == 1 and tuple(v for j, v in enumerate(B.row(1)) if j != 1) == costs
    assert B[0, 7] == 2 and B[1, 7] == 3 and B[0, 1] == 5
    signs = {tuple([1]) + v for v in product([-1, 1], repeat=6)}
    assert len(signs) == 64 and all(sum(t) for t in signs)
    assert O1 * 2 * len(signs) + O2 * 3 == 328320
    target = 66 * O2
    low = {
        "omega1": B[7, 0] * O8 * n1,
        "omega2": B[7, 1] * O8 * n2,
        "d omega2": 2 * B[0, 1] * O1 * 64,
        "12": (B[2, 0] + B[2, 1]) * O3,
        "28": (B[4, 1] + B[4, 7]) * O5,
    }
    print("Outside A7", low)
    assert min(low.values()) >= target == 1140480


if __name__ == "__main__":
    chains()
    bounds()
    sweep()
    print("PASS E8 irreducible minimum 328320, next degree at least 1140480.")
