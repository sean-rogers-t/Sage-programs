"""Independent exact replay of the two-node F4 finite obstruction.

Run with sage -python -B. Use Freudenthal on the two proper Levi
subsystems, different primes and lines, and gcd counts of all factors
of each degree by finite-field Frobenius.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from sage.all import GF, ZZ, QQ, PolynomialRing, matrix, vector, identity_matrix

cartan = matrix(ZZ, [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]])
length = [2, 2, 1, 1]


@lru_cache(None)
def weights(labels, start):
    n = len(labels)
    C = cartan[start : start + n, start : start + n]
    q = length[start : start + n]
    shifted = [a + 1 for a in labels]
    roots = {tuple(int(i == j) for i in range(n)) for j in range(n)}
    todo = list(roots)
    while todo:
        z = todo.pop()
        for i, k in enumerate(C * vector(z)):
            w = z[:i] + (z[i] - int(k),) + z[i + 1 :]
            if min(w) >= 0 and w not in roots:
                roots.add(w)
                todo.append(w)
    assert len(roots) == {3: 9, 4: 24}[n]

    def dot(a, b):
        return sum(a[i] * q[i] * b[i] for i in range(n))

    @lru_cache(None)
    def pair(lam, x):
        return [
            int(lam[i]) - sum(int(C[i, j]) * x[j] for j in range(n)) for i in range(n)
        ]

    # Key is the simple-root deficit.
    out = {(0,) * n: 1}
    row = set(out)
    while row:
        new = {x[:i] + (x[i] + 1,) + x[i + 1 :] for x in row for i in range(n)}
        row = set()
        for x in new:
            nu = pair(tuple(shifted), x)
            den = dot(x, shifted) + dot(x, nu)
            if den <= 0:
                continue
            num = 0
            for a in roots:
                for k in range(1, min(i // j for i, j in zip(x, a) if j) + 1):
                    y = tuple(i - k * j for i, j in zip(x, a))
                    if y in out:
                        num += 2 * dot(a, pair(labels, y)) * out[y]
            assert num >= 0 and num % den == 0
            if num:
                out[x] = num // den
                row.add(x)
    dim = 1
    for a in roots:
        dim *= ZZ(dot(a, shifted)) / dot(a, [1] * n)
    assert sum(out.values()) == dim
    return out


def degrees(f):
    # Process all irreducibles of degree j at once, removing
    # multiplicities by repeated gcd at that same j.
    t = f.parent().gen()
    p = f.base_ring().characteristic()
    result = 1
    h = t
    j = 0
    while f.degree() > 0:
        j += 1
        if 2 * j > f.degree():
            n = int(f.degree())
            result |= result << n
            break
        h = pow(h, p, f)
        while f.degree() > 0:
            g = f.gcd(h - t)
            if not g.degree():
                break
            assert g.degree() % j == 0
            for _ in range(int(g.degree()) // j):
                result |= result << j
            f = f // g
    return result


def divisibility(labels, start, p, c, full=False):
    n = 4 if full else 3
    F = GF(p)
    R = PolynomialRing(F, "t")
    z = [F(x) for x in c]
    # Use the actual Levi weight labels for the bordered moment.
    C = cartan[start : start + n, start : start + n]
    assert C.det() % p
    top = vector(labels[start : start + n])
    layers = {}
    for x, m in weights(tuple(top), start).items():
        v = vector(F, ([] if full else [1]) + list(top - C * vector(x)))
        a = m
        for j in range(n):
            a *= z[j] ** x[j]
        h = sum(x)
        if h not in layers:
            layers[h] = matrix(F, 4, 4)
        layers[h] += a * v.column() * v.row()
    M = matrix(R, 4, 4, lambda i, j: R({k: B[i, j] for k, B in layers.items()}))
    f = M.det()
    assert f
    bits = degrees(f.shift(-int(f.valuation())))

    def allowed(v):
        h = 2 * sum(C.inverse() * vector(v[start : start + n]))
        return (bits >> int(h)) & 1

    return allowed


def main():
    seen = []
    for d, e in product(range(1, 5), range(1, 7)):
        choices = {
            (i, j)
            for i in range(3 + int(d == 1))
            for j in range(5 + e)
            if min(3 * (i - d) + 2 * (j - e), 4 * (i - d) + 3 * (j - e)) > 0
        }
        assert choices
        for p, c in [
            (211, [3, 16, 7]),
            (223, [1, 9, 17]),
            (227, [13, 17, 2]),
            (229, [11, 53, 25]),
            (233, [21, 15, 4]),
            (239, [4, 3, 9]),
        ]:
            for start in [1, 0]:
                if not choices:
                    break
                test = divisibility([0, d, e, 0], start, p, c)
                choices = {v for v in choices if test([0, *v, 0])}
            if not choices:
                break
        assert not choices, (d, e, choices)
        seen.append(p)
    assert len(seen) == 24
    print("Freudenthal/Frobenius exclusions passed in all 24 cases", Counter(seen))


def cosets():
    # Express w(lambda+rho) by its three columns at (d,e)=(1,1)
    # and along the two increments. Transport the sign simultaneously.
    I = identity_matrix(ZZ, 4)
    S = [I - cartan.column(i).column() * I.row(i).row() for i in range(4)]
    X = matrix(ZZ, [[1, 0, 0], [2, 1, 0], [2, 0, 1], [1, 0, 0]])

    def key(M):
        return tuple(M.list())

    root = key(I)
    signs = {root: 1}
    todo = [I]
    shifts = []
    while todo:
        w = todo.pop()
        sg = signs[key(w)]
        shifts.append((w * X, sg))
        for s in S:
            v = s * w
            k = key(v)
            if k in signs:
                assert signs[k] == -sg
            else:
                signs[k] = -sg
                todo.append(v)
    assert len(shifts) == 1152
    for i in [1, 2]:
        retained = [j for j in range(4) if j != i]
        first = S[i] * X
        second = S[i] * S[3 if i == 2 else 0] * X
        found = []
        for Y, sg in shifts:
            if any(Y[j, 0] <= 0 for j in retained):
                continue
            assert all(Y[j, k] >= 0 for j in retained for k in [1, 2])
            v = cartan.inverse().row(i) * (X - Y)
            if Y != X:
                assert v[i] >= 1 and v[3 - i] >= 0
            if v[0] <= 3:
                found.append((key(Y), sg))
        assert set(found) == {(key(X), 1), (key(first), -1), (key(second), 1)}
        # Direct root count on the pure y axis, x still free.
        positive = set()
        todo = [tuple(r) for r in I.rows()]
        while todo:
            a = todo.pop()
            if a in positive:
                continue
            positive.add(a)
            for j in range(4):
                b = list(a)
                b[j] -= cartan.row(j) * vector(a)
                if min(b) >= 0:
                    todo.append(tuple(b))
        assert len(positive) == 24
        low = {
            (a[3 - i], a[i])
            for a in positive
            if not a[0] and not a[3] and 0 < a[i] <= 2
        }
        assert low == ({(0, 1), (1, 1), (1, 2)} if i == 2 else {(0, 1), (1, 1), (2, 1)})
    print("All F4 shifted left cosets and root layers passed")


def pole():
    # At y=1,z=-1 compute Euler derivatives from a bivariate jet,
    # using that N+1 is even. The derivative in z of the leading
    # contraction is the continuation across the denominator y+z.
    R = PolynomialRing(QQ, names=("N", "a", "L", "C", "Cp", "g", "h", "u", "v"))
    N, a, L, C, Cp, g, h, u, v = R.gens()
    y, z = 1 + u, v - 1

    def series(n, t):
        return 1 + n * t + n * (n - 1) * t**2 / 2 + n * (n - 1) * (n - 2) * t**3 / 6

    inv = sum(((v - u) / 2) ** k for k in range(4)) / 2
    H = (series(N + 1, u) - series(N + 1, -v)) * inv
    K = (series(N, u) + series(N, -v)) * inv
    D = lambda f: y * f.derivative(u) - z * f.derivative(v)
    E = lambda f: y * f.derivative(u) + z * f.derivative(v)
    ev = lambda f: f.subs({u: 0, v: 0})
    assert ev(D(D(H))) == 0
    q = ev(D(D(H)).derivative(v))
    assert q == (N + 1) * ((N + 1) ** 2 - 3) / 2
    # First correction to (a,-a) on the line is (L,L).
    num = ev(2 * a * L * C * E(D(H)) - a * a * Cp * D(D(y * z * K)))
    den = ev(
        2 * a * L * E(D(L * (y + z))) + a * a * D(D(g * (y * y + z * z) + h * y * z))
    )
    assert num == 2 * a * L * C * N * (N + 1) + a * a * Cp * (N * N - 1)
    assert den == 8 * a * a * g + 4 * a * L * L
    assert L * num - C * q * den == a**2 * (
        N * N - 1
    ) * L * Cp - 4 * a**2 * g * C * (N + 1) * (
        (N + 1) ** 2 - 3
    ) - 2 * a * L**2 * C * (
        N + 2
    ) * (
        N * N - 1
    )
    print("All odd N pole identities passed")


if __name__ == "__main__":
    cosets()
    pole()
    main()
