"""Three E7 angular lower bounds for the E8 degree gap. Python and SymPy."""
from collections import Counter
from functools import lru_cache

from sympy import Matrix, Symbol, diff, eye, expand, gcd, Poly


def cartan(n):
    C = 2 * eye(n)
    for i, j in ((1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)):
        if max(i, j) <= n:
            C[i - 1, j - 1] = C[j - 1, i - 1] = -1
    return C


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
def weights(v0):
    """Demazure along a reduced expression of w0."""
    f = Counter({v0: 1})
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
    return f


def cases():
    z = Symbol("z")
    L = [(0, 1), (1, 1), (0, 2)]
    assert len(orbit(fundamental(4))) == 10080
    for a, m, k in zip(L, (912, 86184, 253935), (3, 6, 8)):
        f = weights(a + (0,) * 5)
        assert sum(f.values()) == m
        for j in (4,):
            col = list(map(int, inv.row(j - 1)))
            assert col == list(inv.row(j - 1))
            C = Counter()
            Q = [Counter() for _ in range(3)]
            for y, w in f.items():
                u = sum(x * i for x, i in zip(y, col))
                C[u] += w
                for i, r in enumerate((0, 1, 4)):
                    Q[i][u] += y[r] ** 2 * w
            pol = [2, z]
            for l in range(2, max(C) + 1):
                pol.append(expand(z * pol[-1] - pol[-2]))

            def p(c):
                return expand(c[0] + sum(c[i] * pol[i] for i in range(1, max(C) + 1)))

            g = p(C)
            H = [p(q) for q in Q]
            q = Poly(diff(g, z), z).exquo(
                Poly(12 * z * (z + 1) ** (1 if k == 3 else 2), z)
            )
            assert q.degree() == k and q.is_irreducible
            bad = Poly((z * z - 4) * g * H[0] * H[1] * H[2] * diff(g, z, 2), z)
            assert q.gcd(bad).degree() == 0
            # Algebraic integers must have monic integral minimal polynomials.
            if k == 3:
                assert q.discriminant() < 0
            else:
                assert q.primitive()[1].LC() > 1
            print("E7", a, q.as_expr(), "angular lower", k * 10080)


if __name__ == "__main__":
    cases()
