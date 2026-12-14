"""Independent checks for the E7 oriented escape and power-of-rho arguments.

Run python -B tools/check_e7_all_isogenies_parity_review.py.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
import sympy as sp

I = tuple(range(7))
edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
C = sp.Matrix(
    7, 7, lambda i, j: 2 * int(i == j) - int((i, j) in edges or (j, i) in edges)
)
G = C.inv()
N = tuple(frozenset(i for i in I if C[i, j] < 0) for j in I)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def roots():
    # Build positive roots by adjoining a simple root with pairing -1.
    q = [tuple(int(i == j) for i in I) for j in I]
    seen = set(q)
    for x in q:
        for i in I:
            if 2 * x[i] - sum(x[j] for j in N[i]) != -1:
                continue
            y = x[:i] + (x[i] + 1,) + x[i + 1 :]
            if y not in seen:
                q.append(y)
                seen.add(y)
    assert len(q) == 63
    return q


def row_reduction(rows, x):
    # Every root subarrangement has the same rank after reduction modulo five.
    r = list(x)
    for i, v in rows:
        a = r[i] % 5
        if a:
            for j in range(6):
                r[j] = (r[j] - a * v[j]) % 5
    return tuple(z % 5 for z in r)


def append(rows, u):
    r = row_reduction(rows, u)
    if not any(r):
        return None
    k = next(i for i in range(6) if r[i])
    q = pow(r[k], -1, 5)
    return rows + ((k, tuple((x * q) % 5 for x in r)),)


def span(rows):
    B = ()
    for v in rows:
        B = append(B, v) or B
        if len(B) == 6:
            return True
    return False


def chamber(rows):
    """Count bases left by the broken-circuit cancellation."""

    def descend(B, n):
        if len(B) == 6:
            return 1
        result = 0
        for k in range(5 - len(B), n):
            T = append(B, rows[k])
            if T is None:
                continue
            if any(not any(row_reduction(T, row)) for row in rows[:k]):
                continue
            result += descend(T, k)
        return result

    return descend((), len(rows))


def tables(n, R, k):
    data = []
    for u in product(range(n), repeat=3):
        s = [0] * n
        for j, row in enumerate(R):
            d = dot(u, row[k : k + 3]) % n
            s[d] |= 1 << j
        data.append((gcd(n, *u), s))
    return data


def torsion(n, R):
    A = tables(n, R, 0)
    B = tables(n, R, 3)
    counts = Counter()
    for g, x in A:
        for h, y in B:
            if gcd(g, h) != 1:
                continue
            m = 0
            for j in range(n):
                m |= x[j] & y[(n // 2 - j) % n]
            if bin(m).count("1") >= 6:
                counts[m] += 1
    return counts


def perms(R, G):
    out = []
    for k in range(6):
        perm = []
        for x in R:
            a = dot(G[k], x)
            y = x[:k] + (x[k] - a,) + x[k + 1 :]
            if min(y) < 0:
                y = tuple(-z for z in y)
            perm.append(R.index(y))
        out.append(perm)
    return out


def fixed_count(R, G, level):
    H = perms(R, G)
    counts = torsion(level, R)
    ans = Counter()
    while counts:
        k, q = counts.popitem()
        rows = [v for i, v in enumerate(R) if k >> i & 1]
        if not span(rows):
            continue
        # Move the subset of positive root lines, not its torsion representative.
        todo = [k]
        seen = {k}
        for b in todo:
            for p in H:
                y = sum(1 << j for i, j in enumerate(p) if b >> i & 1)
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
                    assert counts.pop(y) == q
        ans[len(rows), chamber(rows)] += len(todo) * q
    return ans


def rho():
    root = roots()
    out = []
    for i in I:
        R = [x[:i] + x[i + 1 :] for x in root if x[i] == 0]
        J = [j for j in I if j != i]
        A = C.extract(J, J)
        Cartan = [tuple(map(int, x)) for x in A.tolist()]
        data = []
        index = 1 if any((2 * G[i, j]) % 2 for j in I) else 2
        for d in range(1, isqrt(64 // int(A.det())) + 1):
            for (m, b), q in fixed_count(R, Cartan, 2 * d).items():
                data.append((2 * d, q, m, b))
        E = index * sum(q * (m - 1) * b for D, q, m, b in data)
        parity = index * sum(q * (m - 1) * b for D, q, m, b in data if D == 2) % 2
        assert parity == int(i in (1, 4, 6))
        out.append(E)
        print(i + 1, E, sorted(data), flush=True)
    assert out == [1109654, 50169, 9240, 444, 1545, 47840, 1887669]


def blocks(J):
    U = set(J)
    while U:
        p = [U.pop()]
        for j in p:
            D = U & N[j]
            U -= D
            p.extend(sorted(D))
        yield frozenset(p)


def path(edge, start):
    seen = {start}
    todo = [(start,)]
    for h in todo:
        k = h[-1]
        if k in edge:
            return h[:-1]
        for j in N[k] - seen:
            seen.add(j)
            todo.append(h + (j,))
    raise AssertionError(start)


def paths():
    # Check all relevant shifted-label coefficients by fundamental-weight differences.
    m = []
    for edge in edges:
        for start in set(I) - set(edge):
            H = path(edge, start)
            W = sp.eye(7)
            for k, j in enumerate(H):
                W[j, :] = -W[j, :] + sum([W[l, :] for l in N[j]], sp.zeros(1, 7))
                row = (G - W * G)[j, :]
                assert list(row) == [int(i in H[: k + 1]) for i in I]
                m.append(sum(G[j, r] for r in edge) - k - 1)
    assert len(m) == 58 and min(m) == 2 and min(G) >= 1
    hist = Counter()
    for n in range(1, 6):
        for J in combinations(I, n):
            K = list(blocks(J))
            sizes = sorted(map(len, K))
            if not sizes or (
                (sizes[-1] != 2 or sizes.count(2) != 1) and sizes != [2, 3]
            ):
                continue
            edge = next(q for q in K if len(q) == 2)
            A = frozenset(J) - edge
            R = set(I) - set(J)
            assert len(R) >= 2
            proposals = []
            for j in set(I) - edge:
                T = path(edge, j)
                assert T[-1] in R
                pre = next(i for i, z in enumerate(T) if z in R)
                W = sp.eye(7)
                for k in T:
                    W[k, :] = -W[k, :] + sum([W[l, :] for l in N[k]], sp.zeros(1, 7))
                U = C * W * G
                assert all(min(U[k, :]) >= 0 and max(U[k, :]) > 0 for k in J)
                proposals.append((T[pre:], set(T[:pre]), T))
            for (p, H, V), (q, K, X) in combinations(proposals, 2):
                if p[0] != q[0]:
                    continue
                assert p == q
                # Incomparable prefixes must have equal length.
                assert H <= K or K <= H or len(H) == len(K)
            hist[tuple(sizes)] += 1
    assert hist[(2, 3)] == 3
    print("edge-cost minimum", min(m), "other paths", hist)


def folding():
    P = set(roots())
    b = tuple(int(i in (1, 4, 6)) for i in I)
    assert all(x % 2 == 0 for x in C * sp.Matrix(b))
    unit = [sp.eye(7)[:, j] for j in I]
    a, d, c, g = [unit[j] for j in (2, 3, 1, 4)]
    h = a + 2 * d + c + g
    orth = sp.Matrix.hstack(a, h, c, g)
    assert orth.T * C * orth == 2 * sp.eye(4)
    assert all(tuple(z) in P for z in [a, h, c, g])
    pairs = [(a + d, d + c), (a + d + c + g, d + c)]
    classes = []
    for x, y in pairs:
        assert tuple(x) in P and tuple(y) in P and (x.T * C * y)[0] == 0
        delta = x + y
        assert all(z % 2 == 0 for z in orth.T * C * delta)
        assert (d.T * C * delta)[0] % 2 == 0
        classes.append(tuple(z % 2 for z in delta))
    assert classes == [tuple(a + c), tuple(a + g)]
    counts = Counter()
    for k in (3, 4, 5):
        for J in combinations(I, k):
            if {1, 4, 6} <= set(J):
                continue
            K = list(blocks(J))
            sizes = tuple(sorted(map(len, K)))
            if sizes not in [(3,), (1, 3), (2, 3)]:
                continue
            A = next(v for v in K if len(v) == 3)
            m = next(j for j in A if len(N[j] & A) == 2)
            x, y, z = unit[m], *(unit[j] for j in sorted(A - {m}))
            h = x + y + z
            D = h + x
            assert tuple(h) in P and (x.T * C * h)[0] == 0
            assert (D.T * C * D)[0] == 4 and (D.T * C * x)[0] == 2
            assert (D.T * C * y)[0] == (D.T * C * z)[0] == 0
            assert tuple(v % 2 for v in D) != b and not {1, 4, 6} <= set(J)
            counts[sizes] += 1
    assert counts == {(3,): 6, (1, 3): 9, (2, 3): 3}
    print("orthogonal D4 classes", classes, "A3 transfers", counts)


if __name__ == "__main__":
    rho()
    paths()
    folding()
