"""Shifted-label subword and affine-rank checks for E7 at pin angles.

Run python -B tools/check_e7_all_isogenies_a3.py from borel.
This is a characteristic-zero obstruction, not a list of actual escapes.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import sympy as sp

I = tuple(range(7))
edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
C = sp.Matrix(
    7, 7, lambda i, j: 2 * int(i == j) - int((i, j) in edges or (j, i) in edges)
)
G = C.inv()
N = tuple(frozenset(i for i in I if C[i, j] < 0) for j in I)


def word(J):
    return "".join(str(i + 1) for i in J)


def fixed_arms():
    for n in (3, 4):
        for J in combinations(I, n):
            if {1, 4, 6} <= set(J):
                continue
            A = [i for i in J if N[i] & set(J)]
            if len(A) != 3:
                continue
            m = next(i for i in A if len(N[i] & set(J)) == 2)
            a, c = sorted(set(A) - {m})
            yield J, (a, m, c)


def instances(T):
    for x in range(1, 128):
        if qfun(x, T) != 4:
            continue
        if sum((x >> i) & 1 for i in (1, 4, 6)) % 2:
            continue
        yield x


def slots(x):
    return [j for j in I if x >> j & 1]


def moves(x, i):
    return x ^ (sum(1 << j for j in N[i]) if x >> i & 1 else 0)


def qfun(x, T):
    if len(T) == 2:
        kind, seq = T
        labels = [(x >> j) & 1 for j in seq]
        if kind == "D5":
            return 8 if not any(labels) else int(labels[-1] != labels[-2])
        if kind == "A4":
            return 4 if not any(labels) else 0
        assert kind == "A5"
        signs = [0]
        for b in labels:
            signs.append(signs[-1] ^ b)
        return (8, 3, 0, 0)[min(sum(signs), 6 - sum(signs))]
    a, b, c = T
    z = ((x >> a & 1) << 2) + ((x >> b & 1) << 1) + (x >> c & 1)
    return 4 if not z else (0 if z in [2, 5, 7] else 1)


def subwords(start, T, q):
    stack = [((), start, frozenset())]
    while stack:
        seq, x, Y = stack.pop()
        if qfun(x, T) <= q:
            yield seq
            continue
        for j in slots(x):
            y = moves(x, j)
            if y in Y:
                continue
            Z = frozenset({x} | Y | {moves(z, j) for z in Y})
            if y in Z or any(qfun(z, T) <= q for z in Z):
                continue
            stack.append((seq + (j,), y, Z))


@lru_cache(None)
def shift(seq):
    M = [[0] * 7 for k in I]
    for k in seq:
        M[k] = [int(i == k) + sum(M[j][i] for j in N[k]) - M[k][i] for i in I]
    return tuple(tuple(u) for u in M)


def poss(start, T):
    X = {}
    for q in (0, 3) if T[0] == "A5" else (0, 1):
        for seq in subwords(start, T, q):
            x = start
            for j in seq:
                x = moves(x, j)
            X[shift(seq)] = (seq, qfun(x, T))
    return X


def obstruct(J, T, start):
    X = {shift(()): ((), qfun(start, T)), **poss(start, T)}
    H = list(X)
    R = sorted(set(I) - set(J))
    for c in range(2, len(H) + 1):
        for W in combinations(H, c):
            # every column must lie in affine span of others, via singleton support
            Q = [X[m][1] for m in W]
            ok = True
            for A in [Q] + [[m[j] for m in W] for j in R]:
                if len(set(A)) == 2 and min(Counter(A).values()) == 1:
                    a, b = set(A)
                    if (
                        isinstance(a, int)
                        or all(x <= y for x, y in zip(a, b))
                        or all(x >= y for x, y in zip(a, b))
                    ):
                        ok = False
                        break
            if not ok:
                continue

            # Componentwise domination excludes simultaneous minimal cost.
            def strictly(v, w):
                return (
                    (X[v][1] < X[w][1] or any(v[i] != w[i] for i in R))
                    and X[v][1] <= X[w][1]
                    and all(all(a <= b for a, b in zip(v[i], w[i])) for i in R)
                )

            if any(strictly(x, y) or strictly(y, x) for x, y in combinations(W, 2)):
                continue
            yield tuple(word(X[m][0]) or "@" for m in W)


@lru_cache(None)
def polyobs(R, W):
    p = sp.symbols("p0:7")
    A = sp.Matrix(
        [[1, q] + [sum(x * y for x, y in zip(m[k], p)) for k in R] for m, q in W]
    )
    for K in combinations(range(A.cols), A.rows):
        d = A.extract(range(A.rows), K).det(method="berkowitz")
        if not d:
            continue
        D = sp.Poly(d, *p).coeffs()
        if max(D) < 0 or min(D) > 0:
            return False
    return True


def upper(J, X, start):
    A = sp.Matrix(X)
    strict = False
    for i in set(I) - set(J):
        row = G.row(i) - A.row(i)
        bound = sum(v * (1 - int(start >> j & 1)) for j, v in enumerate(row)) - sum(
            A.row(i)
        )
        if min(row) < 0 or bound < 0:
            return False
        if bound > 0:
            strict = True
    return strict


def check():
    bad = Counter()
    total = Counter()
    minima = Counter()
    for J, T in fixed_arms():
        for x in instances(T):
            total[word(J)] += 1
            A = poss(x, T)
            assert any(q == 0 and upper(J, k, x) for k, (seq, q) in A.items())
            X = {
                word(u) or "@": (m, q)
                for m, (u, q) in {shift(()): ((), 4), **A}.items()
            }
            minima[len(X)] += 1
            for W in obstruct(J, T, x):
                if not polyobs(tuple(sorted(set(I) - set(J))), tuple(X[w] for w in W)):
                    continue
                if word(J) == "3457":
                    # The identity, path 1 and path 16 cannot minimize together.
                    assert {"@", "1", "16"} <= set(W)
                    n1, q1 = X["1"]
                    n16, q16 = X["16"]
                    n6, q6 = X["6"]
                    assert (q1, q16, q6) == (1, 0, 1)
                    assert sp.Matrix(n16) == sp.Matrix(n1) + sp.Matrix(n6)
                    continue
                bad[word(J), word(slots(x))] += 1
    print(
        "zero diagrams",
        len(total),
        "binary classes",
        sum(total.values()),
        "candidate lengths",
        minima,
    )
    print("residual patterns", bad)
    assert len(total) == 15 and all(n == 7 for n in total.values())
    assert set(bad) == {("1346", "267")} | {
        (v, z) for v in ("456", "1456") for z in ("127", "237", "1237")
    }


def determinant():
    # At -1 only the signs of the four powers enter.
    u, v, w, z = sp.symbols("u v w z")
    a = (u + v + w, v + w, w, sp.Integer(0))
    for n in range(8):
        q = qfun(n, (0, 1, 2))
        if q == 4:
            continue
        signs = [(-1) ** sum((n >> j) & 1 for j in range(i, 3)) for i in range(4)]
        D = sp.Matrix(
            [[1, b, k * (1 + b * z), b * k * (1 + b * z)] for b, k in zip(a, signs)]
        ).det()
        assert all(sp.expand(D).coeff(z, j) == 0 for j in range(q))
        C = sp.Poly(sp.expand(D).coeff(z, q), u, v, w).coeffs()
        assert min(C) > 0 or max(C) < 0


def other_chains():
    yield "D5", "12345", "13425"
    yield "D5", "23456", "65423"
    for n in (4, 5):
        for J in combinations(I, n):
            if {1, 4, 6} <= set(J):
                continue
            blocks = [N[i] & set(J) for i in J]
            X = set(i for i in J if N[i] & set(J))
            if len(X) != 4 or max(map(len, blocks)) > 2:
                continue
            seq = [min(j for j in X if len(N[j] & X) == 1)]
            while len(seq) < 4:
                D = (N[seq[-1]] & X) - set(seq)
                if not D:
                    break
                seq.append(min(D))
            if len(seq) == 4:
                yield "A4", word(J), word(seq)
    for name in ("13456", "34567"):
        yield "A5", name, name


def others():
    lengths = Counter()
    tests = Counter()
    for kind, name, seq in other_chains():
        J = tuple(int(x) - 1 for x in name)
        T = (kind, tuple(int(x) - 1 for x in seq))
        lengths[kind] += 1
        for x in range(1, 128):
            if sum(x >> j & 1 for j in (1, 4, 6)) % 2:
                continue
            if qfun(x, T) < 2:
                continue
            A = poss(x, T)
            assert any(q == 0 and upper(J, k, x) for k, (seq, q) in A.items())
            X = {
                word(u) or "@": (m, q)
                for m, (u, q) in {shift(()): ((), qfun(x, T)), **A}.items()
            }
            for W in obstruct(J, T, x):
                assert not polyobs(
                    tuple(sorted(set(I) - set(J))), tuple(X[w] for w in W)
                )
            tests[kind] += 1
    print("other diagrams", lengths, "binary checks", tests)
    assert lengths == {"D5": 2, "A4": 10, "A5": 2}
    assert tests == {"D5": 2, "A4": 30, "A5": 26}


def tail_subwords():
    # A reduced type A3 word permutes four descending letters by adjacent swaps.
    p = sp.Matrix(sp.symbols("p1:8"))
    labels = list(p)
    seen = set()
    stack = [((), (0, 1, 2, 3))]
    while stack:
        seq, perm = stack.pop()
        seen.add(perm)
        i = perm[0]
        target = tuple(reversed(range(4, 4 + i)))
        j = 0
        for k in seq:
            if j < len(target) and k == target[j]:
                j += 1
        assert j == len(target)
        M = sp.Matrix(shift(seq)) * p
        assert sp.expand(M[4] - sum(labels[4 : 4 + i])) == 0
        for k in range(3):
            if perm[k] < perm[k + 1]:
                nxt = perm[:k] + (perm[k + 1], perm[k]) + perm[k + 2 :]
                stack.append((seq + (4 + k,), nxt))
    assert len(seen) == 24
    a, b, c, d = labels[3:7]
    for w, ns in [
        ("5", (b, 0, 0)),
        ("45", (a + b, 0, 0)),
        ("65", (b + c, c, 0)),
        ("765", (b + c + d, c + d, d)),
    ]:
        M = sp.Matrix(shift(tuple(int(i) - 1 for i in w))) * p
        assert tuple(M[4:]) == ns
        W = p - C * M
        for J in ("1234", "12346", "12347"):
            for j in J:
                g = sp.Poly(W[int(j) - 1], *labels)
                assert min(g.coeffs()) > 0
    assert min(G.row(4)[:4]) >= 3 and G[4, 4] > 2
    print("A4 tail permutations", len(seen))


if __name__ == "__main__":
    tail_subwords()
    determinant()
    check()
    others()
