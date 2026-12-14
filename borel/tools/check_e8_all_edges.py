"""E8 initial short string and curvature edge checks, Weyl numerator identities in Z[Q]."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

import sympy as sp

from itertools import combinations

nodes = set("12345678")
edges = "13 34 45 56 67 78 24".split()
nb = lambda i: {q for e in edges if i in e for q in e if q != i}


def conn(C):
    C = set(C)
    while C:
        w = {min(C)}
        while 1:
            n = w | (C & set.union(*(nb(i) for i in w)))
            if w == n:
                break
            w = n
        yield w
        C -= w


srt = lambda x: "".join(sorted(x))


def easy(S):
    seen = set()
    for B in conn(nodes - S):
        pairs = [(i, j) for i in B for j in nb(i) & S]
        if len(pairs) != 1:
            return False
        i, j = pairs[0]
        if len(nb(i) & B) > 1 or j in seen or any(len(nb(h) & B) > 2 for h in B):
            return False
        seen.add(j)
    return True


supports = [
    set(S)
    for k in range(2, 8)
    for S in combinations(sorted(nodes), k)
    if not easy(set(S))
]


def branch(S, i):
    return next(B for B in conn(nodes - (S - {i})) if i in B)


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))


def combine(a, b):
    return {k: v for k, v in CounterSum(a, b).items() if v}


def CounterSum(a, b):
    s = Counter(a)
    s.update(b)
    return s


@lru_cache(None)
def lower(i, string, neighbors):
    """Compare true alternants through neighboring grade two at x^d=1.

    A vector records simple deficits in fixed diagram order. d>=3.
    At this grade the part coming from d omega_i must vanish on the
    transverse nodes. Evaluation of its i-th multiple is exactly one.
    """
    B = list(string)
    I = [B.index(k) for k in neighbors]
    r = len(B)
    pos = B.index(i)
    adj = [[k for k, q in enumerate(B) if q in nb(j)] for j in B]
    diag = range(r)
    zero = (0,) * r

    def grade(t):
        return sum(t[k] for k in I)

    def mul(P, R):
        ans = Counter()
        for v, a in P.items():
            for w, b in R.items():
                t = add(v, w)
                if grade(t) <= 2:
                    ans[t] += a * b
        return {t: c for t, c in ans.items() if c}

    def alternant(labels, subset, cut=False):
        # Reduced words acting in time order. Track the two deficits
        # of rho+constant and of omega_i separately.
        ans = Counter()
        seen = {(zero, zero)}
        stack = [(zero, zero, 1)]
        while stack:
            a, b, sg = stack.pop()
            assert not any(b[j] for j in diag if j != pos)
            ans[a] += sg
            for j in subset:
                alpha = 1 + labels[j] - 2 * a[j] + sum(a[k] for k in adj[j])
                beta = int(cut and j == pos) - 2 * b[j] + sum(b[k] for k in adj[j])
                if alpha <= 0:
                    continue
                assert beta >= 0
                A = list(a)
                A[j] += alpha
                L = list(b)
                L[j] += beta
                if grade(A) + 3 * grade(L) > 2:
                    continue
                w = (tuple(A), tuple(L))
                if w not in seen:
                    seen.add(w)
                    stack.append((*w, -sg))
        return {t: k for t, k in ans.items() if k}

    # Factor the denominator into the R denominator, (1-x), and
    # transverse roots. Reconstruct positive roots by root strings.
    simples = [tuple(int(j == k) for k in diag) for j in diag]
    roots = set(simples)
    stack = list(roots)
    while stack:
        v = stack.pop()
        for j in diag:
            if 2 * v[j] - sum(v[k] for k in adj[j]) == -1:
                t = add(v, simples[j])
                if t not in roots:
                    roots.add(t)
                    stack.append(t)
    R = [j for j in diag if j not in I and j != pos]
    U = alternant(zero, R)
    for j in I:
        label = tuple(2 * int(k in adj[j]) for k in diag)
        q = alternant(label, R)
        e = add(simples[pos], add(simples[j], simples[j]))
        U = combine(U, {add(e, t): -v for t, v in q.items()})
    for root in sorted(roots):
        if grade(root) or root == simples[pos]:
            U = mul(U, {zero: 1, root: -1})
    assert U == alternant(zero, diag, True), (i, B)


@lru_cache(None)
def dim(sub, k, n):
    B = sorted(sub)
    c = range(len(B))
    simples = [tuple(int(i == j) for i in c) for j in c]
    roots = set(simples)
    q = list(roots)
    while q:
        u = q.pop()
        for j in c:
            if 2 * u[j] - sum(u[a] for a in c if B[a] in nb(B[j])) == -1:
                v = add(u, simples[j])
                if v not in roots:
                    q.append(v)
                    roots.add(v)
    return prod(Q(sum(v) + n * v[B.index(k)], sum(v)) for v in roots)


def dimensions_and_shifts():
    diagram = sorted(nodes)
    A = sp.Matrix(
        [[2 if i == j else -int(j in nb(i)) for j in diagram] for i in diagram]
    ).inv()
    assert min(A) == 2 and min(A.diagonal()) == 2
    private_count = 0
    problems = []
    single = []
    assert len(supports) == 225 and sum(map(len, supports)) == 903
    for S in supports:
        for i in sorted(S):
            I = nb(i) - S
            if not I:
                if len(S) == 2:
                    single.append((srt(S), i))
                continue
            B = branch(S, i)
            lower(i, srt(B), srt(I))
            K = {}
            private = []
            for j in sorted(I):
                K[j] = Q(4)
                for D in conn(B - I - {i}):
                    if not nb(j) & D:
                        continue
                    (k,) = nb(j) & D
                    N = len(D) + 1
                    t = dim(srt(D), k, 1)
                    g = dim(srt(D), k, 2)
                    K[j] *= Q(g, t * t)
                    if not set.union(*(nb(x) for x in D)) & (S - {i}):
                        if t != N:
                            if srt(D) == "12345":
                                assert (srt(S), i, k, t, g) == ("78", "7", "5", 16, 126)
                                assert len(I) == 1 and g * 20 > t * t * 9
                                private_count += 1
                                continue
                            assert srt(S) in ("67", "68", "678") and (
                                i,
                                k,
                                srt(D),
                                t,
                                g,
                            ) == ("6", "4", "1234", 10, 50)
                        private.append((j, N))
            assert len(private) == len(set(private))
            private_count += len(private)
            assert sum(1 / v for v in K.values()) < 1
            for j, N in private:
                r = K[j] * Q(N + 2, 2 * (N + 1))
                if len(K) == 1:
                    assert r >= 1
                    continue
                o = 1 / r + sum(1 / v for k, v in K.items() if k != j)
                if o > 1:
                    problems.append((srt(S), i, j, 2 / (o - 1)))

                    # Compare the forced height ratio column by column.
                    def excluded(l):
                        ratio = r * r / (K[l] * (2 * r - K[j]))
                        coeff = [
                            A[int(l) - 1, int(x) - 1]
                            - ratio * A[int(j) - 1, int(x) - 1]
                            for x in S
                        ]
                        return (
                            min(coeff) >= 0
                            and max(coeff) > 0
                            or max(coeff) <= 0
                            and min(coeff) < 0
                        )

                    assert any(excluded(l) for l in K if l != j)
    print(
        "mixed supports",
        len(supports),
        "lower diagrams",
        lower.cache_info().currsize,
        "private components",
        private_count,
    )
    assert single == [("13", "1"), ("24", "2"), ("78", "8")]
    assert len(problems) == 12 and private_count == 170
    print("exceptional mass comparisons", problems)
    # One mass. One weight line on each angular system.
    t = sp.Symbol("t")
    for terms in [[(-2, 15), (5, 6)], [(-1, 2), (2, 1)], [(-2, 10), (1, 16), (4, 1)]]:
        p, g, h = [
            sum(t ** (k - terms[0][0]) * a * k**j for k, a in terms) for j in range(3)
        ]
        assert sp.degree(sp.gcd(p * g, h)) == 0 and sp.degree(h) > 0
    # Evaluate moments on wedge^2 C^5 and its Cartan square by
    # subtracting wedge^4 from the symmetric square.
    Y = [4, -1, -1, -1, -1]
    D = [a + b for a, b in combinations(Y, 2)]
    E = Counter(a + b for j, a in enumerate(D) for b in D[j:])
    E.subtract(sum(u) for u in combinations(Y, 4))
    assert min(E.values()) >= 0
    v, w = [Q(sum(a**r for a in D), len(D)) for r in (2, 3)]
    z, t = [Q(sum(a**r * m for a, m in E.items()), sum(E.values())) for r in (2, 3)]
    assert z / (4 * v) == Q(7, 12) and t / z != w / v


def scalar_tests():
    a, c, n, v = sp.symbols("a c n v")
    x = (1 - n * v) / (v * v - n * v)
    p = (n * v - 1) / (v + 1)
    eq = sp.cancel(p - a + c / (v + 1) + (2 * a - n + 1 - c) * x / (1 + x))
    F = (a - n) * (v + 1 / v) + 2 * a - (n + 1) * c + n * n + 1
    assert sp.cancel(eq + v * (v - 1) * F / ((v + 1) * (v * v - 2 * n * v + 1))) == 0
    t, z = sp.symbols("t z")
    for N, Z in [(3, 4), (5, 7)]:
        S = sum(t**j for j in range(N))
        d = lambda f: t * f.diff(t)
        W = sp.cancel((S * d(d(S)) - d(S) ** 2) / t)
        test = sp.resultant(W, S * S - N * z * S + N * N, t)
        expected = (z - Z) ** 2 * ((z * z - 11 * z + 34) ** 2 if N == 5 else 1)
        assert sp.cancel(test / expected).is_number and test != 0
        assert sp.expand(F.subs(n, N) * v).subs(v, 0) == a - N
        assert (
            sp.simplify(
                ((a - N) * Z + 2 * a - (N + 1) * c + N * N + 1).subs(
                    c, (3 * a - N + 2) / 2
                )
            )
            == 0
        )


if __name__ == "__main__":
    dimensions_and_shifts()
    scalar_tests()
    print("PASS E8 edge inputs")
