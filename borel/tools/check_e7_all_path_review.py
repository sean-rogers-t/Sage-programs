"""Independent coset and implicit-zero audit of the E7 displacement paths.

Run python -B tools/check_e7_all_path_review.py from borel.
Works with ordinary integers and explicit Dynkin operators only.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

nodes = frozenset(range(7))
adj = tuple(
    tuple(int(c) - 1 for c in s) for s in ("3", "4", "14", "235", "46", "57", "6")
)
N = tuple(frozenset(v) for v in adj)
zero = (0,) * 7
unit = tuple(tuple(int(i == j) for j in range(7)) for i in range(7))
Z = (zero,) * 7


def code(A):
    return "".join(str(i + 1) for i in sorted(A))


def subsets(A):
    return (
        frozenset(s)
        for size in range(len(A) + 1)
        for s in combinations(sorted(A), size)
    )


def independent(A):
    return all(not N[i] & A for i in A)


def blocks(A):
    A = frozenset(A)
    while A:
        B = frozenset([min(A)])
        while U := A.intersection(set().union(*(N[i] for i in B))) - B:
            B |= U
        A -= B
        yield B


def patch(a, j, w):
    return a[:j] + (w,) + a[j + 1 :]


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def exposed(S):
    todo = [unit[i] for i in S]
    seen = set()
    while todo:
        u = todo.pop()
        if u not in seen:
            seen.add(u)
            for j in nodes - S:
                todo.append(patch(u, j, sum(u[k] for k in N[j]) - u[j]))
    return len(seen)


supports = [s for s in subsets(nodes) if len(s) > 1 and exposed(s) > 7]


def representatives(S, i, caps):
    """Minimal left Levi representatives by right extension.

    Gamma[j][a]=(omega_a,(1-w)omega_j). Right multiplication at j adds
    the positive root w(alpha_j) to column j. The root must meet S-{i}.
    """
    E = S - {i}
    n = tuple(3 if j == i else 2 if j in S else 1 for j in nodes)
    found = {Z: 1}
    stack = [(Z, zero)]
    while stack:
        gamma, e = stack.pop()
        for j in nodes:
            root = tuple(
                unit[j][k] - 2 * gamma[j][k] + sum(gamma[l][k] for l in N[j])
                for k in nodes
            )
            if min(root) < 0 or not any(root[k] for k in E):
                continue
            f = tuple(t + n[j] * b for t, b in zip(e, root))
            if any(f[k] > caps[k] for k in E):
                continue
            w = patch(gamma, j, add(gamma[j], root))
            if w not in found:
                found[w] = -found[gamma]
                stack.append((w, f))
    return found


def compare(S, i):
    E = S - {i}
    F = N[i] <= E
    k = 3 if F else 2
    got = representatives(S, i, tuple(k if b in E else 0 for b in nodes))
    expected = {}
    for H in subsets(E):
        if not independent(H):
            continue
        options = set().union(*(N[a] for a in H)) - S if F else set()
        for R in subsets(options):
            if not independent(R) or any(len(N[j] & R) > 1 for j in H):
                continue
            gamma = list(Z)
            for j in H:
                gamma[j] = unit[j]
            for b in R:
                gamma[b] = tuple(int(j == b or j in H & N[b]) for j in nodes)
            expected[tuple(gamma)] = (-1) ** (len(H) + len(R))
    assert got == expected, (code(S), i + 1)
    return len(got)


def windows():
    ties = []
    shared = []
    coeffs = 0
    for S in supports:
        F = frozenset(i for i in S if N[i] <= S)
        for A in blocks(F):
            if len(A) > 1:
                assert len([i for i in A if N[i] - F]) == 1
        for i in S:
            coeffs += compare(S, i)
        for i in F:
            for v in N[i] & F:
                for u in N[v] & F - {i}:
                    for w in N[i] - {v}:
                        ties.append((S, i, v, u, w))
            for v in N[i] - F:
                for D in blocks(nodes - S):
                    if N[v] & D:
                        for u in S - {i, v}:
                            if N[u] & D:
                                shared.append((S, i, v, u))
    assert (
        len(supports) == 103 and len(ties) == 6 and len(shared) == 82 and coeffs == 3621
    )
    print("minimal representatives with multiplicity over all pointed diagrams", coeffs)
    print("ties", [(code(S), i + 1, v + 1, u + 1, w + 1) for S, i, v, u, w in ties])
    return ties, shared


@lru_cache(None)
def angular(R, labels):
    """Demazure character on angular nodes, normalized by highest monomial."""
    D = Counter([zero])
    t = [1] * 7
    while any(t[j] > 0 for j in R):
        j = min(j for j in R if t[j] > 0)
        for l in N[j]:
            t[l] += t[j]
        t[j] = -t[j]
        L = Counter()
        for a, m in D.items():
            k = labels[j] - 2 * a[j] + sum(a[l] for l in N[j])
            for s in range(min(k + 1, 0), max(k + 1, 0)):
                L[patch(a, j, a[j] + s)] += m if k >= 0 else -m
        D = +L
        assert min(L.values()) >= 0
    return D


def product_counts(A, B):
    out = Counter()
    for a, x in A.items():
        for b, y in B.items():
            out[add(a, b)] += x * y
    return out


def order(R, b, k):
    return tuple(k * int(l in R & N[b]) for l in nodes)


def marked(R, b, h, correction, u=None, k=0):
    # Angular character product with or without the Cartan constituent.
    total = Counter()
    for l in R & N[b] if correction else [None]:
        top = order(R, b, h)
        if l is not None:
            top = tuple(
                t - 2 * int(j == l) + int(j in N[l] & R) for j, t in enumerate(top)
            )
        assert min(top) >= 0
        A = angular(R, top)
        if u is not None:
            other = order(R, u, k)
            A = product_counts(A, angular(R, other))
            if l not in N[u]:
                A.subtract(angular(R, add(top, other)))
            assert min(A.values()) >= 0
        for a, v in A.items():
            if v:
                total[a if l is None else add(a, unit[l])] += v
    assert total
    return total


def numerator(S, i, n, cap):
    """Full Weyl numerator via the strictly dominant shifted weight.

    Walk in time order without taking Levi cosets. Truncate ONLY the
    exterior deficits. Keep x_i powers mod n_i after differentiation.
    """
    E = S - {i}
    signs = {zero: 1}
    todo = [zero]
    while todo:
        a = todo.pop()
        for j in nodes:
            v = n[j] - a[j] + sum(a[l] for l in N[j])
            if v <= a[j] or (j in E and v > cap.get(j, 0)):
                continue
            u = patch(a, j, v)
            if u not in signs:
                signs[u] = -signs[a]
                todo.append(u)
    f = Counter()
    df = Counter()
    for a, v in signs.items():
        r = patch(a, i, a[i] % n[i])
        f[r] += v
        df[r] += v * a[i]
    return Counter({a: v for a, v in f.items() if v}), {
        a: v for a, v in df.items() if v
    }


def verify(S, i, base, cap, terms):
    # Work over Z[zeta]/(zeta^n_i-1), with angular coordinates formal.
    # Each listed term stands for part of n_i X, and X^2 vanishes
    # modulo the rectangular exterior truncation. Verify the root by
    # multiplying directly by the logarithmic derivative, no division.
    E = S - {i}
    n = tuple(base.get(j, 2 if j in S else 1) for j in nodes)
    f, df = numerator(S, i, n, cap)
    value = Counter({a: n[i] * v for a, v in f.items()})
    for p, x, characters in terms:
        for q, _, _ in terms:
            assert any(p.get(k, 0) + q.get(k, 0) > cap.get(k, 0) for k in E)
        eligible = [
            (a, m)
            for a, m in df.items()
            if all(a[j] + p.get(j, 0) <= cap.get(j, 0) for j in E)
        ]
        for b, v in characters.items():
            for a, m in eligible:
                power = tuple(a[j] + b[j] + p.get(j, 0) for j in nodes)
                for e, c in x.items():
                    value[patch(power, i, (power[i] + e) % n[i])] += v * m * c
    assert not any(value.values()), (
        code(S),
        i + 1,
        base,
        cap,
        [(a, v) for a, v in value.items() if v][:3],
    )


def same_arm(S, i, v, u, m, h):
    # n_v=2m, so a center reflection could in principle fit the excess.
    d = 2 * m
    base = {i: m, v: d, u: h}
    cap = {v: d + h, u: h}
    verify(S, i, base, cap, [(cap, {0: 1, h: -1}, Counter([zero]))])


def other_arm(S, i, v, u, w, m, h, corr):
    # h is the first activation on the other arm. Its substitution
    # into the coefficient of the v-u path appears with n_v/n_i.
    R = nodes - S
    d = 2 * m
    base = {i: m, v: d, u: h, w: h - corr}
    cap = {v: d, u: h, w: h}
    char = marked(R, w, h, corr)
    scalar = {0: 1, 1: -1} if corr else {0: -1, h: 1}
    twice = {e: 2 * c for e, c in scalar.items()}
    terms = [({w: h}, scalar, char), ({v: d, w: h}, twice, char), (cap, twice, char)]
    verify(S, i, base, cap, terms)


def across(S, i, v, u, corr):
    R = nodes - S
    m = 3
    d = 3 if corr else 2
    h = d + corr
    base = {i: m, v: d, u: 2}
    cap = {v: h, u: 2}
    scalar = {0: 1, 1: -1} if corr else {0: -1, d: 1}
    terms = [
        ({v: h}, scalar, marked(R, v, h, corr)),
        (cap, scalar, marked(R, v, h, corr, u, 2)),
    ]
    verify(S, i, base, cap, terms)


if __name__ == "__main__":
    ties, shared = windows()
    ntests = 0
    for S, i, v, u, w in ties:
        for m in (3, 4, 6):
            for h in (2, m + 1):
                same_arm(S, i, v, u, m, h)
                other_arm(S, i, v, u, w, m, h, False)
                ntests += 2
                if h == m + 1 and N[w] - S:
                    other_arm(S, i, v, u, w, m, h, True)
                    ntests += 1
    assert ntests == 84
    print("integer tied tests", ntests)
    for S, i, v, u in shared:
        for c in (False, True):
            across(S, i, v, u, c)
    same = sum(bool(N[v] & N[u] & (nodes - S)) for S, i, v, u in shared)
    print("integer shared tests", 2 * len(shared), "shared endpoints", same)
    print("PASS independent displacement checks")
