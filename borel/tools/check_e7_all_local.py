"""Independent finite check of the vertex obstruction in E7_ALL_LOCAL.md.

Enumerate only incidence data and coefficientwise Cartan inequalities.
No tests at particular labels and no imports of other project checkers.
"""

from itertools import combinations, product
from collections import Counter
import sympy as sp

I = set(range(1, 8))
edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
nb = {i: {j for j in I if (i, j) in edges or (j, i) in edges} for i in I}


def comp(sub):
    sub = set(sub)
    while sub:
        queue = [min(sub)]
        for i in queue:
            queue.extend(nb[i] & sub - set(queue))
        yield set(queue)
        sub -= set(queue)


A = (
    2
    * sp.Matrix([[2 * (i == j) - int(i in nb[j]) for i in range(1, 8)] for j in range(1, 8)]).inv()
)


def subs(X, n=0):
    for s in range(n, len(X) + 1):
        for p in combinations(sorted(X), s):
            yield set(p)


def possible():
    for S in subs(I, 2):
        for C in subs(I - S):
            B = I - S - C
            if not B:
                continue
            clusters = list(comp(C))
            attach = {i: [d for d in clusters if d & nb[i]] for i in S}
            for M in subs(S, 1):
                # Active derivative and mixed Hessian row for one factor.
                if any(not attach[i] for i in M):
                    continue
                if any(len(attach[i]) == 1 and len(attach[i][0]) == 1 for i in M):
                    continue
                # A lone singular product has >=3 factors or two rank >=2.
                if len(M) == 1:
                    (i,) = M
                    if len(attach[i]) == 1:
                        continue
                    if len(attach[i]) == 2 and any(len(d) < 2 for d in attach[i]):
                        continue
                # Identical attachments would impose v_a=v_b.
                if len(M) == 2 and all(len(attach[i]) == 1 for i in M):
                    a, b = sorted(M)
                    if nb[a] & nb[b] & C:
                        continue
                # Necessity of sum_B a_i >= sum_M a_i over positive labels.
                coeff = [
                    sum(A[b - 1, j - 1] for b in B) - sum(A[i - 1, j - 1] for i in M) for j in S
                ]
                if max(coeff) <= 0 and min(coeff) < 0:
                    continue
                yield S, M, C, B, attach


def check():
    ratios = [
        (min(A[i, j] / A[3, j] for j in range(7)), max(A[i, j] / A[3, j] for j in range(7)))
        for i in range(7)
    ]
    for i, (lo, hi) in enumerate(ratios):
        if i != 3:
            assert lo < A[i, i] / A[3, i]
    print("Cartan intervals", ratios)
    # No graph case split from the text is needed.
    counts = Counter()
    for S, M, C, B, attach in possible():
        i, j = sorted(M)
        (K,) = attach[i]
        assert attach[j] == [K]
        assert len(K) in (2, 3)
        ends = {w for w in K if len(nb[w] & K) == 1}
        assert len(ends) == 2
        assert (nb[i] | nb[j]) & K == ends
        counts[len(K)] += 1
    assert counts == {2: 8, 3: 1}
    print("Only opposite defining pairs survive the inequalities", counts)


def inventory():
    grouped = Counter()
    connected = set()
    high = set()
    rank2 = set()
    for S in subs(I, 2):
        for C in subs(I, 4):
            blocks = [K for K in comp(C) if K & S]
            J = set.union(set(), *blocks)
            if len(J) < 4 or any(not nb[b] & J for b in I - S - C):
                continue
            z = [sum(A[i - 1, j - 1] for i in I - C) - sum(A[i - 1, j - 1] for i in S) for j in S]
            if not (min(z) < 0 < max(z) or set(z) == {0}):
                continue
            label = "".join(map(str, sorted(S))) + "@" + "".join(map(str, sorted(C)))
            grouped[len(J), len(blocks)] += 1
            if len(blocks) == 1:
                connected.add(label)
            if len(J) == 6:
                high.add(label)
            if S in ({1, 3}, {1, 6}):
                rank2.add(label)
    assert grouped == {
        (4, 2): 19,
        (5, 2): 11,
        (4, 1): 7,
        (4, 3): 7,
        (5, 3): 5,
        (5, 1): 2,
        (6, 2): 1,
    }
    assert connected == {
        "127@2345",
        "137@1345",
        "13@3456",
        "157@4567",
        "27@12345",
        "27@34567",
        "57@14567",
        "57@3456",
        "67@12456",
    }
    assert high == {"17@123467"}
    assert rank2 == {"13@3456", "16@123567", "16@12456"}
    print("Gapped supports (face rank, active components)", grouped)

    # Independent root-plane test. Send a nearest root to the highest
    # root. The stabilizer acts by reflections off node 1.
    matrix = 2 * A.inv()
    roots = [tuple(int(i == j) for i in sorted(I)) for j in sorted(I)]
    for a in roots:
        for i, d in enumerate(matrix * sp.Matrix(a)):
            r = tuple(v - int(k == i) * d for k, v in enumerate(a))
            if r not in roots:
                roots.append(r)
    assert len(roots) == 126 and tuple(A[:, 0] / 2) in roots
    dominant = set()
    for a in roots:
        labels = matrix * sp.Matrix(a)
        if a[0] in (0, 1) and min(labels[1:]) >= 0:
            dominant.add((a[0], tuple(labels)))
    assert dominant == {(0, (-1, 0, 0, 0, 0, 1, 0)), (1, (-1, 0, 1, 0, 0, 0, 0))}
    print("Second roots in a dominant sector", sorted(dominant))


def path(i, j):
    stack = [(i,)]
    while stack:
        p = stack.pop()
        if p[-1] == j:
            return p
        stack.extend(p + (k,) for k in nb[p[-1]] - set(p))


def pathrows(S, C):
    B = I - C
    row = {k: set() for k in B}
    for i in B - S:
        for j in S:
            p = path(i, j)
            if set(p[1:-1]) & S:
                continue
            if j in B and not nb[j] & C:
                continue
            row[i].add(frozenset(set(p) & B))
    for i in B & S:
        row[i].add(frozenset({i}))
    if any(not z for z in row.values()):
        return
    for sets in product(*row.values()):
        if maximal(S, B, list(sets)):
            return True


# Every cover by path budgets bounds the total using the
# maximum mass coefficient in each path, separately per label.
def maximal(S, B, sets):
    for seq in range(1, len(sets) + 1):
        for sets0 in combinations(sets, seq):
            if set.union(set(), *sets0) != B:
                continue
            caps = [
                sum(max(A[i - 1, j - 1] for i in K) for K in sets0)
                - sum(A[i - 1, j - 1] for i in S)
                for j in S
            ]
            if max(caps) <= 0 and min(caps) < 0:
                return False
    return True


def rows():
    for S in subs(I, 2):
        for C in subs(I, 4):
            J = [K for K in comp(C) if K & S]
            if len(J) != 1 or len(J[0]) < 4:
                continue
            K = J[0]
            if C == I or not pathrows(S, C):
                continue
            yield S, C, K


def capacity_test():
    counts = Counter()
    for S, C, K in rows():
        counts[len(K), len(K & S)] += 1
        if len(K) == 5:
            assert (tuple(sorted(K)), tuple(sorted(K & S))) in {
                ((1, 2, 3, 4, 5), (1,)),
                ((1, 2, 3, 4, 5), (2,)),
                ((1, 3, 4, 5, 6), (1,)),
                ((2, 4, 5, 6, 7), (2,)),
                ((2, 4, 5, 6, 7), (6,)),
                ((2, 4, 5, 6, 7), (7,)),
                ((3, 4, 5, 6, 7), (7,)),
            }
        if len(K & S) > 1:
            assert (tuple(sorted(K)), tuple(sorted(K & S))) in {
                ((1, 3, 4, 5), (1, 3)),
                ((4, 5, 6, 7), (5, 7)),
                ((4, 5, 6, 7), (6, 7)),
            }
        if any(len(nb[i] & K) == 3 for i in K) and len(K) == 4:
            assert K == {2, 3, 4, 5} and K & S in ({2}, {3}, {5})
    assert counts == {(4, 1): 57, (4, 2): 7, (5, 1): 8}
    print("Unit-path budget survivors by active component size and number of labels", counts)


def root_planes():
    # Rank-three determinant check of the exceptional plane intersections.
    sub3 = [
        [sp.eye(3).col(i) for i in range(3)],
        [sp.eye(3).col(i) for i in range(3)] + [sp.Matrix((1, -1, 0))],
        [sp.eye(4).col(i) - sp.eye(4).col(j) for i, j in combinations(range(4), 2)],
    ]
    # For the second row use simple-root coordinates on A2+A1.
    for roots in sub3:
        for (a, b), (c, d) in combinations(combinations(roots, 2), 2):
            K = sp.Matrix.hstack(a, b, c, d).nullspace()
            if len(K) != 1:
                continue
            p, q, r, s = K[0]
            if not p * q * r * s:
                continue
            u = p * a + q * b
            if any(sp.Matrix.hstack(u, w).rank() == 1 for w in roots):
                continue
            assert len(roots) == 6 and p * p == q * q and a.dot(b) == 0


def a2_incidence():
    counts = Counter()
    for S in subs(I, 2):
        for C in subs(I, 2):
            if C == I:
                continue
            blocks = list(comp(C))
            active = [K for K in blocks if K & S]
            if not any(len(K & S) == len(K) == 2 for K in active):
                continue
            # Complete functions, including the two-letter string.
            if any(
                len(K & S) == 1 and max(len(nb[j] & K) for j in K) <= 2
                and len(nb[next(iter(K & S))] & K) <= 1 for K in active
            ):
                continue
            if not pathrows(S, C):
                continue
            assert all(len(K & S) == len(K) == 2 for K in active)
            assert len(I - C) >= 2
            J = set.union(*active)
            doubles = 0
            for j in I - C:
                if j not in S and not nb[j] & J:
                    continue
                factors = [K for K in blocks if nb[j] & K]
                assert len(factors) <= 2
                if len(factors) == 2:
                    doubles += 1
                    assert any(not K & S for K in factors)
                for K in factors:
                    if K not in active:
                        assert max(len(nb[i] & K) for i in K) <= 2
                        assert len(nb[next(iter(nb[j] & K))] & K) <= 1
            assert doubles <= 1
            counts[len(active), doubles] += 1
    assert counts == {(1, 0): 47, (1, 1): 17, (2, 0): 1}
    print("Mixed A2 by number of active components and double attachments", counts)


def two_label_incidence():
    counts = Counter()
    triple = []
    interior = []
    for S in subs(I, 2):
        for C in subs(I, 3):
            if C == I:
                continue
            blocks = list(comp(C))
            active = [K for K in blocks if K & S]
            if not any(len(K & S) == 2 and len(K) >= 3 for K in active):
                continue
            if any(
                len(K & S) == 1 and max(len(nb[j] & K) for j in K) <= 2
                and len(nb[next(iter(K & S))] & K) <= 1 for K in active
            ):
                continue
            if not pathrows(S, C):
                continue
            assert len(I - C) >= 2
            J, = active
            assert max(len(nb[j] & J) for j in J) <= 2
            big = 0
            for j in I - C:
                if j not in S and not nb[j] & J:
                    continue
                factors = [K for K in blocks if nb[j] & K]
                if len(factors) > 1:
                    big += 1
                if len(factors) == 3:
                    triple.append((S, C, j))
                for K in factors:
                    if max(len(nb[i] & K) for i in K) > 2 or len(nb[next(iter(nb[j] & K))] & K) > 1:
                        interior.append((S, C, j))
            assert big <= 1
            counts[len(J), big] += 1
    assert interior == [({1, 3, 7}, {1, 3, 4, 5}, 2)]
    assert triple == [({1, 6, 7}, {2, 3, 5, 6, 7}, 4)]
    assert counts == {(3, 0): 26, (3, 1): 16, (4, 0): 5, (4, 1): 2}
    print("Two-label chains and number of multiple attachments", counts)


if __name__ == "__main__":
    check()
    inventory()
    capacity_test()
    root_planes()
    a2_incidence()
    two_label_incidence()
