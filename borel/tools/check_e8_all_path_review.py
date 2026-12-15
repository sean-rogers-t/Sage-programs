"""Independent E8 path, scalar and terminal A1 audit. Ordinary Python."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

V = frozenset(range(1, 9))
edges = ((1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8))
N = {i: frozenset(j for e in edges if i in e for j in e if i != j) for i in V}
leaves = {i for i in V if len(N[i]) == 1}


def pretty(S):
    return "".join(map(str, sorted(S)))


def components(Y):
    X = frozenset(Y)
    blocks = []
    while X:
        B = frozenset({min(X)})
        while more := frozenset().union(*(N[j] for j in B)) & (X - B):
            B |= more
        blocks.append(B)
        X -= B
    return blocks


def mixed(A):
    if len(A) < 2:
        return False
    if any(len(N[j] - A) > 1 for j in A):
        return True
    for B in components(V - A):
        attach = [k for j in A for k in B & N[j]]
        if (
            len(attach) != 1
            or len(N[attach[0]] & B) > 1
            or any(len(N[u] & B) > 2 for u in B)
        ):
            return True
    return False


supports = [
    frozenset(S)
    for k in range(2, 9)
    for S in combinations(sorted(V), k)
    if mixed(frozenset(S))
]


@lru_cache(None)
def path(i, j, prev=0):
    if i == j:
        return (i,)
    for u in N[i] - {prev}:
        rest = path(u, j, i)
        if rest:
            return (i,) + rest
    return ()


def layout(A, i):
    exterior = A - {i}
    all_paths = {j: tuple(k for k in path(i, j) if k in exterior) for j in V}
    B = frozenset(j for j, p in all_paths.items() if not p)
    assert B in components(V - exterior)
    children = {v: set() for v in exterior}
    angular = {v: [] for v in exterior}
    roots = {v for v in exterior if len(all_paths[v]) == 1}
    for j in exterior - roots:
        children[all_paths[j][-2]].add(j)
    for D in components(V - B - exterior):
        (owner,) = {all_paths[j][-1] for j in D}
        incidence = set().union(*(set(N[j]) for j in D)) & exterior
        assert owner in incidence and incidence - {owner} <= children[owner]
        angular[owner].append((D, len(incidence) == 1))
    return B, roots, children, angular, all_paths


def shape(D, j):
    (b,) = N[j] & D
    if any(len(N[u] & D) > 2 for u in D):
        return "fork" + pretty(D) + "@" + str(b)
    if len(N[b] & D) == 2:
        return "ext" + str(len(D) + 1) + "@" + str(b)
    return "T" + str(len(D) + 1)


zero = (0,) * 9
unit = tuple(tuple(int(i == j) for i in range(9)) for j in range(9))


def change(a, j, x):
    return a[:j] + (x,) + a[j + 1 :]


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def independent(X):
    for size in range(len(X) + 1):
        for S in combinations(sorted(X), size):
            A = frozenset(S)
            if all(not N[i] & A for i in S):
                yield A


def word_check(A, i):
    # Follow the parabolic weight sum_{j in E} omega_j in inverse
    # Dynkin coordinates. Store the images of *all* fundamental weights.
    E = A - {i}
    n = tuple(0 if not j else 3 if j == i else 2 if j in E else 1 for j in range(9))
    # Verify through n_j+1 also at nonfree centers. The n_j rectangle
    # is the sublist with the corrections absent.
    found = {}
    todo = [(unit, zero, 1)]
    while todo:
        M, e, sign = todo.pop()
        if e in found:
            assert found[e] == (M, sign)
            continue
        found[e] = M, sign
        for j in V:
            if sum(M[b][j] for b in E) <= 0:
                continue
            f = tuple(x + n[j] * row[j] for x, row in zip(e, M))
            if any(f[b] > n[b] + 1 for b in E):
                continue
            # M is w^{-1} acting on a row basis. Left reflection
            # sends row[j] to -row[j] and adds it to each neighbor.
            B = []
            for row in M:
                t = list(row)
                for k in N[j]:
                    t[k] += t[j]
                t[j] = -t[j]
                B.append(tuple(t))
            todo.append((tuple(B), f, -sign))

    explicit = {}
    for H in independent(E):
        for L in independent(frozenset().union(*(N[j] for j in H)) - A):
            if any(len(N[j] & L) > 1 for j in H):
                continue
            d = tuple(
                1 if j in L else n[j] + len(N[j] & L) if j in H else 0 for j in range(9)
            )
            # Inverse action by the two commuting sets, active first.
            R = unit
            for batch in (H, L):
                R = tuple(
                    tuple(
                        -row[k]
                        if k in batch
                        else row[k] + sum(row[t] for t in batch if k in N[t])
                        for k in range(9)
                    )
                    for row in R
                )
            explicit[d] = R, (-1) ** (len(H) + len(L))
    assert found == explicit, (pretty(A), i)
    return len(found)


def audit_layout():
    assert len(supports) == 225 and leaves == {1, 2, 8}
    assert len(frozenset().union(*(N[j] for j in leaves))) == 3
    multiple = []
    counts = Counter()
    private = Counter()
    direct_pairs = set()
    corrections = []
    tied = []
    tails = []
    two_shared = []
    free_tails = []
    for A in supports:
        F = {i for i in A if N[i] <= A}
        for C in components(F):
            if len([i for i in C if N[i] - F]) > 1:
                multiple.append((pretty(A), pretty(C)))
        for i in sorted(A):
            B, roots, ch, ang, paths = layout(A, i)
            counts["free" if i in F else "retained"] += 1
            counts["representatives"] += word_check(A, i)
            if i in F:
                for v in N[i] & F:
                    for u in N[v] - {i}:
                        for b in N[i] - {v}:
                            tied.append((A, i, v, u, b))
                for v in roots:
                    for u in ch[v] - N[v]:
                        corrections.append((A, i, v, u))
            scalars = set()
            for j in sorted(ch):
                if ch[j]:
                    continue
                assert all(t for D, t in ang[j])
                sig = tuple(sorted(shape(D, j) for D, t in ang[j]))
                private[sig] += 1
                if not sig:
                    assert j in leaves
                    scalars.add(j)
                if sig != ("T2",):
                    continue
                (D,) = [D for D, t in ang[j]]
                (q,) = D
                assert N[q] == {j}
                seq = paths[j]
                tails.append((A, i, seq))
                if len(seq) == 1:
                    counts["immediate"] += 1
                    if i in N[j]:
                        assert (i, j) in [(6, 7), (4, 3)]
                elif seq[-2] in N[j]:
                    counts["adjacent"] += 1
                else:
                    counts["shared"] += 1
                    if len(seq) > 2 and seq[-2] not in N[seq[-3]]:
                        two_shared.append((pretty(A), i, seq))
                if i in F and len(seq) > 1 and seq[0] in F and len(N[i]) > 1:
                    free_tails.append((A, i, seq))
            for j in scalars & roots:
                for k in scalars - {j}:
                    if k in roots:
                        assert i not in F and path(i, j)[-2] != path(i, k)[-2]
                    if i in F and len(paths[k]) == 2 and paths[k][0] in N[k]:
                        direct_pairs.add((j, k))
    assert direct_pairs == {(1, 2), (2, 1)}
    assert len(multiple) == 4 and len(free_tails) == 7 and len(two_shared) == 4
    print("tree checks", dict(counts))
    print("private shape counts", private)
    print("multiple free boundaries", multiple)
    print("two successive shared steps", two_shared)
    print("A1 after free arm", [(pretty(A), i, seq) for A, i, seq in free_tails])
    return tied, corrections, tails, free_tails


one = {zero: 1}


def mul(f, g):
    answer = defaultdict(int)
    for a, x in f.items():
        for b, y in g.items():
            answer[plus(a, b)] += x * y
    return answer


def offset(f, U):
    d = tuple(int(i in U) for i in range(9))
    return {plus(b, d): x for b, x in f.items()}


@lru_cache(None)
def char(D, labels):
    # Demazure operators in ordinary, uncentered lowering coordinates.
    R = one
    h = [1] * 9
    while max(h[i] for i in D) > 0:
        j = max(i for i in D if h[i] > 0)
        for k in N[j] & D:
            h[k] += h[j]
        h[j] = -h[j]
        next_row = defaultdict(int)
        for a, value in R.items():
            p = labels[j] - 2 * a[j] + sum(a[b] for b in N[j] & D)
            for u in range(min(0, p + 1), max(0, p + 1)):
                next_row[change(a, j, a[j] + u)] += value if p >= 0 else -value
        R = {b: k for b, k in next_row.items() if k}
    assert min(R.values()) == 1
    return R


def constituent(D, touch, e, L):
    # Simultaneous character for the active positions 'touch' on D.
    # L is the SET of correcting inactive reflections on D.
    top = tuple(
        sum(e[j] for j in touch if b in N[j])
        + sum(int(b in N[l]) - 2 * int(b == l) for l in L)
        if b in D
        else 0
        for b in range(9)
    )
    assert min(top) >= 0
    return offset(char(D, top), L)


def cluster(Ds, seq, e, corrected):
    # Contribution of a path with ordinary or corrected rows, prior
    # to multiplying by the exterior powers and the scalar at the root.
    R = frozenset().union(*Ds)
    answers = defaultdict(int)
    for choices in product(
        *[sorted(N[j] & R) if j in corrected else [None] for j in seq]
    ):
        L = dict(zip(seq, choices))
        value = one
        for D in Ds:
            touch = [j for j in seq if N[j] & D]
            if not touch:
                continue
            assert len(touch) <= 2
            pair = one
            for j in touch:
                pair = mul(pair, constituent(D, [j], e, {L[j]} & D))
            if len(touch) == 2:
                a, b = touch
                U = {L[a], L[b]} & D
                same = L[a] == L[b] and L[a] in D
                if same or (
                    L[a] not in N[b]
                    and L[b] not in N[a]
                    and all(not N[u] & U for u in U)
                ):
                    sign = 1 if same else -1
                    for t, c in constituent(D, touch, e, U).items():
                        pair[t] += sign * c
                    pair = {k: v for k, v in pair.items() if v}
            assert pair and min(pair.values()) > 0
            value = mul(value, pair)
        for k, x in value.items():
            answers[k] += x
    return answers


def raw_numerator(i, n, cap, angles):
    # Unquotiented Weyl numerator. The unmarked active positions
    # have zero cap. Compute its log derivative before reducing x_i.
    nodes = sorted({i} | set(cap) | set(angles))
    signs = {zero: 1}
    stack = [zero]
    while stack:
        b = stack.pop()
        for j in nodes:
            t = n.get(j, 1) - b[j] + sum(b[k] for k in N[j])
            if t <= b[j] or (j in cap and t > cap[j]):
                continue
            p = change(b, j, t)
            if p in signs:
                assert signs[p] == -signs[b]
                continue
            signs[p] = -signs[b]
            stack.append(p)
    value = defaultdict(int)
    derivative = defaultdict(int)
    for b, v in signs.items():
        r = change(b, i, b[i] % n[i])
        value[r] += v
        derivative[r] += v * b[i]
    return {a: v for a, v in value.items() if v}, {
        a: v for a, v in derivative.items() if v
    }


def solve_check(A, i, n, cap, predictions):
    angles = frozenset().union(
        *(D for D in components(V - A) if any(N[j] & D for j in cap))
    )
    f, g = raw_numerator(i, n, cap, angles)
    equality = defaultdict(int, {a: n[i] * m for a, m in f.items()})
    for powers, scalar, angular in predictions:
        # This rectangle contains no nonzero products of two terms of X.
        for other, _, _ in predictions:
            assert any(powers.get(j, 0) + other.get(j, 0) > cap[j] for j in cap)
        assert angular
        move = tuple(powers.get(j, 0) for j in range(9))
        for b, m in g.items():
            if any(b[j] + move[j] > cap[j] for j in cap):
                continue
            base = plus(b, move)
            for a, u in angular.items():
                t = plus(base, a)
                for k, h in scalar.items():
                    equality[change(t, i, (t[i] + k) % n[i])] += m * u * h
    failures = [(a, b) for a, b in equality.items() if b]
    assert not failures, (pretty(A), i, n, cap, failures[:4])


def arm(A, i, seq, b, M, h, corrected=False, same=False, final=False):
    # i is the free center, v the next free blue vertex extending the
    # path, b a different immediate minimizing activation.
    v, u = seq[:2]
    assert v in N[i] and u in N[v] and b in N[i] - {v}
    assert h % M and (not corrected or (h - 1) % M == 0)
    Ds = components(V - A)
    n = {j: 2 for j in seq}
    n.update({i: M, v: 2 * M, u: h})
    if final:
        assert not same and h % 2
        n[seq[-1]] = h
    cap = {j: n[j] for j in seq}
    predictions = []
    if same:
        cap[v] += h
        assert not corrected
        other = one
        crossing = {0: 1, h: -1}
    else:
        n[b] = h - int(corrected)
        cap[b] = h
        other = cluster(Ds, (b,), cap, {b} if corrected else set())
        scalar = {0: 1, 1: -1} if corrected else {h: 1, 0: -1}
        predictions.append(({b: h}, scalar, other))
        crossing = {k: 2 * x for k, x in scalar.items()}
    for z in range(2 if same else 1, len(seq) + 1):
        prefix = seq[:z]
        powers = {j: cap[j] for j in prefix}
        if not same:
            powers[b] = h
        predictions.append(
            (powers, crossing, mul(other, cluster(Ds, prefix, powers, set())))
        )
    if final:
        j = seq[-1]
        cap[j] += 1
        predictions.append(
            (
                cap,
                {k: -x for k, x in crossing.items()},
                mul(other, cluster(Ds, seq, cap, {j})),
            )
        )
    solve_check(A, i, n, cap, predictions)


def plain(A, i, seq, corrected=False, final=False):
    # For nonsingleton B test the exterior suffix with a dummy scalar
    # activation at the point of attachment. Retained coefficients
    # are tested separately.
    B = layout(A, i)[0]
    v = seq[0]
    root = path(i, v)[-2]
    if corrected:
        assert len(B) == 1 and N[v] - A
    A = A | B
    Ds = components(V - A)
    n = {j: 2 for j in seq}
    n.update({root: 3, v: 3 if corrected else 2})
    if final:
        assert len(seq) >= 2
        n[seq[-1]] = 3
    cap = {j: n[j] for j in seq}
    cap[v] += int(corrected)
    fixed = {v} if corrected else set()
    scalar = {0: 1, 1: -1} if corrected else {2: 1, 0: -1}
    predictions = []
    for z in range(1, len(seq) + 1):
        prefix = seq[:z]
        powers = {j: cap[j] for j in prefix}
        predictions.append((powers, scalar, cluster(Ds, prefix, powers, fixed)))
    if final:
        j = seq[-1]
        cap[j] += 1
        predictions.append(
            (
                cap,
                {k: -x for k, x in scalar.items()},
                cluster(Ds, seq, cap, fixed | {j}),
            )
        )
    solve_check(A, root, n, cap, predictions)


def raw_checks(ties, corrections, tails, free_tails):
    counts = Counter()
    for A, i, v, u, b in ties:
        seqs = {q for q in layout(A, i)[4].values() if q[:2] == (v, u)}
        for q in seqs:
            for M in (3, 4, 6):
                for h in (2, M + 1):
                    arm(A, i, q, b, M, h, same=True)
                    arm(A, i, q, b, M, h)
                    counts["same"] += 1
                    counts["other"] += 1
                    if h > 2 and N[b] - A:
                        arm(A, i, q, b, M, h, corrected=True)
                        counts["corrected_other"] += 1
    print("raw tied", counts, flush=True)
    for A, i, seq in free_tails:
        for b in N[i] - {seq[0]}:
            for M, h in ((3, 5), (4, 3), (4, 5), (6, 7)):
                arm(A, i, seq, b, M, h, final=True)
                counts["free_tail"] += 1
                if h == M + 1 and N[b] - A:
                    arm(A, i, seq, b, M, h, corrected=True, final=True)
                    counts["corrected_free_tail"] += 1
    print("raw free A1", counts, flush=True)
    for A, i, seq in tails:
        if len(seq) == 1:
            continue
        plain(A, i, seq, final=True)
        counts["suffix"] += 1
        if N[i] <= A and N[seq[0]] - A:
            plain(A, i, seq, corrected=True, final=True)
            counts["corrected_suffix"] += 1
    print("raw suffix", counts, flush=True)
    for A, i, v, u in corrections:
        plain(A, i, (v, u))
        plain(A, i, (v, u), corrected=True)
        counts["shared_pair"] += 2
    print("raw shared", counts, flush=True)

    assert counts == Counter(
        same=576,
        other=576,
        corrected_other=99,
        free_tail=28,
        corrected_free_tail=8,
        suffix=196,
        corrected_suffix=50,
        shared_pair=396,
    )
    print("PASS integer implicit-zero tests", sum(counts.values()))


def height_controls():
    # The four rows needed for the scalar and A1 arguments.
    rows = {
        1: (4, 5, 7, 10, 8, 6, 4, 2),
        2: (5, 8, 10, 15, 12, 9, 6, 3),
        3: (7, 10, 14, 20, 16, 12, 8, 4),
        7: (4, 6, 8, 12, 10, 8, 6, 3),
    }
    for j, row in rows.items():
        assert all(
            2 * row[i - 1] - sum(row[k - 1] for k in N[i]) == int(i == j) for i in V
        )
    for a, b in zip(rows[1], rows[2]):
        assert 2 * a > b and 2 * b > a
    for i, j in [(6, 7), (4, 3)]:
        assert rows[j][j - 1] >= 4
        assert 3 * rows[j][i - 1] + 2 * rows[j][j - 1] > 4 * (3 + 2)
    # The alternating-string recurrence compares polynomials in m
    # of degree <= power. A base value and power+1 inputs suffice.
    for power, fun in (
        (1, lambda m: m + 1),
        (2, lambda m: m * (m + 2)),
        (3, lambda m: (m + 1) * ((m + 1) ** 2 - 3)),
    ):
        base = power % 2
        assert fun(base) == 2 * base**power
        assert all(
            fun(m + 2) + fun(m) == 2 * (m + 2) ** power for m in range(power + 1)
        )


if __name__ == "__main__":
    height_controls()
    raw_checks(*audit_layout())
