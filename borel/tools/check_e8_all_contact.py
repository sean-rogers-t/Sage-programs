"""Exact degenerations for E8_ALL_CONTACT.md; standard library only."""
from itertools import combinations, product
from collections import Counter

nodes = tuple(range(8))
edges = "13 34 45 56 67 24 78".split()
nb = {
    i: tuple(
        int(a if int(b) == i + 1 else b) - 1 for a, b in edges if str(i + 1) in (a, b)
    )
    for i in nodes
}
G = [
    [4, 5, 7, 10, 8, 6, 4, 2],
    [5, 8, 10, 15, 12, 9, 6, 3],
    [7, 10, 14, 20, 16, 12, 8, 4],
    [10, 15, 20, 30, 24, 18, 12, 6],
    [8, 12, 16, 24, 20, 15, 10, 5],
    [6, 9, 12, 18, 15, 12, 8, 4],
    [4, 6, 8, 12, 10, 8, 6, 3],
    [2, 3, 4, 6, 5, 4, 3, 2],
]
for i, j in product(nodes, repeat=2):
    assert 2 * G[i][j] - sum(G[k][j] for k in nb[i]) == int(i == j)


def subsets(I):
    for k in range(1, len(I) + 1):
        yield from combinations(I, k)


def fmt(I):
    return "".join(str(i + 1) for i in I)


def unit(i):
    return tuple(int(i == j) for j in nodes)


def roots():
    out = {unit(i) for i in nodes}
    while True:
        seen = len(out)
        for r in list(out):
            for i in nodes:
                d = sum(r[j] for j in nb[i]) - 2 * r[i]
                if d > 0:
                    out.add(tuple(r[j] + d * (i == j) for j in nodes))
        if seen == len(out):
            break
    assert len(out) == 120
    return out


R = roots()
subs = list(subsets(nodes))


def plans(S):
    # Every inactive node picks one parent.
    for p in product(*[(None,) if i in S else nb[i] for i in nodes]):
        pre = {i: set() for i in nodes}
        for i, j in enumerate(p):
            if j is None:
                continue
            pre[i].add(j)
            for k in nb[i]:
                if k != j:
                    pre[k].add(j)
        reached = set()
        order = []
        for _ in nodes:
            ready = [i for i in nodes if i not in reached and pre[i] <= reached]
            if not ready:
                break
            reached.update(ready)
            order += ready
        if len(order) != 8:
            continue
        maximal = sorted(set(nodes) - set.union(*pre.values()))
        if len(maximal) >= 2:
            yield order, maximal, p


def coordinates(x, p):
    # Coefficients in the basis of paths from active roots.
    return tuple(x[i] - sum(x[k] for k in nodes if p[k] == i) for i in nodes)


def possible_zeros(A):
    z = []
    for I in subs:
        v = [sum(a[j] for j in I) for a in zip(*A)]
        if not (min(v) >= 0 and max(v) > 0 or max(v) <= 0 and min(v) < 0):
            z.append(set(I))
    return z


def test(z, T):
    if any(len(I) == 1 for I in z):
        return None
    if not z:
        return "none"
    if all(len(I & T) == 1 for I in z):
        return "pole"
    if all(len(I & T) == len(T) - 1 for I in z) and not any(
        u.isdisjoint(v) for u, v in combinations(z, 2)
    ):
        return "zero"
    return None


# The differences from the maximum b_i on nine additional flags.
special = {
    "13": "11220000",
    "56": "01022111",
    "67": "00011111",
    "68": "00011211",
    "567": "01022111",
    "568": "01022211",
    "678": "00011111",
    "5678": "01022111",
    "78": "00011111",
}


def certify(S, return_cost=False):
    tag = fmt(S)
    layer = [r for r in R if sum(r[j] for j in S) == 1]
    for order, maximal, p in plans(S):
        A = list(zip(*(coordinates(tuple(G[i][j] for i in nodes), p) for j in S)))
        z = possible_zeros(A)
        rows = [coordinates(x, p) for x in layer]
        assert all(unit(i) in rows for i in nodes)
        for T in subsets(maximal):
            if len(T) < 2:
                continue
            if tag in special:
                b = [-int(j) for j in special[tag]]
            else:
                b = [order.index(i) - 8 if i not in T else 0 for i in nodes]
            top = {i for i in nodes if b[i] == 0}
            assert len(top) >= 2
            answer = test(z, top)
            if tag == "78":
                assert top == {0, 1, 2}
                assert A == [(4, 2), (6, 3), (4, 2)] + [(-2, -1)] * 4 + [(3, 2)]
                assert [I for I in z if len(I & top) != 1] == [{0, 2, 3, 4, 5, 6}]
                answer = "contact"
            if not answer:
                continue
            # Verify strict inequality on every omitted first-layer root.
            if not all(
                sum(a * c for a, c in zip(m, b)) > max(b[i] for i in nodes if m[i])
                for m in rows
                if sum(abs(c) for c in m) > 1
            ):
                continue
            assert all(sum(m) == 1 for m in rows)
            if return_cost:
                return tuple(
                    b[i] - (b[p[i]] if p[i] is not None else 0) for i in nodes
                )
            return answer, len(rows) - 8
    raise AssertionError(tag)


def check_orthogonal_sums():
    # Dominant representatives for equal sums of two perpendicular roots.
    roots8 = R | {tuple(-x for x in v) for v in R}
    reps = set()

    def labels(v):
        return tuple(2 * v[i] - sum(v[j] for j in nb[i]) for i in nodes)

    for a in roots8:
        la = labels(a)
        for b in R:
            if sum(x * y for x, y in zip(b, la)) != 0:
                continue
            reps.add(tuple(x + y for x, y in zip(a, b)))
    while reps:
        v = list(reps.pop())
        l = labels(v)
        while min(l) < 0:
            i = l.index(min(l))
            v[i] -= l[i]
            l = labels(v)
        assert l == unit(0)


if __name__ == "__main__":
    check_orthogonal_sums()
    table = [certify(S) for S in subs if len(S) >= 2]
    assert len(table) == 247 and sum(k > 0 for _, k in table) == 225
    print("All nonsingleton supports:", dict(Counter(a for a, k in table)))
    print("Mixed supports:", dict(Counter(a for a, k in table if k)))
