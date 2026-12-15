"""Exact controls for A_STRICT_DEFORM_ANCHOR and A_STRICT_DEFORM_SINK."""

from collections import Counter
from itertools import combinations, permutations, product


def cycle(*vertices):
    return Counter(zip(vertices, vertices[1:] + vertices[:1]))


def product_controls():
    # Symbols represented by multiplicities of the directed entries.
    h, i, j, k, l = range(5)
    assert cycle(h, i, j) + cycle(h, j, l) + cycle(i, l) == (
        cycle(h, j) + cycle(h, i, l) + cycle(i, j, l))
    assert cycle(i, h, l) + cycle(i, k, h) + cycle(k, l) == (
        cycle(i, h) + cycle(i, k, l) + cycle(h, l, k))
    checked = 0
    for n in (3, 4):
        for v in permutations(range(1, n+1)):
            left, right = Counter(), cycle(*v)
            for a, b in zip(v, v[1:] + v[:1]):
                left += cycle(0, a, b)
                right += cycle(0, a)
            assert left == right
            checked += 1
    return checked


def order_grid():
    radial, moment = 0, 0
    # All orders in tenths, with the shift threshold expressed as an inequality.
    for p in range(12, 51):
        D = p - 10
        for eta in range(1, D):
            for r in range(10, p):
                t = p - r
                if 2*t >= D + eta:
                    assert t > eta
                    assert 2*D + 10 > D + r + eta
                    assert 2*p > D + r + eta
                    assert p + D + r + eta > D + 2*r
                    radial += 1
                if 3*t > D:
                    for d in range((D - t) // 2 + 1):
                        assert D - 3*d > D - t - 2*d
                        assert t - d > 0
                        moment += 1
    return radial, moment


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def oriented_groups():
    # Enumerate all possible source/sink assignments for the graph at a
    # fixed exterior h. Zero of f means f_i = f_h. The constraints below
    # are weaker than realizability by an alternant.
    sizes = Counter()
    masks = Counter()
    for n in range(2, 6):
        slots = range(n)
        for t in product(range(-2, 3), repeat=n):
            edges = [(i, j) for i, j in combinations(slots, 2) if t[i]+t[j]]
            allowed = []
            for colors in product(range(2), repeat=n):
                if not all(colors[i] != colors[j] for i, j in edges):
                    continue
                sinks = {i for edge in edges for i in edge if colors[i]}
                allowed.append(sinks)
            if not allowed:
                continue
            sizes[n] += 1
            if all(t):
                assert n <= 4
            for lam in combinations((-5, -4, -3, -2, -1, 1, 2, 3, 4, 5), n):
                if sum(lam) or dot(lam, t):
                    continue
                for f in product(range(-2, 3), repeat=n):
                    if dot(lam, f) or not any(f):
                        continue
                    target = {i for i in slots if t[i] and f[i]}
                    if not any(target <= s for s in allowed):
                        continue
                    # The weighted cluster relation forces a common c on each
                    # equal-velocity subcollection after summing its pins.
                    if not any(all(
                        sum(lam[i] * (t[i] - c)
                            for i in slots if f[i] == a) == 0
                        for a in set(f)
                    ) for c in range(-2, 3)):
                        continue
                    masks[n] += 1
                    assert not any(t), (n, lam, f, t)
    assert len(masks) == 4
    return dict(sizes), dict(masks)


if __name__ == "__main__":
    print("Exact cycle identities:", product_controls())
    print("Radial and weighted order comparisons:", order_grid())
    print("Oriented supports and retained cases:", oriented_groups())
