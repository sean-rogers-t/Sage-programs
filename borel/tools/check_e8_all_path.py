"""E8 mixed supports. Verify the tree, moment interfaces and terminal tests."""
from collections import Counter
from itertools import combinations

import sympy as sp

from check_e8_all_edges import branch, conn, nodes, nb, srt, supports


def rooted(S, i):
    """Return predecessor data, outgoing angular components, and children."""
    B = branch(S, i)
    E = S - {i}
    R = nodes - B - E
    dist = {j: 0 for j in B}
    for _ in range(8):
        for x in nodes - set(dist):
            if nb(x) & set(dist):
                dist[x] = 1 + min(dist[z] for z in nb(x) & set(dist))
    parent = {}
    children = {j: set() for j in E}
    angular = {j: [] for j in E}
    for j in E:
        x = j
        while True:
            (x,) = [l for l in nb(x) if dist[l] < dist[x]]
            if x not in R:
                break
        if x in E:
            children[x].add(j)
        parent[j] = x
    for part in conn(R):
        inc = set.union(*(nb(l) for l in part)) & E
        (x,) = [j for j in inc if dist[j] == min(dist[v] for v in inc)]
        assert all(parent[j] == x for j in inc - {x})
        angular[x].append((part, len(inc) == 1))
    return B, E, parent, children, angular


def shape(j, K):
    (u,) = nb(j) & K
    if any(len(nb(v) & K) > 2 for v in K):
        assert (srt(K), j) in [("12345", "6"), ("123456", "7")]
        return "spin" if j == "6" else "minuscule"
    if len(nb(u) & K) == 2:
        assert (srt(K), j) in [("1234", "5"), ("245678", "3")]
        return "ext" + str(len(K) + 1)
    return str(len(K) + 1)


def diagram():
    ids = sorted(nodes)
    A = sp.Matrix([[2 if i == j else -int(j in nb(i)) for j in ids] for i in ids]).inv()
    assert all(2 * A[0, j] > A[1, j] and 2 * A[1, j] > A[0, j] for j in range(8))
    assert (A[6, 5], A[6, 6], A[2, 3], A[2, 2]) == (8, 6, 20, 14)
    ends = {j for j in nodes if len(nb(j)) == 1}
    assert ends == set("128") and len(set.union(*(nb(j) for j in ends))) == 3
    row = Counter()
    k = Counter()
    direct = []
    bluepairs = set()
    tail = Counter()
    double = set()
    free_leaf = set()
    frozen = set()
    colors = set()
    for S in supports:
        free = {v for v in S if not nb(v) - S}
        for C in conn(free):
            if sum(bool(nb(v) - free) for v in C) > 1:
                double.add(srt(S))
        for i in S:
            B, E, pa, ch, out = rooted(S, i)
            roots = {v for v in E if pa[v] in B}
            row["free" if len(B) == 1 else "retained"] += 1
            scalar = set()
            for j in E:
                private = [K for K, t in out[j] if t]
                sig = tuple(sorted(shape(j, K) for K in private))
                corrected = i in free and j in roots and (nb(j) - S)
                if corrected and private:
                    for K, t in out[j]:
                        if not t:
                            frozen.add((sig, shape(j, K)))
                if sig:
                    if sig == ("5",) and corrected:
                        assert any(not t and shape(j, K) == "2" for K, t in out[j])
                    colors.add((sig, bool(corrected), bool(ch[j])))
                if ch[j]:
                    assert sig in [(), ("2",), ("3",), ("5",)]
                    continue
                assert len(out[j]) == len(private)
                if not sig:
                    assert j in ends
                    scalar.add(j)
                    continue
                k[sig] += 1
                # On a private component with just one parent the
                # angular multiplicity cap of the vertex proof is the
                # number of other dimensions private to it, minus one.
                for K in private:
                    cap = max(0, sum(len(D) for D in private if K != D) - 1)
                    if cap:
                        assert sig == ("3", "5") or (
                            len(K) == 1 and sig in [("2", "3"), ("2", "5")]
                        )
                if sig in [("3", "5"), ("ext7",), ("minuscule",)]:
                    assert len(S) == 2 and i in free
                if sig == ("4",):
                    assert not corrected
                if sig == ("2",):
                    (u,) = private[0]
                    (l,) = u
                    assert nb(l) == {j}
                    t = j
                    while t not in roots:
                        t = pa[t]
                    if i in free and j not in roots:
                        if len(roots) > 1 and t in free:
                            free_leaf.add((srt(S), i, j))
                    if pa[j] == i:
                        assert (i, j) in [("4", "3"), ("6", "7")]
                    if j in roots:
                        tail["B"] += 1
                        if i in free:
                            direct.append((srt(S), i, j))
                    else:
                        tail["adjacent" if pa[j] in nb(j) else "shared"] += 1
            for j, l in combinations(sorted(scalar), 2):
                if {j, l} <= roots:
                    assert i not in free and pa[j] != pa[l]
                for x, y in [(j, l), (l, j)]:
                    if i in free and x in roots and pa[y] in roots and pa[y] in nb(y):
                        bluepairs.add((x, y))
    assert bluepairs == {("1", "2"), ("2", "1")}
    assert double == {"124567", "4567", "14567", "234568"}
    assert len(free_leaf) == 7 and len(direct) == 15
    assert frozen == {
        ((str(d),), str(m))
        for d, m in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (3, 4), (5, 2)]
    }
    assert set(k) == {
        ("2",),
        ("3",),
        ("4",),
        ("2", "3"),
        ("2", "5"),
        ("3", "5"),
        ("ext5",),
        ("ext7",),
        ("spin",),
        ("minuscule",),
    }
    assert row == Counter(free=261, retained=642)
    print(
        "extra boundaries", sorted(double), "paths to a single leaf", sorted(free_leaf)
    )
    print("frozen components", sorted(frozen), "private shapes", sorted(colors))
    print("rooted edges", row, "last private shapes", k, "A1", tail)


def path_interaction():
    # Independent-set partition function on a path with arbitrary
    # successive interactions. All mass exponents have been divided by
    # their shifted labels. Take the square-free logarithm by recursion.
    for n in range(1, 8):
        W = sp.symbols("u:" + str(n - 1))
        all_rows = range(1 << n)
        pot = [
            (-1) ** mask.bit_count()
            * sp.prod(w for j, w in enumerate(W) if (mask >> j) & 3 == 3)
            for mask in all_rows
        ]
        # first-variable derivative of log = derivative / function
        C = {}
        for mask in range(0, 1 << n, 2):
            C[mask] = pot[mask + 1] - sum(
                C[u] * pot[mask - u] for u in range(0, mask, 2) if (u & mask) == u
            )
        assert sp.expand(C[(1 << n) - 2] + sp.prod(1 - w for w in W)) == 0


def trace_and_masses():
    # Raw Hessians on one angular direction, without diagonalizing the
    # height kernel. Test the Taylor coefficient of the trace numerator.
    p, q, r, t, e = sp.symbols("p q r t e")
    P = 1 + p * t * t / 2 + r * t**3 / 6
    Q = 1 + q * t * t / 2 + t**3
    b = -P.diff(t) / P.diff(t, 2)
    H = sp.Matrix([[e * e * Q, e * Q.diff(t)], [e * Q.diff(t), Q.diff(t, 2)]])
    v = sp.Matrix([1, b])
    ps = P + b * P.diff(t)
    num = (v.T * H * v)[0]
    assert (
        sp.simplify(
            (num.diff(t, 2) - e * e * e * ps.diff(t, 2)).subs(t, 0) / 2
            - ((e * e / 2 - 2 * e + 1) * q + e**3 * p / 2)
        )
        == 0
    )
    # Identity (2) in the terminal A1 argument.
    m, C, F, E, L, g, a = sp.symbols("m C F E L g a")
    R = C * (m + 1) * ((m + 1) ** 2 - 3) / (2 * L)
    num = (
        2 * a * L * C * m * (m + 1)
        + a * a * F * (m * m - 1)
        - a * a * E * (m + 1) * (m + 3)
    )
    den = 8 * a * a * g + 4 * a * L**2
    term = (
        (F - (m + 3) * E / (m - 1)) / (C * L)
        - 4 * g / L**2 * ((m + 1) ** 2 - 3) / (m - 1)
        - 2 * (m + 2) / a
    )
    assert sp.cancel(num - R * den - a * a * C * L * (m * m - 1) * term) == 0
    # Alternating sums, proved for arbitrary m by step-two recurrence.
    k = sp.Symbol("k")
    odd1 = k + 1
    odd3 = (k + 1) * ((k + 1) ** 2 - 3)
    even2 = k * (k + 2)
    for power, poly, start in [(1, odd1, 1), (3, odd3, 1), (2, even2, 0)]:
        assert poly.subs(k, start) == 2 * start**power
        assert sp.expand(poly.subs(k, k + 2) + poly - 2 * (k + 2) ** power) == 0
    # Direct i,b scalar pair. Independent expansion to one derivative.
    x, N = sp.symbols("x N")
    dx = (x - 1) / N
    slope = (m + N) * dx / 2 - x + m * (1 + x - (x + x * dx) / (1 + x))
    u = x + 1 / x
    assert (
        sp.cancel(
            2 * N * (1 + x) * slope / x
            - (2 * N * m * (u + 1) - N * (u + 2) + m * (2 - u))
        )
        == 0
    )


if __name__ == "__main__":
    diagram()
    path_interaction()
    trace_and_masses()
    print("PASS E8 path and pencil inputs")
