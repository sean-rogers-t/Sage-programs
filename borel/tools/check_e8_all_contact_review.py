"""Euclidean-root audit of E8_ALL_CONTACT.md.  Python, sympy and numpy."""
from itertools import combinations, product
from collections import Counter
import numpy as np
import sympy as sp

# Fetch only eight integer costs for each support. Do not reuse any paths,
# root lists, ties, partitions, rank tables or sign decisions.
from check_e8_all_contact import certify as supply_cost

nodes = tuple(range(8))


def eye(i):
    return sp.eye(8).row(i)


basis = sp.Matrix.vstack(
    (eye(0) + eye(7) - sum((eye(i) for i in range(1, 7)), sp.zeros(1, 8))) / 2,
    eye(0) + eye(1),
    *(eye(i) - eye(i - 1) for i in range(1, 7)),
)
cartan = basis * basis.T
inverse = cartan.inv()


def arr(A):
    assert all(x.is_Integer for x in A)
    return np.array(A.tolist(), dtype=np.int64)


g = arr(inverse)
weights = basis.T.inv()
roots = [
    a * eye(i) + b * eye(j)
    for i, j in combinations(nodes, 2)
    for a, b in product([-1, 1], repeat=2)
]
roots += [sp.Matrix([s]) / 2 for s in product([-1, 1], repeat=8) if sum(s) % 4 == 0]
assert len(roots) == 240
allroots = sp.Matrix.vstack(*roots)
rootcoeff = arr(allroots * basis.inv())
positive = rootcoeff[np.all(rootcoeff >= 0, axis=1)]
assert len(positive) == 120 and max(map(sum, positive)) == 29
# Dominant length-four weights. Positivity and the diagonal bound suffice.
assert (g > 0).all() and g.diagonal().tolist() == [4, 8, 14, 30, 20, 12, 6, 2]

masks = np.array(list(product([0, 1], repeat=8))[1:], dtype=np.int64)
flags = Counter()
extra = 0
for k in range(2, 9):
    for S in combinations(nodes, k):
        costs = np.array(supply_cost(S, return_cost=True), dtype=np.int64)
        layer = positive[np.sum(positive[:, S], axis=1) == 1]
        # Rebuild the valuation-adapted basis by exact greedy linear independence.
        # For ties, compare the simple-root tuples lexicographically.
        vals = layer @ costs
        chosen = []
        for i in sorted(range(len(layer)), key=lambda i: (vals[i], tuple(layer[i]))):
            if sp.Matrix(layer[chosen + [i]]).rank() > len(chosen):
                chosen.append(i)
            if len(chosen) == 8:
                break
        X = sp.Matrix(layer[chosen])
        assert X.det() in (-1, 1)
        dual = arr(X.inv())
        b = vals[chosen]
        top = b == max(b)
        assert max(b) == 0 and sum(top) >= 2
        for j in set(range(len(layer))) - set(chosen):
            m = layer[j] @ dual
            assert sum(m) == 1 and vals[j] > max(b[m != 0])
            extra += 1
        # Rows of inverse Cartan are dominant fundamental weights, now expressed
        # in the greedy root basis. Test all 255 supports of possible orders.
        A = (g[list(S)] @ dual).T
        coef = masks @ A
        ok = np.all(coef == 0, axis=1) | (
            np.any(coef > 0, axis=1) & np.any(coef < 0, axis=1)
        )
        z = masks[ok]
        size = z.sum(axis=1)
        nt = z @ top
        assert np.all(size >= 2)
        if sum(top) == 2:
            assert not np.any((nt == 2) & (size == 2))
        if len(z) == 0:
            ans = "none"
        elif np.all(nt == 1):
            ans = "pole"
        elif np.all(nt == sum(top) - 1) and np.all(z @ z.T > 0):
            ans = "zero"
        else:
            assert S == (6, 7) and sum(top) == 3 and set(b) == {0, -1}
            assert sorted(map(tuple, A[top])) == [(4, 2), (4, 2), (6, 3)]
            assert sorted(map(tuple, A[~top])) == [(-2, -1)] * 4 + [(3, 2)]
            assert len(z[nt != 1]) == 1
            assert (
                sorted(map(tuple, A[z[nt != 1][0].astype(bool)]))
                == [(-2, -1)] * 4 + [(4, 2)] * 2
            )
            ans = "contact"
        if len(layer) > 8:
            flags[ans] += 1
assert flags == Counter(none=159, pole=63, zero=2, contact=1)
print("Mixed supports", dict(flags), " Extra roots", extra)


# Reconstruct the possible early vertex using *only* the root set.
# Components are recovered from root span incidence, and connected chains
# are distinguished from D by root count.
def groups(C):
    remain = set(C)
    while remain:
        i = min(remain)
        block = set()
        for x in positive:
            if x[i] and set(np.flatnonzero(x)) <= remain:
                block.update(np.flatnonzero(x))
        remain -= block
        yield block


def size(block):
    return sum(set(np.flatnonzero(x)) <= block for x in positive)


def adjacent(i, J):
    return any(
        x[i] and sum(x) == 2 and set(np.flatnonzero(x)) <= (J | {i}) for x in positive
    )


def tags(X):
    return "".join(str(i + 1) for i in sorted(X))


countD = 0
triples = Counter()
for u in masks:
    S = set(np.flatnonzero(u))
    if len(S) < 2:
        continue
    others = set(nodes) - S
    for l in range(3, len(others)):
        for C in map(set, combinations(others, l)):
            B = others - C
            diagrams = list(groups(C))
            branches = [b for b in diagrams if size(b) > len(b) * (len(b) + 1) // 2]
            allowed = []
            for i in S:
                near = [b for b in diagrams if adjacent(i, b)]
                if len(near) >= 3 or any(b in branches for b in near):
                    allowed.append(i)
            for t in range(1, len(allowed) + 1):
                for M in map(set, combinations(allowed, t)):
                    delta = g[list(B)].sum(axis=0) - g[list(M)].sum(axis=0)
                    if min(delta[list(S)]) < 0 and max(delta[list(S)]) <= 0:
                        continue
                    if branches:
                        assert len(M) == 1 and len(diagrams) <= 2
                        assert (
                            len([b for b in diagrams if adjacent(next(iter(M)), b)])
                            == 1
                        )
                        countD += 1
                    else:
                        assert tags(M) == "4"
                        triples[tags(S), tags(B)] += 1
                        if tags(S) == "47":
                            continue
                        # A shortest route sees all of B in 14, and at least the pair
                        # 6,7 in 48 and 148.  Compare their possible costs via column rows.
                        billed = [6, 7, 8] if tags(S) == "14" else [6, 7]
                        J = {j - 1 for j in billed} & B
                        for j in J:
                            assert all(g[min(J), i] >= g[j, i] for i in S)
                        saving = g[3] - g[list((B - J) | {min(J)})].sum(axis=0)
                        assert min(saving[list(S)]) >= 0 and max(saving[list(S)]) > 0
assert countD == 11 and triples == Counter(
    {
        ("14", "678"): 1,
        ("14", "67"): 1,
        ("148", "67"): 1,
        ("47", "168"): 1,
        ("48", "167"): 1,
        ("48", "67"): 1,
    }
)
print(countD, "D cases", sum(triples.values()), "triple cases")

# Check the exceptional paired frame at 78 by exterior linear algebra.
z, Z4, Z5, Z6, Z7, Z8 = sp.symbols("z Z4 Z5 Z6 Z7 Z8")
f = z**5 / (1 + z) ** 3
assert f.diff(z) != 0 and (f / z**7).diff(z) != 0
for i, j, k, l in [(Z4, Z5, Z6, Z7), (Z4, Z6, Z5, Z7), (Z4, Z7, Z5, Z6)]:
    J = sp.Matrix([i / j, k / l, Z8]).jacobian([i, j, k, l, Z8])
    assert J.rank() == 3
print("Frame check: both tied entries vary, three independent directions at each split")
