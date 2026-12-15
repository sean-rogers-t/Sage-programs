"""Independently check the exceptional A2 and A5 branching in the Euclidean E8 model.

All vectors are twice the conventional Euclidean roots. A positive system
is obtained by lexicographic order, independently of Bourbaki node numbers.
The output groups standard Levi subsets by their root-packet signatures.
"""
from collections import Counter
from itertools import combinations, product

from sympy import Matrix


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def exceptional_roots(rank):
    roots = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            vec = [0]*8
            vec[i], vec[j] = a, b
            roots.add(tuple(vec))
    roots.update(v for v in product((-1, 1), repeat=8) if v.count(-1) % 2 == 0)
    if rank == 7:
        roots = {v for v in roots if v[6] == v[7]}
    if rank == 6:
        roots = {v for v in roots if v[6]+v[7] == 0 and sum(v[:6])-v[6]-v[7] == 0}
    assert len(roots) == {6: 72, 7: 126, 8: 240}[rank]
    assert all(dot(v, v) == 8 for v in roots)
    return roots


def chain_subsets(roots, n, length):
    positive = {v for v in roots if v > (0,)*8}
    decomposable = {plus(a, b) for a in positive for b in positive}
    simples = sorted(positive - decomposable)
    assert len(simples) == n
    for subset in combinations(simples, length):
        neighbors = {x: [v for v in subset if dot(x, v) == -4] for x in subset}
        ends = [x for x in subset if len(neighbors[x]) == 1]
        if len(ends) != 2 or any(len(adj) not in (1, 2) for adj in neighbors.values()):
            continue
        chain = [min(ends)]
        while True:
            left = [v for v in neighbors[chain[-1]] if v not in chain]
            if not left:
                break
            chain.append(left[0])
        if len(chain) == length:
            yield chain


def packets(roots, chain):
    # Applying m times the orthogonal projection to the central real space
    # keeps integer labels. This injective rescaling preserves lattice
    # relations, up to the finite torus covers used in the proof.
    m = len(chain)+1
    packets_by_index = [Counter() for _ in range(m)]
    for root in roots:
        dynkin = [dot(root, a)//4 for a in chain]
        proj_coeff = [sum(min(i, j)*(m-max(i, j))*dynkin[j-1]
                          for j in range(1, m)) for i in range(1, m)]
        weight = tuple(m*entry - sum(k*a[h] for k, a in zip(proj_coeff, chain))
                       for h, entry in enumerate(root))
        if not any(weight) or min(dynkin) < 0:
            continue
        assert sum(dynkin) <= 1
        index = dynkin.index(1)+1 if 1 in dynkin else 0
        packets_by_index[index][weight] += 1
    return packets_by_index


def check_a2(n, weights):
    const, left, right = weights
    assert right == Counter({neg(k): v for k, v in left.items()})
    reduced = const.copy()
    for a, count_a in left.items():
        for b, count_b in right.items():
            reduced[plus(a, b)] -= count_a*count_b
    nonconstant = {k: v for k, v in reduced.items() if any(k) and v}
    assert all(v < 0 for v in nonconstant.values())
    assert Matrix(list(nonconstant)).rank() == n-2
    return len(nonconstant)


def check_a5(n, packets_by_index):
    a, b, c = packets_by_index[2:5]
    assert c == Counter({neg(k): v for k, v in a.items()})
    assert all(v == 1 for v in (*a.values(), *b.values(), *c.values()))
    if len(a) == 1:
        return "unit"
    if a:
        assert len(a) == 3
        assert all(sum(k[j] for k in a) == 0 for j in range(8))
        assert Matrix(list(a)).rank() == 2
    if b:
        assert len(b) == 2 and set(b) == {neg(k) for k in b}
    assert Matrix([*a, *b]).rank() == n-5
    assert 2*bool(a) + bool(b) == n-5
    return f"excess {8-n}"


def main():
    for n in (6, 7, 8):
        roots = exceptional_roots(n)
        a2 = Counter(check_a2(n, packets(roots, chain))
                     for chain in chain_subsets(roots, n, 2))
        a5 = Counter(check_a5(n, packets(roots, chain))
                     for chain in chain_subsets(roots, n, 5))
        assert a2 == {{6: 48, 7: 120, 8: 342}[n]: n-1}
        expected = {6: {"excess 2": 1}, 7: {"unit": 2, "excess 1": 1},
                    8: {"excess 0": 4}}[n]
        assert a5 == expected, (n, a5)
        print(f"E{n}: A2 residual support {dict(a2)}; A5 standard subsets {dict(a5)}")


if __name__ == "__main__":
    main()

