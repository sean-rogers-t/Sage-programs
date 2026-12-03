"""Verify the single-A2 branching theorem by exact simple-root arithmetic.

This reconstructs the Laurent polynomial after the SL3 trace coordinates
are eliminated, for every standard edge. It uses no exceptional branching
tables. The Hessian test at the central identity is independent of the
uncancelled highest-weight witness in the proof.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations

from sympy import Matrix

from audit_affine_branching_certificates import cartan


@lru_cache(maxsize=None)
def roots_in_simple_coordinates(matrix):
    rank = len(matrix)
    basis = [tuple(int(j == i) for j in range(rank)) for i in range(rank)]
    roots = set(basis)
    pending = list(basis)
    while pending:
        root = pending.pop()
        for node, row in enumerate(matrix):
            label = sum(a * b for a, b in zip(row, root))
            reflected = list(root)
            reflected[node] -= label
            reflected = tuple(reflected)
            if reflected not in roots:
                roots.add(reflected)
                pending.append(reflected)
    return sorted(roots)


def packet_table(matrix, edge):
    rank = len(matrix)
    omitted = [i for i in range(rank) if i not in edge]
    table = Counter()
    for root in roots_in_simple_coordinates(matrix):
        center = tuple(root[i] for i in omitted)
        if not any(center):
            continue
        weight = tuple(sum(a*b for a, b in zip(matrix[node], root))
                       for node in edge)
        table[weight, center] += 1
    return table


def check_edge(matrix, edge):
    s = len(matrix) - 2
    table = packet_table(matrix, edge)
    standard = {(1, 0), (-1, 1), (0, -1)}
    dual = {(-i, -j) for i, j in standard}
    assert {weight for weight, _ in table} <= standard | dual | {(0, 0)}
    def packet(weight):
        return Counter({u: c for (w, u), c in table.items() if w == weight})
    along_x = packet((1, 0))
    along_y = packet((0, 1))
    assert all(packet(w) == along_x for w in standard)
    assert all(packet(w) == along_y for w in dual)
    assert along_y == Counter({tuple(-v for v in u): c for u, c in along_x.items()})
    perpendicular = packet((0, 0))
    polynomial = perpendicular.copy()
    for u, m in along_x.items():
        for v, n in along_y.items():
            polynomial[tuple(a+b for a, b in zip(u, v))] -= m*n
    support = [w for w, c in polynomial.items() if any(w) and c]
    support_rank = Matrix(support).rank() if support else 0
    hessian = Matrix(s, s, lambda i, j: sum(polynomial[w]*w[i]*w[j] for w in support))
    return (sum(perpendicular.values()), sum(along_x.values()), len(support),
            support_rank, hessian.rank(), hessian.is_negative_definite)


def check_equal_central_characters():
    """Test the two full restricted characters against original root monomials."""
    from fractions import Fraction as F

    def adjoint_trace(kind, diagonal):
        roots = []
        for i, j in combinations(range(5), 2):
            for a in (1, -1):
                for b in (1, -1):
                    roots.append(tuple((a if l == i else b if l == j else 0)
                                       for l in range(5)))
        end = 1 if kind == "B" else 2
        for i in range(5):
            for a in (end, -end):
                roots.append(tuple(a if l == i else 0 for l in range(5)))
        block_size = 4 if kind == "B" else 3
        grades = Counter(sum(root[:block_size]) for root in roots)
        grades[0] += 5
        assert grades == {0: 19, 1: 12, -1: 12, 2: 6, -2: 6}
        value = F(5)
        for root in roots:
            term = F(1)
            for c, power in zip(diagonal, root):
                term *= c**power
            value += term
        return value

    for z in (F(3, 2), F(7), F(-2, 5)):
        sl4 = (F(2), F(3), F(5), F(1,30))
        x, y, v = sum(sl4), sum(a*b for a,b in combinations(sl4,2)), sum(1/a for a in sl4)
        t0 = F(11, 3)
        w = (t0+1/t0)**2 - 1
        b_diag = tuple(z*a for a in sl4) + (t0**2,)
        assert adjoint_trace("B", b_diag) == (
            x*v + w + w*(z*x+v/z) + (z*z+z**-2)*y)
        sl3 = (F(3), F(5,2), F(2,15))
        x, y = sum(sl3), sum(1/a for a in sl3)
        sp4 = (F(5,3), F(7,2))
        paired = sp4 + tuple(1/a for a in sp4)
        t = sum(paired)
        v2 = sum(a*b for a,b in combinations(paired,2))-1
        c_diag = tuple(z*a for a in sl3) + sp4
        assert adjoint_trace("C", c_diag) == (
            x*y + t*t-v2-1 + t*(z*x+y/z) + z*z*(x*x-y) + z**-2*(y*y-x))
    print("B5/C5: identical primitive central grades and both full character formulas verified.")


def chain_paths(matrix, length):
    """One ordered traversal for every connected type A subdiagram."""
    def extend(path):
        if len(path) == length:
            if path[0] < path[-1]:
                yield tuple(path)
            return
        for node, entry in enumerate(matrix[path[-1]]):
            if entry == -1 and node not in path:
                yield from extend(path+[node])
    for start in range(len(matrix)):
        yield from extend([start])


def check_a5_packets():
    signatures = {
        "E6": {(0, 2, 0): 1},
        "E7": {(3, 0, 3): 1, (1, 2, 1): 2},
        "E8": {(3, 2, 3): 4},
    }
    for kind, expected in signatures.items():
        matrix = cartan(kind)
        s = len(matrix)-5
        found = Counter()
        for chain in chain_paths(matrix, 5):
            table = packet_table(matrix, chain)
            def weights(i):
                highest = tuple(int(j == i) for j in range(5))
                return [nu for (w,nu), coefficient in table.items()
                        if w == highest for _ in range(coefficient)]
            first, middle, last = (weights(i) for i in (1, 2, 3))
            signature = tuple(map(len, (first, middle, last)))
            found[signature] += 1
            reverse = lambda nu: tuple(-u for u in nu)
            assert set(map(reverse, first)) == set(last)
            if len(first) == 1:
                assert kind == "E7"
                continue
            basis = []
            if first:
                assert len(first) == 3 and all(sum(col) == 0 for col in zip(*first))
                basis.extend(first[:2])
            if middle:
                assert len(middle) == 2 and middle[0] == reverse(middle[1])
                basis.append(middle[0])
            assert len(basis) == s and Matrix(basis).rank() == s
            if kind == "E7":
                assert sorted(i+1 for i in chain) == [2, 4, 5, 6, 7]
        assert found == expected
        print(f"{kind}: all {sum(found.values())} standard A5 restrictions verified, "
              f"including the ranks and signs of all interior packets.")


def run():
    check_a5_packets()
    check_equal_central_characters()
    # The coordinate basis on the center depends on the edge. The inertia,
    # support rank and the number of root weights have invariant meanings.
    wanted = {"E6": (12, 9), "E7": (30, 15), "E8": (72, 27)}
    for kind, counts in wanted.items():
        matrix = cartan(kind)
        rank = len(matrix)
        edges = [(i,j) for i,j in combinations(range(rank),2) if matrix[i][j] == -1]
        records = [check_edge(matrix, edge) for edge in edges]
        assert all(rec[:2] == counts for rec in records)
        assert all(rec[3:] == (rank-2, rank-2, True) for rec in records)
        assert len(set(records)) == 1
        p,d,size,_,_,_ = records[0]
        print(f"{kind}: {len(edges)} edges, perpendicular roots {p}, "
              f"standard packets {d}, nonconstant support size {size}, "
              f"negative-definite Hessian rank {rank-2}.")

if __name__ == "__main__":
    run()

