"""Independent root and polynomial checks for ADJOINT_COEFFICIENT_CONTROLS.md.

Run with Python 3 and SymPy. The checks verify coefficient data, Schubert-free
root reflection counts, and unit exclusions. Arbitrary-rank geometric results
are proved in the note, independently of these finite computations.
"""
from collections import Counter, deque
from itertools import combinations, product

from sympy import Matrix, diff, groebner, symbols


def exceptional_branch(rank):
    """Dominant weights of the omitted-node-two grading, with orbit sizes."""
    edges = [(1, 3), (2, 4), (3, 4)] + list(zip(range(4, rank), range(5, rank + 1)))
    cartan = [[2 * (i == j) - int((i + 1, j + 1) in edges or (j + 1, i + 1) in edges)
               for j in range(rank)] for i in range(rank)]
    simples = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
    roots = set(simples)
    todo = deque(simples)

    def labels(root):
        return tuple(sum(a*b for a, b in zip(row, root)) for row in cartan)

    def reflection(root, index):
        new_root = list(root)
        new_root[index] -= labels(root)[index]
        return tuple(new_root)

    while todo:
        root = todo.popleft()
        for i in range(rank):
            candidate = reflection(root, i)
            if candidate not in roots:
                roots.add(candidate)
                todo.append(candidate)
    assert len(roots) == {6: 72, 7: 126, 8: 240}[rank]
    chain = [i for i in range(rank) if i != 1]
    expected = {6: {-2: 0, -1: 3, 1: 3, 2: 0},
                7: {-2: 6, -1: 3, 1: 4, 2: 1},
                8: {-3: 1, -2: 6, -1: 3, 1: 5, 2: 2, 3: 7}}[rank]
    found = {}
    for charge, fundamental in expected.items():
        layer = {v for v in roots if v[1] == charge}
        dominant = [v for v in layer if min(labels(v)[i] for i in chain) >= 0]
        assert len(dominant) == 1
        highest = dominant[0]
        actual = [labels(highest)[i] for i in chain]
        assert actual == [int(i+1 == fundamental) for i in range(rank-1)]
        orbit = {highest}
        todo = deque([highest])
        while todo:
            v = todo.popleft()
            for i in chain:
                w = reflection(v, i)
                if w not in orbit:
                    orbit.add(w)
                    todo.append(w)
        assert orbit == layer
        found[charge] = len(orbit)
    assert len(roots) == rank * (rank-1) + sum(found.values())
    return found


def classical_central_shadow(family, block, rank=5):
    """Restrict all ambient adjoint roots and the Cartan to the central cocharacter."""
    h = (1,) * block + (0,) * (rank-block)
    mult = Counter({0: rank})
    for i, j in combinations(range(rank), 2):
        for a, b in product((-1, 1), repeat=2):
            mult[a*h[i] + b*h[j]] += 1
    for entry in h:
        for sign in (-1, 1):
            mult[sign * entry * (1 if family == "B" else 2)] += 1
    return mult


def rank_one_scheme_controls():
    z, x, x1, x2, x3, x4, x5, c = symbols("z x x1 x2 x3 x4 x5 c")
    variables = [x1, x2, x3, x4, x5, z]
    phi = x1*x5 + z**2 + z**(-2) + (z+1/z)*x3
    gradient = [diff(phi, v) for v in variables[:-1]] + [z*phi.diff(z)]
    jacobian = Matrix([[diff(g, v)* (z if v == z else 1) for v in variables]
                       for g in gradient])
    # At either root of z^2+1, the end block and (x3,z) are units; x2,x4 vanish from the matrix.
    from sympy import I
    for zz in (I, -I):
        sample = {z: zz, x1: 0, x5: 0, x3: c/(2*zz)}
        assert [g.subs(sample).simplify() for g in gradient] == [0, 0, 0, 0, 0, c]
        assert jacobian.subs(sample).rank() == 4
    # A repeated coefficient root over a nonzero generic target must contribute no scheme.
    # b=(z-1)^2 gives actual equations b=0 and D(b)*x=c.
    from sympy import QQ
    base = QQ.frac_field(c)
    test = groebner([(z-1)**2, 2*z*(z-1)*x-c], x, z, domain=base)
    assert list(test) == [1]


if __name__ == "__main__":
    for n in (6, 7, 8):
        print("E", n, " fixed-charge dimensions ", exceptional_branch(n), sep="")
    shadow = Counter({0: 19, 1: 12, -1: 12, 2: 6, -2: 6})
    assert classical_central_shadow("B", 4) == classical_central_shadow("C", 3) == shadow
    print("B5 and C5 shadows agree at all five charges, including zero.")
    rank_one_scheme_controls()
    print("Generic Hessian and nonreduced coefficient-root exclusions verified.")

