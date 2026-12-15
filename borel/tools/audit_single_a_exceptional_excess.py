"""Single A3, A4, A6, A7 Levi restrictions from two independent root models."""

from collections import Counter, deque
from itertools import combinations
from math import lcm

import sympy as sp

from audit_affine_branching_certificates import cartan
from audit_a2_product_exceptional import opposition
from audit_single_a_branching import chain_paths, packet_table
from check_euclidean_fiber_packets import chain_subsets, exceptional_roots, packets


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def negative(weight):
    return tuple(-v for v in weight)


def dual(character):
    return Counter({negative(weight): n for weight, n in character.items()})


def coordinates(matrix, chain):
    table = packet_table(matrix, chain)
    rank = len(chain)
    rows = [tuple(int(j == i) for j in range(rank)) for i in range(rank)]
    return [Counter({u: n for (w, u), n in table.items() if w == label})
            for label in [(0,)*rank, *rows]]


def central_normal(weights, affine):
    base = next(iter(weights))
    rows = [add(w, negative(base)) if affine else w for w in weights]
    normals = sp.Matrix(rows).nullspace()
    assert len(normals) == 1
    vector = normals[0]
    multiplier = lcm(*(int(a.q) for a in vector))
    return tuple(int(multiplier * a) for a in vector)


def residual(packets_by_degree):
    answer = packets_by_degree[0].copy()
    for u, j in packets_by_degree[1].items():
        for v, k in packets_by_degree[-1].items():
            answer[add(u, v)] -= j*k
    return Counter({u: n for u,n in answer.items() if n})


def normalized_polynomial(character, z):
    if not character:
        return sp.Integer(0)
    shift = tuple(min(u[i] for u in character) for i in range(len(z)))
    return sum(c*sp.prod(v**(a-b) for v,a,b in zip(z,w,shift)) for w,c in character.items())


def check_central_derivative(packets_by_degree, chain_rank, expected_vanishes):
    """Certify the free central direction in the Cartan torus on each chain."""
    p = packets_by_degree[2]
    eta = central_normal(p, affine=(chain_rank == 4))
    z = sp.symbols("z:"+str(len(eta)))
    derivative = {u: c*sum(i*j for i,j in zip(eta,u)) for u,c in residual(packets_by_degree).items()}
    derivative = {u:c for u,c in derivative.items() if c}
    polys = [normalized_polynomial(p,z)]
    if chain_rank == 4:
        polys.append(normalized_polynomial(packets_by_degree[3],z))
    # Clearing monomials is harmless after algebraically imposing that the
    # central coordinates are units. The compared central zero ideals are
    # reduced, as proved by the torus parametrizations in the accompanying note.
    aux = sp.Symbol("inverse")
    basis = sp.groebner([aux*sp.prod(z)-1, *polys], aux, *z, domain=sp.QQ)
    remainder = basis.reduce(normalized_polynomial(derivative,z))[1]
    assert (remainder == 0) == expected_vanishes


def shape(data, ambient_rank, chain_rank):
    total = [sum(entry.values()) for entry in data[1:]]
    if chain_rank == 3:
        expect = {6:[4,4,4], 7:[8,6,8], 8:[16,10,16]}[ambient_rank]
        assert total == expect and data[2] == dual(data[2])
        assert sp.Matrix(list(data[2])).rank() == total[1]//2
        assert all(n == 1 for n in data[2].values())
    elif chain_rank == 4:
        expect = {6:[1,2,2,1], 7:[4,3,3,4], 8:[10,5,5,10]}[ambient_rank]
        assert total == expect and data[2] == dual(data[3])
        assert all(n == 1 for n in data[2].values())
        if ambient_rank < 8:
            assert sp.Matrix(list(data[2])).rank() == ambient_rank-4
        else:
            weights = list(data[2])
            assert sp.Matrix(weights).rank() == 4
            assert all(sum(coords) == 0 for coords in zip(*weights))
            pairs = Counter(add(u,v) for u,v in combinations(weights,2))
            assert data[1] in (pairs, dual(pairs)) and data[4] == dual(data[1])
            assert data[0] == Counter(add(u,negative(v)) for u in weights for v in weights if u != v)
    else:
        assert sum(data[3].values()) == 1


def check_regular_witnesses():
    u, v, b, k, z = sp.symbols("u v b k z")
    trace = z**2 + z**-2
    e7 = k*b + (1-trace**2)*u*v + trace**2-3
    variables = (k,b,u,v,z)
    origin = {k:0,b:0,u:0,v:0,z:1}
    assert all(e7.diff(w).subs(origin) == 0 for w in variables)
    # At z=1 and a stationary point the logarithmic and ordinary Hessians agree.
    assert sp.hessian(e7,variables).subs(origin).det() == 288
    a, b, c, d, p, q = sp.symbols("a b c d p q")
    e8 = p*a + q*d + a*d - b*c-2
    variables = (p,q,a,d,b,c)
    assert sp.hessian(e8,variables).det() == -1


def check_weyl_transfers(matrix, paths):
    """Conjugate each standard chain to the seed by actual parabolic longest elements."""
    expected = {frozenset(path) for path in paths}
    seed = min(expected, key=lambda subset: sorted(subset))
    reached = {seed}
    queue = deque([seed])
    while queue:
        nodes = queue.popleft()
        for i in set(range(len(matrix)))-nodes:
            perm = opposition(matrix, nodes | {i})
            image = frozenset(perm[n] for n in nodes)
            if image not in reached:
                reached.add(image)
                queue.append(image)
    assert reached == expected


def run():
    check_regular_witnesses()
    for n in (6,7,8):
        matrix = cartan("E"+str(n))
        roots = exceptional_roots(n)
        for chain_rank in (3,4,6,7):
            if chain_rank >= n:
                continue
            count = 0
            paths = list(chain_paths(matrix,chain_rank))
            if chain_rank in (3,4):
                check_weyl_transfers(matrix, paths)
            for path in paths:
                data = coordinates(matrix,path)
                shape(data,n,chain_rank)
                if n < 8 and chain_rank in (3,4):
                    check_central_derivative(data,chain_rank,n == 6 or chain_rank == 4)
                count += 1
            # The independent E8 Euclidean root model uses a fresh positive
            # system and orthogonal projections, with no Bourbaki paths here.
            euclidean_paths = list(chain_subsets(roots,n,chain_rank))
            assert len(euclidean_paths) == count
            for path in euclidean_paths:
                shape(packets(roots,path),n,chain_rank)
            print(f"E{n}: {count} standard A{chain_rank} chains checked in both root models.")


if __name__ == "__main__":
    run()
