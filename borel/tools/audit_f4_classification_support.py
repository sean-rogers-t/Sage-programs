"""Additional checks, standalone Python. No project formulas imported.

Use the actual positive roots to find two transverse edges of the
homogeneous Cauchy-Binet coefficient sum for every support. Interior
integral costs on their normal cones obstruct every nontrivial power.
"""
from itertools import combinations, product
from math import gcd, prod
from functools import reduce


def roots():
    """Twice the positive roots in Euclidean coordinates."""
    for i in range(4):
        yield tuple(2*int(j == i) for j in range(4))
        for k in range(i+1, 4):
            for s in (-1, 1):
                yield tuple(2*(int(j == i)+s*int(j == k)) for j in range(4))
    for signs in product((-1, 1), repeat=3):
        yield (1,)+signs


def coordinates(v):
    x, y, z, t = v  # twice the Euclidean coordinates
    a = x+y
    b = a+x+z
    c = b+x+t
    d = 2*x
    assert (a | b | c | d) % 2 == 0 and min(a,b,c,d) >= 0
    return a//2, b//2, c//2, d//2


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in rows[1:]])
               for i, a in enumerate(rows[0]) if a)


def score(v, p):
    return sum(x*y for x,y in zip(v,p))


def pair_rank(a, b):
    minors = [a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(4), 2)]
    return reduce(gcd, minors)


def witnesses(support, weights):
    layer = [v for v in map(coordinates, roots()) if sum(v[i] for i in support) == 1]
    all_points, certain_points = set(), set()
    for triple in combinations(layer, 3):
        vec = tuple(det(triple+(weights[i],)) for i in support)
        if not any(vec):
            continue
        exponent = tuple(map(sum, zip(*triple)))
        all_points.add(exponent)
        if min(vec) >= 0 or max(vec) <= 0:
            certain_points.add(exponent)
    found = {}
    # Include negative inactive costs and use the restricted determinant.
    choices = [range(1,5) if i in support else (-1,1,-2,2) for i in range(4)]
    for cost in product(*choices):
        scores = {v:score(v,cost) for v in all_points}
        ends = sorted(v for v in all_points if scores[v] == min(scores.values()))
        if len(ends) != 2 or not set(ends) <= certain_points:
            continue
        delta = tuple(y-x for x,y in zip(*ends))
        for old in found:
            if pair_rank(old, delta) == 1:
                return (found[old], old), (cost, delta)
        found[delta] = cost
    raise ArithmeticError((support, found))


def main():
    assert len(set(roots())) == 24
    weights = list(map(coordinates, [(2,2,0,0), (4,2,2,0), (3,1,1,1), (2,0,0,0)]))
    assert abs(det(weights)) == 1
    for k in (2,3,4):
        for S in combinations(range(4), k):
            code = ''.join(str(i+1) for i in S)
            w1, w2 = witnesses(S, weights)
            print(code, *w1, *w2)
            for cost, delta in w1, w2:
                assert score(cost, delta) == 0
                assert sum(delta[i] for i in S) == 0
                assert reduce(gcd, delta) == 1
                if code == '13':
                    assert cost[1] != 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
