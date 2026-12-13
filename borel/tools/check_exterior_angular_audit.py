"""Independent rational fiber and small root-system checks. Run with sage -python."""

from itertools import combinations, product
from math import comb, gcd

from sage.all import (
    QQ,
    ZZ,
    CartanMatrix,
    PolynomialRing,
    WeylCharacterRing,
    matrix,
    prod,
    vector,
)


def e(x, j):
    return sum(prod(t) for t in combinations(x, j))


def lengths(I, J, splits):
    """Partition the fiber into disjoint pieces before Gröbner elimination."""
    R = I.ring()
    length = I.vector_space_dimension()
    if not length:
        return 0, 0
    if not splits:
        return length, (I + R.ideal(I.reduce(J))).vector_space_dimension()
    a, b = splits[0]
    assert I.reduce(a * b) == 0
    assert (I + R.ideal([a, b])).vector_space_dimension() == 0
    pieces = [lengths(I + R.ideal(c), J, splits[1:]) for c in (a, b)]
    return tuple(sum(pair) for pair in zip(*pieces))


def fiber(n, s, special, last, angular):
    R = PolynomialRing(QQ, "x", n)
    x = [R.one(), *R.gens()[:-1]] if angular else list(R.gens())
    point = [1] * (n - 2) + [special, QQ(last)]
    at = dict(zip(x[1:], point[1:])) if angular else dict(zip(x, point))
    terms = []
    for S in combinations(range(n), s):
        v = vector(QQ, [int(i in S) for i in range(n)])
        if not angular:
            v = vector(QQ, [u - v[-1] for u in v[:-1]])
        terms.append((v, prod(x[i] for i in S)))
    P = sum(f * v for v, f in terms)
    y = P.subs(at)
    A = sum(f * v.column() * v.row() for v, f in terms)
    kernel = A.subs(at).change_ring(QQ).kernel()
    assert kernel.dimension() == 1
    k = kernel.basis()[0]
    assert sum(f.subs(at) * v.dot_product(k) ** 3 for v, f in terms)

    degree = sum((-1) ** j * comb(n, j) * (s - j) ** (n - 1) for j in range(s))
    if angular:
        # Every toric boundary point is on a lower or upper facet.
        assert all(y) and all(s * c != sum(y) for c in y)
        I = R.ideal(
            [y[0] * P[i] - P[0] * y[i] for i in range(1, n)]
            + [R.gens()[-1] * prod(x) - 1]
        )
        expected = (degree, 1)
    else:
        I = R.ideal(list(P - y) + [prod(x) - prod(point)])
        expected = (n * degree, gcd(n, s) * (1 + int(2 * s == n)))
    splits = []
    for i, j in combinations(range(n - 2), 2):
        rest = [x[h] for h in range(n) if h not in (i, j)]
        splits.append((x[i] - x[j], e(rest, s - 1)))
    result = lengths(I, A.det(), splits)
    assert result == expected
    print("angular" if angular else "affine", n, s, result, flush=True)


def support(typ, coords):
    W = WeylCharacterRing(typ, style="coroots")
    coroots = list(W.space().simple_coroots())
    weights = {
        tuple(ZZ(m.inner_product(c)) for c in coroots): a
        for m, a in W(*coords).weight_multiplicities().items()
    }
    r = len(coords)
    weights.pop((0,) * r, None)
    A = matrix(ZZ, list(weights))

    # A monomial linear part fixes every weight line. In a weight basis
    # single out diagonal entries forced equal by all the remaining weights.
    basis = A.matrix_from_rows(list(A.pivot_rows()))
    B = A * basis.change_ring(QQ).inverse()
    graph = [{i} for i in range(r)]
    for row in B:
        support = {i for i, a in enumerate(row) if a}
        for i in support:
            graph[i].update(support)
    for k in range(r):
        for i in range(r):
            if k in graph[i]:
                graph[i].update(graph[k])
    vector_cases = {
        "A3": [2], "B2": [1, 2], "B3": [1], "C3": [1], "D4": [1, 3, 4]
    }
    split = sum(coords) == 1 and coords.index(1) + 1 in vector_cases.get(typ, [])
    assert all(len(c) == (1 if split else r) for c in graph)
    if split:
        assert A.nrows() == 2 * r and set(weights.values()) == {1}
        return

    # Test inversion directly. A translation taking the value -1 on
    # every weight exists iff every integral relation has even sum.
    M = matrix(ZZ, [list(m) + [1] for m in weights] + [[0] * r + [2]])
    even = M.hermite_form(include_zero_rows=False)[r, r] == 2
    dual = all(weights.get(tuple(-a for a in m)) == v for m, v in weights.items())
    root_coords = CartanMatrix(typ).change_ring(QQ).inverse() * vector(QQ, coords)
    assert (dual and even) == (dual and any(c not in ZZ for c in root_coords))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n, s, last in [
        (4, 2, "-4/5"), (5, 2, "-5/3"), (6, 2, "-18/7"), (6, 3, "-7/8")
    ]:
        fiber(n, s, 2, last, True)
    for row in [(5, 2, 1, "-2/3"), (6, 2, 1, "-1/2"), (6, 3, 2, "-1/2")]:
        fiber(*row, False)
    count = 0
    for typ in ["A2", "A3", "A4", "B2", "B3", "C3", "D4", "F4", "G2"]:
        bound = 2 if typ == "F4" else 3
        for coords in product(range(bound + 1), repeat=int(typ[-1])):
            if 1 <= sum(coords) <= bound:
                support(typ, coords)
                count += 1
    print("Representations checked", count)


if __name__ == "__main__":
    main()
