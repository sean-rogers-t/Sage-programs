"""Exact controls for A_STRICT_DEFORM_HEIGHT.md, using signed Laurent letters."""
from fractions import Fraction
from itertools import combinations, permutations, product


def parity(word):
    return (-1)**sum(x > y for i, x in enumerate(word) for y in word[i+1:])


def order(exponents, growth, signs, b, rows, cols):
    """Expand each Taylor determinant by full permutations, collecting Laurent orders.

    Factorials can be omitted, being nonzero constants common to each jet.
    Interpolation in one slot reduces all higher Taylor columns to the first m.
    """
    m = len(cols)
    terms = []
    for perm in permutations(rows):
        degree = -sum(growth[a]*exponents[i] for a, i in zip(cols, perm))
        coeff = parity(perm)
        for a, i in zip(cols, perm):
            if exponents[i] % 2:
                coeff *= signs[a]
        terms.append((degree, coeff, tuple(exponents[i] for i in perm)))
    best = None
    for jets in product(range(m), repeat=m):
        data = {}
        for degree, coeff, powers in terms:
            for p, k in zip(powers, jets):
                coeff *= p**k
            data[degree] = data.get(degree, 0) + coeff
        for degree, coeff in data.items():
            if coeff:
                val = degree + b*sum(jets)
                best = val if best is None else min(best, val)
    assert best is not None
    return best


def verify(M, w, signs, b, m, strict=True):
    n = len(M)
    assert sum(M) == 0
    assert min(x-y for x, y in zip(M, M[1:])) >= 2
    assert tuple(sorted(w, reverse=True)) == w
    gap = w[m-1] - w[m]
    assert gap > 0
    if strict:
        assert gap*(M[m-1]-M[m]) > (n-2)*b
    all_rows = frozenset(range(n))
    left, right = tuple(range(m)), tuple(range(m, n))
    first, second, total = {}, {}, {}
    for rowset in combinations(range(n), m):
        rows = frozenset(rowset)
        first[rows] = order(M, w, signs, b, rowset, left)
        second[rows] = order(M, w, signs, b, sorted(all_rows-rows), right)
        total[rows] = first[rows] + second[rows]
    for rows, value in total.items():
        for i in all_rows-rows:
            for j in rows:
                other = (rows-{j})|{i}
                diff = M[i]-M[j]
                assert first[rows] - first[other] >= min(w[a]*diff for a in left) - (m-1)*b
                assert second[rows] - second[other] >= min(-w[a]*diff for a in right) - (n-m-1)*b
                if i < m <= j:
                    assert value-total[other] >= gap*diff-(n-2)*b
    winners = {r for r, z in total.items() if z == min(total.values())}
    if strict:
        assert winners == {frozenset(left)}
        prefix = sum(M[:m])-Fraction(m*(n-m), 2)
        assert prefix > 0
    return winners


def main():
    for n in range(3, 201):
        for i in range(1, n):
            height_twice = i*(n-i)
            # Coefficients of each fundamental weight in the endpoint bounds.
            assert height_twice >= i and height_twice >= n-i
    count = 0
    for M, w, b, m in [
        ((6, 2, -1, -7), (12, 0, 0, 0), 5, 1),
        ((6, 2, -1, -7), (0, 0, 0, -12), 5, 3),
        ((8, 4, 1, -3, -10), (6, 6, 0, 0, 0), 5, 2),
        ((8, 4, 1, -3, -10), (7, 6, 6, 0, -1), 5, 3),
    ]:
        for signs in product((-1, 1), repeat=len(w)):
            verify(M, w, signs, b, m)
            count += 1
    # The omitted leading row 4 leaves two odd rows and incurs one jet of cost 3.
    # Its first term is nonconstant. Row 1 has no jet cost, with a nonzero
    # constant term, so the two leading summands do not cancel.
    winners = verify((4, 1, -5), (1, 0, 0), (1, 1, -1), 3, 1, strict=False)
    assert winners == {frozenset([0]), frozenset([1])}
    print("Height bound, %d exact exchanges and one tied negative control passed." % count)


if __name__ == "__main__":
    main()
