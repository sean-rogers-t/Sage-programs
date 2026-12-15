"""Exact controls for regular orthogonal block counts. Run with sage -python."""

from itertools import combinations, combinations_with_replacement, product
from math import comb, prod

from sage.all import ZZ, identity_matrix, matrix


def additive_derivative(operator, degree, regular):
    """Matrix of the induced additive action on an exterior or symmetric power."""
    choose = combinations if regular else combinations_with_replacement
    subsets = list(choose(range(operator.nrows()), degree))
    index = {subset: i for i, subset in enumerate(subsets)}
    result = matrix(ZZ, len(subsets))
    for column, subset in enumerate(subsets):
        for slot, old in enumerate(subset):
            for new in range(operator.nrows()):
                coefficient = operator[new, old]
                replaced = subset[:slot] + (new,) + subset[slot + 1:]
                if not coefficient or (regular and len(set(replaced)) != degree):
                    continue
                inversions = sum(a > b for i, a in enumerate(replaced)
                                 for b in replaced[i + 1:])
                row = index[tuple(sorted(replaced))]
                result[row, column] += (-1 if regular and inversions % 2 else 1) * coefficient
    return result


def trace_determinant(t, blocks, targets, profile, regular=True):
    p, m, j = profile
    total = matrix(ZZ, [[0]])
    for block, target in zip(blocks, targets):
        # x=u+1/u; (T-x)^2 (x^2-4)=L^2, with no expansion at infinity.
        quartic = matrix(ZZ, [[0, 0, 0, 4*t*t + target*target],
                              [1, 0, 0, -8*t],
                              [0, 1, 0, 4-t*t],
                              [0, 0, 1, 2*t]])
        action = additive_derivative(quartic, block, regular)
        total = (total.tensor_product(identity_matrix(ZZ, action.nrows()))
                 + identity_matrix(ZZ, total.nrows()).tensor_product(action))
    return (((1-j)*t-(p-m))*identity_matrix(ZZ, total.nrows())-total).det()


def degree_from_differences(values):
    degree = -1
    while any(values):
        degree += 1
        values = [b-a for a, b in zip(values, values[1:])]
    return degree


def pole_count(blocks, profile, regular=True):
    p, m, j = profile
    result = 0
    choose = combinations if regular else combinations_with_replacement
    for choice in product(*(choose(range(4), b) for b in blocks)):
        a = sum(letter < 2 for block in choice for letter in block)
        e = [block.count(2)-block.count(3) for block in choice]
        if a != 1-j:
            result += 1
        elif p-m+2*sum(e) == 0:
            result -= 1 if j == 0 else 2 if any(e) else 3
    return result


def main():
    cases = [
        ("D", (4,), (0, 0, 0)), ("D", (1, 3), (0, 0, 0)),
        ("D", (2, 2), (0, 0, 0)), ("D", (1, 1), (2, 0, 1)),
        ("D", (1, 1), (0, 2, 1)), ("D", (1, 1), (2, 2, 0)),
        ("D", (1,), (2, 2, 1)), ("D", (2,), (2, 2, 1)),
        ("D", (1, 2), (2, 0, 1)), ("D", (1, 1), (2, 2, 1)),
        ("B", (2, 1), (1, 0, 0)), ("B", (1, 2), (1, 2, 0)),
        ("B", (2,), (1, 2, 1)), ("B", (1, 1, 1), (1, 0, 0)),
    ]
    for family, blocks, profile in cases:
        targets = (7, 19, 31)[:len(blocks)]
        bound = prod(comb(4, b) for b in blocks)
        values = [trace_determinant(t, blocks, targets, profile)
                  for t in range(bound + 2)]
        actual = degree_from_differences(values)
        expected = pole_count(blocks, profile)
        assert actual == expected, (family, blocks, profile, actual, expected)
        print(f"{family} {blocks}, residual {profile}: exact degree {actual}")
    print(f"All {len(cases)} characteristic-zero checks passed.")
    full_cases = [("B", (3,), (1, 0, 0)), ("D", (4,), (0, 0, 0)),
                  ("B", (1, 2), (1, 2, 1)), ("D", (1, 1), (2, 2, 0)),
                  ("D", (2,), (0, 0, 2))]
    for family, blocks, profile in full_cases:
        targets = (7, 19)[:len(blocks)]
        bound = prod(comb(3+b, 3) for b in blocks)
        values = [trace_determinant(t, blocks, targets, profile, regular=False)
                  for t in range(bound + 2)]
        degree = degree_from_differences(values)
        assert degree == pole_count(blocks, profile, regular=False)
        print(f"{family} {blocks}, residual {profile}: full trace degree {degree}")
    # Independent group isomorphisms preserve both the adjoint map and the
    # whole target-centralizer stratum, including nonregular classes.
    def count_so_even(blocks, m):
        total = 0
        for j in range(m + 1):
            for a in range(m-j+1):
                b = m-j-a
                weight = (1 if a and b else 2 if a or b or m == 0 else 4)
                total += weight * pole_count(blocks, (2*a, 2*b, j), regular=False)
        return total  # the two triality controls below have no collision

    assert count_so_even((4,), 0) == count_so_even((1,), 3) == 54
    assert count_so_even((2, 2), 0) == count_so_even((1, 1), 2)
    print("D4 triality identifies both independent full- and small-Levi counts.")


if __name__ == "__main__":
    main()

