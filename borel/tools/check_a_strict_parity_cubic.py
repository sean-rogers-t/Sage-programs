"""Exact finite checks for the real cubic contact obstruction.

From borel run python tools/check_a_strict_parity_cubic.py.
The proof is in A_STRICT_PARITY_CUBIC.md. These checks use ordinary
letter increments and Jacobi--Trudi, not the alternant column proof.
"""

from collections import Counter
from itertools import combinations, product
from math import prod

import sympy as sp


def multiplicity_bound(gaps, letters):
    """Minimize sum of residual squares by filling the cheapest slots."""
    changes = sum(g % 2 for g in gaps)
    capacities = Counter(letters).values()
    costs = sorted(2 * j + 1 for c in capacities for j in range(c))
    return sum(costs[: len(letters) - changes]) // 2


def multiply(a, b):
    answer = [0] * len(a)
    for i, x in enumerate(a):
        if x:
            for j in range(len(a) - i):
                answer[i + j] += x * b[j]
    return answer


def schur_series(gaps, letters, steps, bound):
    """Integral Taylor coefficients along X_i = letters_i + t steps_i."""
    n = len(letters)
    shape = [sum(g - 1 for g in gaps[i:]) for i in range(n)]
    top = shape[0] + n - 1
    zero = [0] * (bound + 1)
    one = [1] + zero[1:]
    h = [one] + [zero] * top
    for x, dx in zip(letters, steps):
        for j in range(1, top + 1):
            h[j] = [
                c + x * h[j - 1][i] + (dx * h[j - 1][i - 1] if i else 0)
                for i, c in enumerate(h[j])
            ]
    # Subset expansion evaluates det(h_{lambda_i-i+j}) modulo t^(bound+1).
    table = {0: one}
    for i, offset in enumerate(shape):
        next_row = {}
        for mask, acc in table.items():
            for j in range(n):
                if (mask >> j) & 1 or offset - i + j < 0:
                    continue
                sign = (-1) ** ((mask >> j).bit_count())
                term = multiply(acc, h[offset - i + j])
                key = mask | (1 << j)
                prior = next_row.get(key, zero)
                next_row[key] = [a + sign * b for a, b in zip(prior, term)]
        table = next_row
    return table[(1 << n) - 1]


def test_multiplicities():
    totals = Counter()
    for n in range(2, 7):
        patterns = {(1,) * p + (-1,) * (n - p) for p in range(1, n)}
        patterns.add(tuple((-1) ** j * (1 + j // 2) for j in range(n)))
        patterns.add((1, 1, -1, -1, 2, -3)[:n])
        patterns.add(tuple(range(1, n + 1)))
        for gaps in product((2, 3), repeat=n - 1):
            for letters in sorted(patterns):
                bound = multiplicity_bound(gaps, letters)
                # Any one nonzero coefficient gives the desired upper bound.
                coeffs = schur_series(gaps, letters, [3**i for i in range(n)], bound)
                assert any(coeffs), (gaps, letters, bound)
                order = next(i for i, c in enumerate(coeffs) if c)
                totals[order] += 1
                if set(gaps) == {2}:
                    # The staircase Schur polynomial equals prod_{i<j}(X_i+X_j).
                    expected = [1] + [0] * bound
                    for i, j in combinations(range(n), 2):
                        factor = [letters[i] + letters[j], 3**i + 3**j]
                        expected = multiply(expected, (factor + [0] * bound)[:bound+1])
                    assert expected == coeffs
    assert totals[3] and totals[4] and totals[9]
    return totals



def test_alternant_lemma():
    X, Y, Z, a, b, c, u, m = sp.symbols("X Y Z a b c u m")
    numerator = sp.Poly(
        (X - Y) * (a * X + b * Y + u * Z)
        * (b * X + a * Y + u * Z) * (c * (X + Y) + m * Z), X, Y, Z
    )
    assert numerator.coeff_monomial(X**4) == a*b*c
    assert sp.expand(numerator.coeff_monomial(X**3 * Y) - c*(a*a+b*b)) == 0
    assert numerator.coeff_monomial(X**3 * Z).subs(c, 0) == a*b*m
    cross = numerator.coeff_monomial(X**2 * Y * Z).subs(c, 0)
    assert sp.expand(cross - m*(a*a+b*b-a*b)) == 0

    # The corank-two triangle relations really need a second argument at four.
    for count in range(4, 11):
        edges = list(combinations(range(count), 2))
        triangles = list(combinations(range(count), 3))
        matrix = sp.Matrix([[int(set(e) <= set(t)) for e in edges] for t in triangles])
        if count == 4:
            assert matrix.rank() == 4 and len(edges) == 6
            rows = sp.Matrix([[int(i in e) for e in edges] for i in range(count)])
            assert matrix.col_join(rows).rank() == 4
            v = sp.symbols("v0:3")
            test = sp.Matrix([[x**i for x in v] for i in range(3)]).det()
            assert sp.expand(test - prod(v[j]-v[i] for i, j in combinations(range(3), 2))) == 0
        else:
            assert matrix.rank() == len(edges)


def test_quadratic_obstruction():
    x, y, a, b = sp.symbols("x y a b")
    f = x*y*(x-y)
    quad = a*sp.diff(f, x) + b*sp.diff(f, y)
    assert sp.expand(sp.hessian(quad, (x, y)).det() + 4*(a*a-a*b+b*b)) == 0
    # A repeated real factor would genuinely break the conclusion.
    assert sp.hessian(sp.diff(x*x*y, y), (x, y)).det() == 0

    # Quadratic critical values are rational even with a moving kernel.
    # Here the kernel is fixed and the affine system has a free coordinate.
    n, p = sp.symbols("n p")
    value = n * (x*x + 2*x*y + y*y) + p * (x+y)
    translated = sp.expand(value.subs(x, -p/(2*n) - y))
    assert sp.simplify(translated + p*p/(4*n)) == 0

    # Three simple directions with b = (t,1,-1-t), weights all one.
    t = sp.symbols("t", positive=True)
    support = 3 * (t*(1+t))**sp.Rational(1, 3)
    assert sp.limit(support, t, 0, dir="+") == 0
    assert sp.limit(sp.diff(support, t), t, 0, dir="+") == sp.oo


if __name__ == "__main__":
    test_alternant_lemma()
    test_quadratic_obstruction()
    counts = test_multiplicities()
    print("Jacobi-Trudi configurations", sum(counts.values()))
    print("Observed orders", dict(sorted(counts.items())))
    print("Quartic coefficients, rank and support checks passed")
