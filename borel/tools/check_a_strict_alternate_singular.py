"""Finite controls for A_STRICT_ALTERNATE_SINGULAR_REVIEW.md.

Run with Python 3 and SymPy. All determinant jets use actual columns.
The examples concern the local lemmas, not a search for competitors.
"""

from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial

import sympy as sp


def nilpotent_orbit(B, columns):
    """Compute the determinant and check all proper slot inequalities."""
    n = B.rows
    assert (B**n).is_zero_matrix
    x = sp.symbols(f"x0:{n}")
    orbits = [[v] for v in columns]
    for basis in orbits:
        while not (B * basis[-1]).is_zero_matrix:
            basis.append(B * basis[-1])
    for length in range(1, n):
        for sub in combinations(range(n), length):
            span = sp.Matrix.hstack(*(v for j in sub for v in orbits[j]))
            assert span.rank() > length
    matrix = sp.Matrix.hstack(
        *(
            sum(
                (v * x[j] ** i / factorial(i) for i, v in enumerate(basis)),
                sp.zeros(n, 1),
            )
            for j, basis in enumerate(orbits)
        )
    )
    det = matrix.det(method="berkowitz").expand()
    assert det != 0
    assert sum(det.diff(u, 2) for u in x) == 0
    return x, matrix, det


def proportional(first, second, variables):
    a, b = (sp.Poly(p, *variables) for p in (first, second))
    assert a.monic() == b.monic()


def check_multiplicities():
    # A double-root component carrying a regular normal. The determinant
    # itself has one pair factor and one linear factor with a repeated entry.
    for n in range(5, 9):
        e = [sp.eye(n)[:, j] for j in range(n)]
        B = e[1] * e[0].T + e[2] * e[1].T
        weights = list(range(1, n - 1))
        last = e[1] - sum(
            (w * v for w, v in zip(weights, e[3:])), sp.zeros(n, 1)
        ) / weights[-1]
        columns = [e[0], e[0]] + [e[1] + u for u in e[3:]] + [last]
        x, matrix, det = nilpotent_orbit(B, columns)
        outside = sum(w * y for w, y in zip(weights, x[2:]))
        linear = outside - sum(weights) * (x[0] + x[1]) / 2
        proportional(det, (x[1] - x[0]) * linear, x)
        normal = linear + (x[1] - x[0]) / 3
        assert len({normal.diff(u) for u in x}) == n
        assert matrix.subs(dict.fromkeys(x, 0)).rank() == n - 1
        assert sp.hessian(det, x).rank() == 2
        assert det.diff(x[0], 2) != 0

    # Two disjoint projective coincidences. This example is indecomposable.
    e = [sp.eye(4)[:, i] for i in range(4)]
    B = e[1] * e[0].T + e[2] * e[1].T
    columns = [e[0]] * 2 + [e[0] + e[3]] * 2
    x, matrix, det = nilpotent_orbit(B, columns)
    pair_form = (x[0] - x[1]) * (x[2] - x[3])
    proportional(det, pair_form * (x[0] + x[1] - x[2] - x[3]), x)
    point = dict(zip(x, (1, 1, 0, 0)))
    assert matrix.subs(point).rank() == 2
    assert all(det.diff(u).subs(point) == 0 for u in x)
    assert det.diff(x[0], x[2]).subs(point) != 0
    print("Multiplicity two checked on four double-root and one double-pair examples")


def check_overlap():
    """The remaining three grades in the overlapping-pair argument."""
    x, y, z = sp.symbols("x y z")
    counts = [0, 0, 0]
    for p, q in product(range(5), repeat=2):
        matrix = sp.Matrix(
            [
                [
                    var ** (degree - start) / factorial(degree - start)
                    if degree >= start
                    else 0
                    for var, start in zip((x, y, z), (0, p, q))
                ]
                for degree in (2, 3, 4)
            ]
        )
        coeffs = sp.Poly(matrix.det(), z)
        for (iz,), val in coeffs.terms():
            if val == 0:
                continue
            binary = sp.Poly(val, x, y)
            assert len(binary.terms()) <= 2
            assert all(i >= 2 for (i, _), _ in binary.terms())
            counts[0] += 1
            if binary.degree(x) - min(i for (i, _), _ in binary.terms()) < 2:
                continue
            counts[1] += 1
            assert iz + q == 3 and p <= 2
            top = sp.Poly(coeffs.nth(4 - q), x, y)
            assert {i for (i, _), _ in top.terms()} == {2, 3}
            counts[2] += 1
    assert counts[1] == counts[2] > 0
    print("Binary coefficients, width two, obstructing narrower terms:", counts)


def check_jets():
    totals = [0, 0, 0]
    for n in (4, 5, 6):
        for signs in ([1] * n, [(-1) ** j for j in range(n)]):
            nodes = [sp.Integer(2 * k + 1) * sign for k, sign in enumerate(signs)]
            rates = [0, 2, 5, 7, 9, 12][:n]
            E = sp.Matrix([[s**a for s in nodes] for a in rates])
            D = sp.diag(*rates)
            det = E.det(method="domain-ge")
            assert det
            B = E.inv() * D * E

            @lru_cache(None)
            def ratio(slot_data):
                matrix = sp.Matrix.hstack(
                    *((D**k) * E[:, j] for j, k in slot_data)
                )
                return matrix.det(method="domain-ge") / det

            def jet(*indices):
                return ratio(tuple((j, indices.count(j)) for j in range(n)))

            for i, j in permutations(range(n), 2):
                slots = tuple((j, 1) if m == i else (m, 0) for m in range(n))
                assert B[i, j] == ratio(slots)
                for k in range(n):
                    numerical = -jet(k) * B[i, j]
                    for m, (s, d) in enumerate(slots):
                        if s == k:
                            moved = slots[:m] + ((s, d + 1),) + slots[m + 1 :]
                            numerical += ratio(moved)
                    predicted = sum(
                        B[i, h] * B[h, j] * (int(k == j) - int(k == h))
                        for h in range(n)
                    )
                    assert numerical == predicted
                    totals[0] += 1

                # Mixed log derivative with j doubled. An eligible
                # triangle must run through j -> i, not i -> j.
                mix = (
                    jet(i, j, j)
                    - jet(i) * jet(j, j)
                    - 2 * jet(i, j) * jet(j)
                    + 2 * jet(i) * jet(j) ** 2
                )
                pair = B[i, j] * B[j, i]
                expected = -(B[i, i] - B[j, j]) * pair
                expected -= sum(
                    B[j, i] * B[i, k] * B[k, j]
                    for k in range(n)
                    if k not in (i, j)
                )
                assert mix == expected
                totals[1] += 1

            for i, j, k in combinations(range(n), 3):
                mix = (
                    jet(i, j, k)
                    - jet(i) * jet(j, k)
                    - jet(j) * jet(i, k)
                    - jet(k) * jet(i, j)
                    + 2 * jet(i) * jet(j) * jet(k)
                )
                t = B[i, j] * B[j, k] * B[k, i]
                opposite = B[i, k] * B[k, j] * B[j, i]
                assert mix == t + opposite
                totals[2] += 1
    print("Cramer derivatives, repeated log triples, squarefree triples:", totals)


def check_phase_recursion():
    # Roots with phases in units of 2*pi/(3*(2^m-(-1)^m)).
    solutions = 0
    for m in range(2, 10):
        d = abs(1 - (-2) ** m)
        mod = 3 * d
        for c in (0, 1, 5, 17):
            for start in range(mod):
                row = [start]
                for _ in range(m):
                    row.append((c - 2 * row[-1]) % mod)
                if row[-1] == start:
                    assert all(d * (s - start) % mod == 0 for s in row)
                    solutions += 1
    print("Closed directed phase recursions:", solutions)


if __name__ == "__main__":
    check_multiplicities()
    check_overlap()
    check_jets()
    check_phase_recursion()
