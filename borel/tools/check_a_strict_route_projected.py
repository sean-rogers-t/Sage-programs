"""Exact finite controls for the cone and projected-order notes.

Run with Python 3 and SymPy. No project imports or file writes.
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations

import sympy as sp


def check_mixed_derivatives():
    """Compute Cramer defects directly in split and degenerate planes."""
    x, y, s, t, z = sp.symbols("x y s t z")

    def directional(poly, u):
        return sp.diff(poly, x) + u * sp.diff(poly, y)

    def mixed(poly):
        return directional(directional(poly, s), t)

    def defect(poly):
        return sp.expand(
            poly * mixed(poly)
            - directional(poly, s) * directional(poly, t)
        )

    for m in range(3, 10):
        # On z,z' null coordinates use x=z and y=z'.
        split = x**m + z * y**m
        r = m - 2
        p = mixed(split)
        assert sp.expand(
            p - m * (m - 1) * (x**r + z * s * t * y**r)
        ) == 0
        assert sp.expand(
            defect(p)
            - (m * (m - 1) * r) ** 2
            * (z * s * t * (x * y) ** (r - 1) * (s * x - y) * (t * x - y)
               - (x**r + z * s * t * y**r)
               * (y * x**(r - 1) + x * z * s**2 * t**2 * y**(r - 1)) / r)
            / (x * y)
        ).cancel() == 0
        # Degenerate plane has radical x. The second derivative in
        # direction y vanishes as required by the degenerate Laplacian.
        degenerate = x ** (m - 1) * y
        g = mixed(degenerate)
        assert sp.expand(
            g - (m - 1) * x ** (m - 3) * ((m - 2) * y + (s + t) * x)
        ) == 0
        assert sp.expand(sp.diff(degenerate, y, 2)) == 0
        if m == 3:
            assert sp.expand(defect(g) + 4 * (2 * s + t) * (s + 2 * t)) == 0
        else:
            # Generic coefficient of the repeated linear factor gives
            # a double pole which cannot be canceled.
            assert sp.cancel(
                (x**2 * defect(g) / g**2).cancel().subs(x, 0) + (m - 3)
            ) == 0
    print("Binary directional derivatives and Cramer defects through degree 9")


def check_orders():
    """Test endpoints neighboring every switch in the cost bounds."""
    count = 0
    for t in (1, Fraction(6, 5), 2, 4, 17):
        d2 = t + 1
        for u in (Fraction(101, 100), Fraction(199, 100),
                  2, Fraction(201, 100), Fraction(299, 100)):
            d3 = min(t + 2, t + u)
            D = t + u
            for a in range(1, 32):
                pair = 2 + (d2 - 2) * Fraction(a, 32)
                # If t=1 no pair is strictly low.
                if pair < d2:
                    assert d3 + min(pair + 1, d3) > D + pair
                assert d2 + 2 > D
                assert d3 + 1 > D
                assert t + min(3, d3) > D
                if t == 1 and u > 2:
                    assert 6 - D < 3
                count += 1
    print(count, "threshold checks in units of d")


def check_cuts():
    """Cut two Hamiltonians and test for any pairs-only remainder."""
    count = 0
    for n in range(4, 9):
        standard = tuple(range(n))
        reverse = (0,) + standard[:0:-1]
        arrows = [(i, (i + 1) % n) for i in range(n)]
        for rest in permutations(standard[1:]):
            other = (0,) + rest
            if other in (standard, reverse):
                continue
            second = list(zip(other, other[1:] + other[:1]))
            choices = [(i, j) for i, j in second if (j - i) % n not in (1, n - 1)]
            assert choices
            for i, j in choices:
                residual = Counter(arrows + second)
                residual[i, j] -= 1
                while j != i:
                    residual[j, (j + 1) % n] -= 1
                    j = (j + 1) % n
                assert sum(residual.values()) > n
                assert any(residual[a, b] != residual[b, a] for a, b in residual)
                count += 1
    print(count, "chord cuts of distinct directed Hamiltonians")


def check_connectivity():
    def connected(n, omit):
        vertices = {i for i in range(n) if i != omit}
        seen = {min(vertices)}
        while True:
            new = {j for i in seen for j in vertices
                   if (j - i) % n not in (0, 1, n - 1)}
            if new <= seen:
                return seen == vertices
            seen |= new

    count = 0
    for n in range(5, 37):
        for omit in range(-1, n):
            assert connected(n, omit)
            count += 1
    assert not connected(4, -1)
    assert not connected(4, 0)
    print(count, "active-chord graphs plus both disconnected degree-four controls")


def check_omitted_laplacian():
    x = sp.symbols("x0:5")
    a, b, c, d = sp.symbols("a b c d")
    count = 0
    for degree in range(5, 10):
        for j in range(1, degree):
            F = a**j * b ** (degree - j) + 3 * c ** (degree - j) * d**j
            transform = {y: x[i] - x[-1] for i, y in enumerate((a, b, c, d))}
            G = F.subs(transform)
            full = sum(sp.diff(G, y, 2) for y in x)
            section = 2 * sum(sp.diff(F, y, 2) for y in (a, b, c, d))
            section += 2 * (sp.diff(F, a, b) + sp.diff(F, c, d))
            assert sp.expand(full - section.subs(transform)) == 0
            count += 1
    print(count, "Laplacians with two active blocks and an omitted coordinate")


if __name__ == "__main__":
    check_mixed_derivatives()
    check_orders()
    check_cuts()
    check_connectivity()
    check_omitted_laplacian()
