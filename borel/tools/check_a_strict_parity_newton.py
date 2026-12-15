"""Exact finite controls for A_STRICT_PARITY_NEWTON and _CORRECTION.

Run from the borel directory with Python and SymPy. No files are written.
"""

from __future__ import annotations

from math import prod

import sympy as sp


def check_models():
    """Recover the stationary graph before testing its first correction."""
    x, y, z, t = sp.symbols("x y z t")
    configurations = [
        ((x, y), t, 1),
        ((x, y, z), t, 4),
        ((x, y), t**3, 1),
        ((x, y, z), t**4, 3),  # resonant
        ((x, y), t**2 + 1, 2),  # nonreal centers
        ((x, y, z), (t**2 + 1)**2, 2),
    ]
    for coords, T, k in configurations:
        N = int(sp.degree(T, t))
        beta = sp.Rational(k, N)
        S = prod(coords)
        D = sum(c**2 for c in coords)
        n = len(coords)
        B = sp.prod(f**int(a * beta) for f, a in sp.factor_list(T, t)[1])
        assert sp.expand(B**N - T**k) == 0
        Q = B * (1 + beta - beta * S * T)
        R = sp.Poly(S * T - 1, t, domain=sp.QQ.frac_field(*coords))

        def remainder(q):
            return sp.Poly(q, t, domain=R.domain).rem(R).as_expr()

        assert remainder(sp.diff(Q, t)) == remainder(Q - B) == 0
        assert sp.expand(sum(sp.diff(Q, u, 2) for u in coords)) == 0
        assert sp.degree(Q, t) == k + N
        assert sp.Poly(Q, t).LC() == -beta * S
        # A direct Poisson solution. For T=t^N, critical-value
        # preservation with the original P has exactly one resonance.
        C = (
            -(1 + beta) * D * sp.diff(B, t, 2) / (2 * n)
            + beta * D * S * sp.diff(B * T, t, 2) / (6 * n)
        )
        assert sp.expand(sum(sp.diff(C, u, 2) for u in coords) + sp.diff(Q, t, 2)) == 0
        if T == t**N:
            assert (remainder(C) == 0) == (N == 2 * (k - 1))
    return len(configurations)


def partitions(total, length, maximum=None):
    if length == 0:
        if total == 0:
            yield ()
        return
    end = total if maximum is None else min(total, maximum)
    for first in range((total + length - 1) // length, end + 1):
        for tail in partitions(total - first, length - 1, first):
            yield (first,) + tail


def check_dual_rank(d, level):
    """Test the boundary-surjectivity claim by direct dual linear algebra.

    Use symmetric divided-power coefficients of a pair A,B. Translation
    invariance gives two rows per lower partition. No interpolation argument
    or multiplier inequality enters this test.
    """
    degree = level * d + 1
    basis = list(partitions(degree, d))
    lower = list(partitions(degree - 1, d))
    boundary = [a for a in basis if not a[-1]]
    loc = {a: i for i, a in enumerate(basis)}
    n = len(basis)
    M = sp.zeros(2 * len(lower) + len(boundary), 2 * n)
    for row, a in enumerate(lower):
        for j in range(d):
            b = list(a)
            b[j] += 1
            col = loc[tuple(sorted(b, reverse=True))]
            M[2 * row, col] += 1
            M[2 * row + 1, n + col] += 1
    for row, a in enumerate(boundary, 2 * len(lower)):
        M[row, loc[a]] = prod(2 * i + 1 for i in a)
        M[row, n + loc[a]] = 1
    rank = len(sp.polys.matrices.DomainMatrix.from_Matrix(M).to_field().rref()[1])
    assert rank == 2 * n, (d, level, rank, 2 * n)
    return n


def check_initial_lifts(d):
    """Verify the special dual witness and its derivatives symbolically."""
    x = sp.symbols(f"x0:{d}")
    r2 = sum(t**2 for t in x)
    S = prod(x)
    p = S * r2**(d + 1)
    for _ in range(3):
        p = sp.diff(p, *x).expand()
        assert sp.rem(p, r2, *x) == 0
    c = p.coeff(x[0], 2)
    assert c > 0 and sp.expand(p - c * r2) == 0


def main():
    print(f"Verified {check_models()} stationary and Poisson profiles.")
    tests = [(d, j) for d in range(2, 6) for j in range(1, 4)]
    largest = max(check_dual_rank(d, j) for d, j in tests)
    print(f"Verified {len(tests)} exact dual ranks; largest system has {2 * largest} columns.")
    for d in range(2, 5):
        check_initial_lifts(d)
    print("Verified the special initial lifts for d = 2, 3, 4.")


if __name__ == "__main__":
    main()
