"""Exact controls for A_STRICT_ALTERNATE_BINARY.md.

Run with Python 3 and SymPy from the borel directory.
The orientation test works with all allowed directions on each
three-letter support. The moving-letter test expands the actual
alternant and its denominator in ordinary scaled increments.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb

import sympy as sp


def check_directed_triangle():
    # Generator supported on arrows 0 -> 1 -> 2 -> 0.
    x = sp.symbols("X0:3")
    B = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    series = sp.Matrix.hstack(
        *[
            sum(
                (x[j] ** k * (B**k)[:, j] / sp.factorial(k) for k in range(4)),
                sp.zeros(3, 1),
            )
            for j in range(3)
        ]
    )
    determinant = sp.Poly(series.det(), *x)
    cubic = sum(
        coeff * sp.prod(u**j for u, j in zip(x, powers))
        for powers, coeff in determinant.terms()
        if sum(powers) == 3
    )
    assert sp.diff(cubic, *x) == 1
    for j in range(3):
        assert sp.diff(cubic, x[j], 3) == 1
        assert sp.diff(cubic, x[j], 2, x[(j + 1) % 3]) == -1
        assert sp.diff(cubic, x[j], 2, x[(j - 1) % 3]) == 0
    assert not any(sum(p) in (1, 2) for p, _ in determinant.terms())
    print("Directed triangle derivatives verified")


def compatible_prefix(cliques, phases, modulus):
    """Direct support tests without the phase classification."""
    k = len(phases) - 1

    def allowed(i, j):
        # Within a clique no directed-pair restriction is imposed.
        # For a crossing arrow i->j, C_ijj must vanish.
        return cliques[i] == cliques[j] or (phases[i] + 2 * phases[j]) % modulus == 0

    for i in range(k):
        if not (allowed(i, k) or allowed(k, i)):
            return False
    for i, j in combinations(range(k), 2):
        if (phases[i] + phases[j] + phases[k]) % modulus == 0:
            continue
        if not (
            allowed(i, j) and allowed(j, k) and allowed(k, i)
            or allowed(j, i) and allowed(i, k) and allowed(k, j)
        ):
            return False
    return True


def check_phase_cuts():
    # Units here are pi/modulus in the group of real projective directions.
    # The modulus includes three- and four-cycle phase torsion, as
    # well as nontrivial preimages under doubling.
    mod = 180
    phase_pairs = [
        (a, b)
        for a in range(mod)
        for b in range(mod)
        if (a + 2 * b) % mod == 0 and (2 * a + b) % mod != 0
    ]

    def possibilities(cliques, phases):
        if len(phases) == len(cliques):
            yield phases
            return
        for t in range(mod):
            child = phases + (t,)
            if compatible_prefix(cliques, child, mod):
                yield from possibilities(cliques, child)

    tallies = {}
    for pattern in (
        "012",
        "0120",
        "0121",
        "0122",
        "0123",
        "0100",
        "0111",
        "0101",
        "01010",
        "01011",
    ):
        count = 0
        for pair in phase_pairs:
            for x in possibilities(pattern, pair):
                count += 1
                if pattern == "012":
                    assert (9 * x[1]) % mod == 0
                if pattern == "0101":
                    assert len(set(x)) == 4 and (15 * x[1]) % mod == 0
                if pattern in ("0100", "0111"):
                    major = Counter(pattern).most_common(1)[0][0]
                    assert any(3 * t % mod for i, t in enumerate(x) if pattern[i] == major)
        tallies[pattern] = count
        assert bool(count) == (pattern in {"012", "0100", "0111", "0101"})
    print("Projective phase cuts modulo 180", tallies)


def leading_univariate(frequencies, letters):
    """Cofactor and Taylor calculation for x0 times (1+tY), all exact.

    Ordinary scaled increments give the same residue as log increments
    since log(1+tY)/t reduces to Y. Each letter is a polynomial in t.
    """
    n = len(frequencies)
    zero = letters[0].zero
    one = letters[0].one
    values = [[x**j for j in frequencies] for x in letters]

    @lru_cache(None)
    def tail(rows):
        if not rows:
            return one
        k = n - len(rows)
        return sum(
            (
                (-1) ** i * values[k][r] * tail(rows[:i] + rows[i + 1 :])
                for i, r in enumerate(rows)
            ),
            zero,
        )

    def order(a):
        return a.terms()[-1][0][0] if a else float("inf")

    full = tuple(range(n))
    amps = [
        (-1) ** j * values[0][j] * tail(full[:j] + full[j + 1 :])
        for j in range(n)
    ]
    assert sum(amps, zero)
    least_amp = min(map(order, amps))
    least = {j for j, amp in enumerate(amps) if order(amp) == least_amp}
    coefficients = [
        sum((comb(j, k) * pt for j, pt in zip(frequencies, amps)), zero)
        for k in range(frequencies[-1] + 1)
    ]
    orders = [order(pt) + k for k, pt in enumerate(coefficients)]
    first = min(orders)
    leading = [
        pt.nth(first - k) if v == first else 0
        for k, (pt, v) in enumerate(zip(coefficients, orders))
    ]
    while not leading[-1]:
        leading.pop()
    assert len(leading) <= len(least)
    return leading, least


def check_univariate():
    variable = sp.Symbol("t")
    t = sp.Poly(variable, variable, domain=sp.ZZ)
    tally = Counter()
    for n, left in ((5, 2), (5, 3), (6, 4), (7, 5)):
        right = n - left - 1
        for extreme in (0, n - 1):
            for other in (-1, -2):
                # One outside letter of order +3 or -3. In the latter
                # case multiply all letters by t^3 to keep polynomials.
                core = [1 + (i + 1) * t**2 for i in range(left)]
                core += [other + (i + 11) * t**2 for i in range(right)]
                letters = (
                    core + [t**3]
                    if extreme == 0
                    else [t**3 * x for x in core] + [t.one]
                )
                denom, den_least = leading_univariate(tuple(range(n)), letters)
                assert extreme not in den_least
                assert denom == [0] * (left - 1) + [denom[-1]]
                for gaps in (
                    (2,) * (n - 1),
                    (3,) * (n - 1),
                    tuple(2 + (i % 2) for i in range(n - 1)),
                    tuple(3 - (i % 2) for i in range(n - 1)),
                ):
                    freq = tuple(sum(gaps[:i]) for i in range(n))
                    numer, least = leading_univariate(freq, letters)
                    assert extreme not in least
                    assert numer[: left - 1] == [0] * (left - 1)
                    degree = len(numer) - len(denom)
                    assert 0 <= degree <= right
                    if max(gaps) == 2:
                        # Staircase character is the product of pair sums.
                        assert degree == (right if other == -1 else 0)
                    tally[degree] += 1
    assert tally[2]
    print("Moving-letter tests by residue degree", dict(sorted(tally.items())))


if __name__ == "__main__":
    check_directed_triangle()
    check_phase_cuts()
    check_univariate()
