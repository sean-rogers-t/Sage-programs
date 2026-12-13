"""Two exact volume calculations for the small regular type A bounds."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import comb, prod


@lru_cache(None)
def pyramid_volume(x):
    """Normalized in the type A root lattice on the affine span."""
    n = len(x)
    if n == 1:
        return Fraction(1)
    return sum(
        comb(n, k)
        * (sum(x[:k]) - Fraction(k * sum(x), n))
        * comb(n - 2, k - 1)
        * pyramid_volume(x[:k])
        * pyramid_volume(x[k:])
        for k in range(1, n)
    )


def divided_symmetrization(x):
    """Postnikov, arXiv:math/0507163, Theorem 3.1, times rank!."""
    return sum(
        Fraction(
            sum(a * b for a, b in zip(x, w)) ** (len(x) - 1),
            prod(a - b for a, b in zip(w, w[1:])),
        )
        for w in permutations(range(len(x)))
    )


def check(labels, expected):
    n = len(labels) + 1
    row = tuple(sum(labels[i:]) for i in range(n))
    assert sum(row) % n == 0
    x = tuple(u - sum(row) // n for u in row)
    h = sum(sum(x[:k]) for k in range(1, n))
    assert 2 * h == sum(k * (n - k) * b for k, b in enumerate(labels, 1))
    vol = pyramid_volume(x)
    assert vol == divided_symmetrization(x) == expected
    assert vol == pyramid_volume(tuple(-u for u in reversed(x)))
    d = (h - 1) // 2
    bounds = 2 ** (h - 2), 2 ** (h - 1) - 1, 2 ** (d - 1) * (2**d - 1)
    assert vol < min(bounds)
    print(labels, x, h, vol, bounds)


if __name__ == "__main__":
    for labels, v in [
        ((2, 3, 1, 1), 26845),
        ((3, 1, 2, 1), 23975),
        ((4, 2, 1, 1), 32380),
        ((2, 2, 1, 1, 1), 706932),
    ]:
        check(labels, v)
