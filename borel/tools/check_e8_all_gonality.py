"""Numerical inequalities for subset gonality and specialization of E8."""
from math import comb, prod
from functools import lru_cache
from fractions import Fraction as F
from check_e8_all_second import bound
from check_e8_all_second_review import angular
from sage.all import CartanMatrix


def rec(v, fn):
    if len(v) == 7:
        yield v
        return
    for i in range(7):
        w = v + (i,)
        if fn(w) < 7:
            yield from rec(w, fn)


def ratio():
    A = CartanMatrix("E8").inverse()
    for fn in (bound, angular):
        low = list(rec((), fn))
        assert set(low) == {(0,) * 7, (1,) * 7, (1,) + (0,) * 6, (0,) * 6 + (1,)}
    a = A.row(7)
    assert all(2 * x >= 3 * y for x, y in zip(A.row(1), a))
    assert all(x >= y for j in [2, 4] for x, y in zip(A.row(j), a))
    assert (
        min(
            17280 * 7 * 3 // 2, 241920, 2160 * 5 * 3**6 // 3, 69120 * 64, 9778560 // 8
        )
        > 164160
    )
    assert a[7] == 2


def parameters():
    n = 328320
    M = comb(n, 2)
    R = 10260
    d = 7137
    assert F(d * n, n - 14 * d) < R and 16 * d < n
    assert 2 * R**2 < M
    assert R * 16 == 164160
    assert R == n // 32 and n == 2 * 164160
    assert all((b - 1) * (b - 2) < 2 + 5 * b for b in range(1, 8))
    assert 84 * (R // 8 - 1) ** 2 < 696729600 // 2
    assert 17280 > R and 2160 * 14 // 2 > R
    r = d + 1
    assert 6982 < F(r * (n - r), n) < 6983
    assert F(2626560, 16) > 2 * r
    print("Ambient >=", R, "ordered and Lie line >=", r)
    print("General paths range 2d/m <", F(r * (n - r), n))


if __name__ == "__main__":
    ratio()
    parameters()
