"""Checks for TWO_PRIMARY_TOTAL.md. Ordinary Python."""

from math import comb, gcd
from check_odd_cyclic_realization import orientation


def choose_mod(n, j):
    if j >= 0:
        return (
            n * (n - 1) // 2
            if j == 2
            else n * (n - 1) * (n - 2) // 6
            if j == 3
            else [1, n][j]
        )
    raise ValueError


def f(n, v, a=0):
    # e^(-a x) (2 e^-x - 1)^v. Expand around 2(e^-x-1).
    return (
        (-1) ** n
        * sum(
            2**j
            * choose_mod(v, j)
            * sum(
                (-1) ** (j - i) * comb(j, i) * pow(a + i, n, 16) for i in range(j + 1)
            )
            for j in range(4)
        )
        % 16
    )


def A(n):
    return f(n - 1, -1, 1)


def B(n, v=0):
    return comb(n, 2) * f(n - 2, v - 2, 2) % 16 if n >= 2 else 0


def term(m, l, d, u):
    r, h = m - u, d - u
    return (
        B(l) * f(r - 1, -h - 1, 1) * f(u, h)
        + A(l) * (B(r, -h) * f(u, h) - f(r, -h) * B(u, h))
    ) % 16


def two_part(x):
    y = x & -x
    return y.bit_length() - 1, x // y


def residues(m, t):
    # Full binomial sequence modulo 16 via odd-unit recurrence.
    e = 0
    odd = 1
    for u in range(t):
        yield (odd << e) % 16
        a, b = two_part(m - u)
        c, d = two_part(u + 1)
        e += a - c
        odd = odd * b * pow(d, -1, 16) % 16


def large(t):
    i = t + 1
    m = 3 * t - 1
    near = term(i, m, 1, 0)
    far = sum(x * term(m, i, t, u) for u, x in enumerate(residues(m, t))) % 16
    assert (near - far) % 16 == 8
    if t <= 256:
        assert (
            near
            - far
            - orientation(4 * t, t, i, 2, 16)
            + orientation(4 * t, t, m, 2, 16)
        ) % 16 == 0


def main():
    # Complete residue table. Each t representative is large enough
    # for all 32 periodic u residues to occur with u>=6.
    for t in [64, 80]:
        i = t + 1
        m = 3 * t - 1
        assert term(i, m, 1, 0) == 4
        for u in range(6, 38):
            assert term(m, i, t, u) == [0, 12, 0, 4][u % 4]
        assert [term(m, i, t, u) for u in range(6)] == [12, 12, 4, 8, 0, 12]
    print("Full residue table passed.")
    assert 7 * (orientation(32, 8, 7, 2, 16) - orientation(32, 8, 25, 2, 16)) % 16 == 8
    for a in range(4, 15):
        large(2**a)
    for a in range(3, 7):
        t = 2**a
        N = 4 * t
        gens = [
            i * (orientation(N, t, i, 2, N) - orientation(N, t, N - i, 2, N))
            for i in range(1, N // 2 + 1)
        ]
        assert gcd(N, *gens) == 8
    print("All small wall indices and the decisive comparison passed.")


if __name__ == "__main__":
    main()
