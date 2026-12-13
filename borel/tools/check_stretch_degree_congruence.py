"""Independent pure-stretch degree tests. Python 3.9+."""

from functools import lru_cache
from math import comb, factorial, gcd


@lru_cache(None)
def stirling(n, k):
    if n == 0:
        return int(k == 0)
    if k <= 0 or k > n:
        return 0
    return stirling(n - 1, k - 1) + k * stirling(n - 1, k)


def A(rank, m):
    # Ordinary letters modulo scaling. Partition by equal m-th powers.
    # Within each block the original letters must all coincide.
    return sum(
        stirling(rank + 1, j + 1) * (-m) ** j * factorial(j) for j in range(rank + 1)
    )


def D(rank, m):
    # First on the vector cover. Pin blocks have m-th powers 1 or -1.
    def pin(size, pos):
        if size < 2:
            return m**size
        if m % 2:
            return 1
        return 2 if pos else 0

    ans = 0
    for pos in range(rank + 1):
        for neg in range(rank + 1 - pos):
            rest = rank - pos - neg
            choices = comb(rank, pos) * comb(rank - pos, neg)
            choices *= pin(pos, True) * pin(neg, False)
            # k other blocks, allowing inverse letters. Orient each by its
            # first index. At step j avoid both pins and j-1 opposite pairs.
            ans += (
                choices
                * 2**rest
                * sum(
                    stirling(rest, k) * (-m) ** k * factorial(k)
                    for k in range(rest + 1)
                )
            )
    assert ans % 2 == 0
    return ans // 2


def exceptional():
    orbit = [27, 72, 216, 720, 216, 27]
    rho = [8, 11, 15, 21, 15, 8]
    assert gcd(*orbit) == 9
    assert sum(a * b for a, b in zip(orbit, rho)) == 9 * 2536
    for m in range(2, 151):
        assert D(3, m) == A(3, m)
        a, b, c, e = D(5, m), A(5, m), A(1, m) * A(4, m), A(1, m) * A(2, m) ** 2
        degree = -(m - 1) * sum(
            u * v * x for u, v, x in zip(orbit, rho, [a, b, c, e, c, a])
        )
        mod = m if m % 2 == 0 else gcd(m, 30)
        assert degree % 9 == 0 and (degree // 9 - 2536) % mod == 0
        if m % 3 == 0:
            assert 3 * degree % 81 == 27
            assert c % 3 == 1 and a % 3 == int(m % 2) + 1
        if m in (3, 6, 9, 15):
            print(f"E6 actual degree at ({m}-1)rho = {3*degree}")
    print("E6 pure-stretch degree and top-pole checks passed.")


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def type_A():
    for n in range(3, 48, 2):
        g = gcd(*(comb(n, i) for i in range(1, n)))
        for m in [2, 3, 5, 7, 9, n, 2 * n, 3 * n]:
            d = -(m - 1) * sum(
                comb(n, i) * i * (n - i) // 2 * A(i - 1, m) * A(n - i - 1, m)
                for i in range(1, n)
            )
            assert d % g == 0 and (d // g - n * (n - 1) * 2 ** (n - 3) // g) % m == 0
            if g > 1 and m % n == 0:
                assert valuation(n * d, g) == 2 * valuation(n, g)
    print("Odd type-A degree checks passed.")


if __name__ == "__main__":
    exceptional()
    type_A()
