"""Independent modular audit of ODD_CYCLIC_REALIZATION.md, Python 3.10+.

Compute both full orientation formulas by finite differences over prime
powers. No Lucas shortcut, differentiation-period reduction, or special
wall simplification. Also cross-check small systems in full integers.
"""

from functools import lru_cache
from math import comb, gcd, lcm
import sys


def factors(n):
    p = 2
    out = {}
    while n > 1:
        if p * p > n:
            p = n
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    return out


def choose(n, j):
    return comb(n, j) if n >= 0 else (-1) ** j * comb(-n + j - 1, j)


@lru_cache(maxsize=100000)
def differences(n, a, M):
    # The jth forward difference of X^n has j! as a factor.
    coeff = []
    fact = 1
    while len(coeff) <= n and fact % M:
        j = len(coeff)
        vec = [pow(a + i, n, M) for i in range(j + 1)]
        while len(vec) > 1:
            vec = [y - x for x, y in zip(vec, vec[1:])]
        coeff.append((-1) ** n * vec[0] % M)
        fact *= j + 1
    return coeff


def orientation(N, t, i, s, M):
    # Evaluate coefficients of e^(-a x) H(x)^v modulo M directly.
    def H(n, v, a=0):
        return (
            sum(
                choose(v, j) * pow(s, j, M) * x
                for j, x in enumerate(differences(n, a, M))
                if x
            )
            % M
        )

    def B(n, v=0):
        return (comb(n, 2) * (s - 1) * H(n - 2, v - 2, 2)) % M if n >= 2 else 0

    def A(n):
        return H(n - 1, -1, 1)

    if i == t:
        return (A(i) * B(N - i) + A(N - i) * B(i) - A(i) * A(N - i)) % M
    m, l, d = (i, N - i, t) if i > t else (N - i, i, t - i)
    am, al, bl = A(m), A(l), B(l)
    out = -am * al
    for u in range(d):
        factor = comb(m, u) % M
        if not factor:
            continue
        r = m - u
        h = d - u
        q = H(r - 1, -h - 1, 1)
        out += factor * (
            bl * q * H(u, h) + al * (B(r, -h) * H(u, h) - H(r, -h) * B(u, h))
        )
    return out % M


def rank(t):
    K = 2
    for p, e in factors(t).items():
        q = p**e
        while q <= t:
            q *= p
        K = lcm(K, p - 1, q // p**e)
    return (K + 1) * t


def witness(t, d):
    assert t % 2 == 1 and t % d == 0
    if t == 1:
        return (5, 1, 6)
    if t == 3 and d == 1:
        return (15, 3, 2)
    N = rank(t)
    M = N // t
    s = 1
    for p, e in factors(t).items():
        i = t - 4 if p == 3 and d % 3 else t - 1
        v = factors(d).get(p, 0)
        mod = p ** (v + 1)
        candidates = [p**v] if v else range(2, p)
        for b in candidates:
            if not v and p > 3 and b == p - 1:
                continue
            val = i * (orientation(N, t, i, b, mod) - orientation(N, t, N - i, b, mod))
            if gcd(val, mod) == p**v:
                break
        else:
            raise AssertionError((t, d, p))
        s += M * ((b - s) * pow(M, -1, mod) % mod)
        M *= mod
    if s < 2:
        s += M
    return N, t, s


def check(t, d, show=False):
    N, a, s = witness(t, d)
    assert 2 * a != N and gcd(N, s * a + (s - 1) * comb(N, 2)) == t
    if N <= 45:
        from check_unbounded_central_total import answer

        assert answer(N, a, s) == (t, t // d)
    vals = {}
    for p, e in factors(t).items():
        v = factors(d).get(p, 0)
        i = 7 if t == 3 and d == 1 else (t - 4 if p == 3 and not v else t - 1)
        mod = p ** min(e, v + 1)
        val = i * (orientation(N, a, i, s, mod) - orientation(N, a, N - i, s, mod))
        vals[i, p] = (val % mod, mod)
        assert gcd(val, mod) == p**v
        if v:
            assert s % p**v == 0
    if show:
        print(
            "kernel",
            t,
            "index",
            d,
            "N",
            N,
            "column",
            a,
            "stretch",
            s,
            "wall data",
            vals,
        )


def controls():
    # Independent comparison with ordinary integer Stirling formula.
    from check_unbounded_central_total import T

    for N, a in [(9, 3), (15, 3), (15, 5), (25, 5)]:
        for s in (2, 5):
            for M in (5, 9, 25):
                for i in range(1, N):
                    assert orientation(N, a, i, s, M) == T(N, a, i, s) % M
    count = 0
    for t in range(1, 80, 2):
        for d in range(1, t + 1):
            if t % d == 0:
                check(t, d)
                count += 1
    print(count, "prescribed subgroups verified through odd order 79.")
    for t, d in [(15, 1), (15, 3), (15, 5), (15, 15), (105, 7), (225, 15), (385, 55)]:
        check(t, d, show=True)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        check(*map(int, sys.argv[1:]), show=True)
    else:
        controls()
