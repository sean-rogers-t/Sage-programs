"""Checks for UNBOUNDED_CENTRAL_TOTAL.md and FULL_CYCLIC_WREATH.md.

Run with ordinary Python. No Sage dependency. Optional command line:
  python tools/check_unbounded_central_total.py N column_length stretch
for the exact total subgroup order of one strict nonmiddle column.
"""
from math import factorial, comb, prod, gcd
from itertools import product, combinations
from functools import lru_cache
import sys


@lru_cache(None)
def stir(m, k):
    if k < 0:
        return 0
    if not m:
        return int(k == 0)
    return stir(m - 1, k - 1) + k * stir(m - 1, k)


@lru_cache(None)
def A(m, s):
    return (-1) ** (m - 1) * sum(
        (-s) ** (k - 1) * factorial(k - 1) * stir(m, k) for k in range(1, m + 1)
    )


@lru_cache(None)
def B(m, s):
    if m < 2:
        return 0
    return (
        (-1) ** m
        * comb(m, 2)
        * (s - 1)
        * sum(
            (-s) ** (k - 2) * factorial(k - 1) * (stir(m, k) - stir(m - 1, k))
            for k in range(2, m + 1)
        )
    )


@lru_cache(None)
def falling(a, k):
    return prod(a - i for i in range(k))


@lru_cache(None)
def H(m, a, s):
    return (-1) ** m * sum(s**k * falling(a, k) * stir(m, k) for k in range(m + 1))


@lru_cache(None)
def BH(m, a, s):
    return sum(comb(m, j) * B(j, s) * H(m - j, a, s) for j in range(m + 1))


def T(N, a, i, s):
    if i == a:
        return A(i, s) * B(N - i, s) + B(i, s) * A(N - i, s) - A(i, s) * A(N - i, s)
    m, l, t = (i, N - i, a) if i > a else (N - i, i, a - i)
    ans = -A(m, s) * A(l, s)
    for h in range(1, t + 1):
        u = t - h
        r = m - u
        assert H(r, -h, s) % (s * h) == 0
        ans += comb(m, u) * (
            B(l, s) * (H(r, -h, s) // (s * h)) * H(u, h, s)
            + A(l, s) * (BH(r, -h, s) * H(u, h, s) - H(r, -h, s) * BH(u, h, s))
        )
    return ans


def sheet_factor(N, a, i, s):
    if i == a:
        return A(i, s) * A(N - i, s)
    m, l, t = (i, N - i, a) if i > a else (N - i, i, a - i)
    return A(l, s) * sum(
        comb(m, t - h) * (H(m - t + h, -h, s) // (s * h)) * H(t - h, h, s)
        for h in range(1, t + 1)
    )


def actual_degree(N, a, s):
    def height(i):
        return (s - 1) * N * i * (N - i) // 2 + s * min(i, a) * (N - max(i, a))

    return sum(comb(N, i) * height(i) * sheet_factor(N, a, i, s) for i in range(1, N))


def answer(N, a, s, flags=False):
    assert 1 <= a < N and N >= 4 and s >= 2 and 2 * a != N
    g = gcd(N, s * a + (s - 1) * N * (N - 1) // 2)
    z = [T(N, a, i, s) for i in range(1, N)]
    gens = [i * (z[i - 1] - z[N - i - 1]) % g for i in range(1, N)]
    if flags:
        degree = actual_degree(N, a, s)
        assert degree % g == 0
        print("Effective and actual degrees", degree // g, degree)
        print("Oriented weighted orders on root scale", z)
        print("Total generators in Z/g", gens)
    return g, g // gcd(g, *gens)


# Independent local count. Alternate over connected edge sets directly.
@lru_cache(None)
def connected_count(color):
    n = len(color)
    edges = [(i, j) for i, j in combinations(range(n), 2) if color[i] != color[j]]
    out = 0
    for mask in range(1 << len(edges)):
        parts = list(range(n))
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                parts = [parts[i] if a == parts[j] else a for a in parts]
        if len(set(parts)) == 1:
            out += (-1) ** mask.bit_count()
    return (-1) ** (n - 1) * out, len(edges)


def local():
    for s in (2, 3, 4, 5):
        for n in range(1, 6):
            a = b = 0
            for tail in product(range(s), repeat=n - 1):
                seq = (0,) + tail
                mu, edges = connected_count(tuple(seq.index(x) for x in seq))
                a += mu
                b += mu * edges
            assert (a, b) == (A(n, s), B(n, s))
    print("Direct connected-edge inclusion-exclusion agrees on all small cells.")


# Independent sum over integer partitions with actual multiplicities.
@lru_cache(None)
def partitions(n, h=1):
    if n == 0:
        return [()]
    return [(i,) + a for i in range(h, n + 1) for a in partitions(n - i, i)]


def multiplicity(p):
    return factorial(sum(p)) // (
        prod(factorial(i) for i in p) * prod(factorial(p.count(i)) for i in set(p))
    )


@lru_cache(None)
def volume(p, d):
    # Ehrhart leading coefficient by finite differences. Count constrained
    # integer compositions without inclusion-exclusion on upper bounds.
    def count(k):
        v = [1] + [0] * (k * d)
        for a in p:
            tail = 0
            w = []
            for i, x in enumerate(v):
                tail += x - (v[i - k * a - 1] if i > k * a else 0)
                w.append(tail)
            v = w
        return v[-1]

    j = len(p) - 1
    return sum((-1) ** (j - k) * comb(j, k) * count(k) for k in range(j + 1))


def direct(N, a, i, s, drow=None, sheets=False):
    common = A(i, s) * B(N - i, s) + B(i, s) * A(N - i, s) - A(i, s) * A(N - i, s)
    if sheets:
        common = A(i, s) * A(N - i, s)
    if drow is not None:
        m, l, d = i, N - i, drow
    elif i == a:
        return common
    elif i > a:
        m, l, d = i, N - i, a
    else:
        m, l, d = N - i, i, a - i
    for p in partitions(m):
        j = len(p) - 1
        if not j:
            continue
        vol = d ** j if drow is not None else volume(p, d)
        cells = p + (l,)
        marks = sum(
            B(v, s) * prod(A(k, s) for k in cells[:b] + cells[b + 1 :])
            for b, v in enumerate(cells)
        )
        if sheets:
            marks = prod(A(v, s) for v in cells)
        common += multiplicity(p) * s**j * vol * marks
    return common


def small():
    for N in range(4, 11):
        for s in range(2, 6):
            for a in range(1, N):
                for i in range(1, N):
                    assert T(N, a, i, s) == direct(N, a, i, s)
                    assert sheet_factor(N, a, i, s) == direct(N, a, i, s, sheets=True)
                if 2 * a == N:
                    assert gcd(N, s * a + (s - 1) * N * (N - 1) // 2) == N // 2
                    if N % 4 == 0:
                        bits = [i * direct(N, a, i, s) % 2 for i in range(1, N)]
                        assert any(bits) == (s % 2 == 0)
                else:
                    g, b = answer(N, a, s)
                    if g % 2 == 0:
                        assert b < g
            for d in range(1, 8):
                g = gcd(N, s * d + (s - 1) * N * (N - 1) // 2)
                z = [direct(N, None, i, s, drow=d) for i in range(1, N)]
                j = gcd(g, *(i * (z[i - 1] - z[N - i - 1]) for i in range(1, N)))
                assert g // j == (
                    2 if s % 2 == 0 and (s * d & -(s * d)) * 2 == (N & -N) else 1
                )
    assert [T(4, 1, i, 2) for i in range(1, 4)] == [3, 3, 9]
    assert answer(4, 1, 2) == (4, 2)
    assert actual_degree(4, 1, 2) == 4 * 194
    print("Ehrhart differences and explicit cells agree with the fast formula.")
    print("Row and paired tests pass through ten letters.")


def unbounded():
    # Full ordinary integer sums, not reduced congruence calculations.
    for p in [5, 7]:
        N = p * p
        i = T(N, p, 1, p)
        j = T(N, p, N - 1, p)
        assert (9 * (j - i) + p) % (p * p) == 0
        assert gcd(N, j - i) == p
        if p == 5:
            assert answer(N, p, p) == (p * p, p)
        print("N", N, "stretch", p, "end difference mod N", (j - i) % N)
    # Check larger powers by the full unreduced-in-dimension-one sum
    # with binomial coefficients retained for both cell sizes.
    for p, a in [(5, 2), (5, 3), (7, 2), (11, 1), (13, 1), (17, 1), (19, 1)]:
        s = p**a
        L = s * s - 1
        b = 1
        residue = 0
        for u in range(L + 1):
            # Recursive integer binomial, exact before reduction.
            if s <= u <= L - s:
                x, y = u, L - u
                residue += b * (
                    comb(x, 2) * pow(2, x - 2, p) + comb(y, 2) * pow(2, y - 2, p)
                )
                residue %= p
            if u < L:
                b = b * (L - u) // (u + 1)
        assert (9 * residue + 2) % p == 0
    print("End generators checked independently, including higher powers.")


def full():
    for N, t in [(15, 3), (27, 9), (81, 27)]:
        assert answer(N, t, 2) == (t, t)
        print("Full wreath, N", N, "kernel", t, "stretch 2")
    assert T(15, 3, 7, 2) == 302500840565 and T(15, 3, 8, 2) == 428333121069
    for p, a in [(5, 1), (7, 1), (11, 1), (13, 1), (17, 1), (5, 2)]:
        t = p**a
        N = 3 * t
        ok = []
        for s in range(2, p + 2):
            i = t - 1
            delta = T(N, t, i, s) - T(N, t, N - i, s)
            assert (delta - 2 * s * (2 * s - 1) * B(p - 1, s)) % p == 0
            if delta % p:
                ok.append(s if s % 3 else s + p)
        s = min(ok)
        assert answer(N, t, s) == (t, t)
        print("Full wreath, N", N, "kernel", t, "stretch", s)


if __name__ == "__main__":
    if len(sys.argv) == 4:
        print(
            "Kernel and total subgroup orders",
            answer(*map(int, sys.argv[1:]), flags=True),
        )
    else:
        local()
        small()
        unbounded()
        full()
