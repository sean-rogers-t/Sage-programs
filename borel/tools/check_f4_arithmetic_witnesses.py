"""Verify the F4 monodromy witnesses by independent polynomial arithmetic.

Run with Python and NumPy. No Sage, Gröbner basis or factorization oracle.
All polynomials have coefficients in ascending order.
"""

from itertools import combinations, permutations, product
from pathlib import Path
import json
import math
import numpy as np

P, N = 32003, 384
EXPECTED = {
    (1, 2, 3, 5): [1, 5, 23, 132, 223],
    (1, 2, 3, 8): [1, 1, 10, 15, 42, 49, 90, 176],
}


def trim(a):
    idx = np.flatnonzero(a)
    return a[: idx[-1] + 1] if len(idx) else a[:0]


def gcd_degree(a, b):
    a, b = trim(a.copy()), trim(b.copy())
    while len(b):
        inv = pow(int(b[-1]), -1, P)
        while len(a) >= len(b):
            tail = a[-len(b) :]
            tail[:] = (tail - (int(a[-1]) * inv % P) * b) % P
            a = trim(a)
        a, b = b, a
    return len(a) - 1


class Algebra:
    """Fp[q]/(f) with f monic. Multiply using reversed polynomial division."""

    def __init__(self, f):
        self.f = f
        self.one = np.zeros(N, dtype=np.int64)
        self.one[0] = 1
        self.q = np.roll(self.one, 1)
        # Reciprocal of reversed f modulo q^N.
        self.recip = self.one.copy()
        for k in range(1, N):
            self.recip[k] = -np.dot(self.recip[:k], f[N - k : N]) % P

    def mul(self, a, b):
        # The degree bound and reduction of both inputs before convolution
        # bound each coefficient by (N+1)*(P-1)^2 < 2^39.
        c = np.convolve(a % P, b % P) % P
        quot = (np.convolve(c[N:][::-1], self.recip)[: N - 1] % P)[::-1]
        rem = (c - np.convolve(quot, self.f)) % P
        assert not rem[N:].any()
        return rem[:N]

    def prod(self, args):
        x = self.one
        for a in args:
            x = self.mul(x, a)
        return x

    def power(self, a, e):
        result = self.one
        for bit in bin(e)[2:]:
            result = self.mul(result, result)
            if bit == "1":
                result = self.mul(result, a)
        return result

    def unit(self, a):
        return gcd_degree(self.f, a % P) == 0

    def verify_degrees(self, expected):
        # deg gcd(f,q^(p^k)-q) counts the roots defined over F_(p^k).
        # Check every divisor of each claimed degree. Inverting the divisor
        # sums then forces each claimed count. Their total exhausts f.
        tests = {k for d in expected for k in range(1, d + 1) if d % k == 0}
        x = self.q
        for k in range(1, max(tests) + 1):
            x = self.power(x, P)
            if k in tests:
                got = gcd_degree(self.f, (x - self.q) % P)
                assert got == sum(d for d in expected if k % d == 0), (k, got)
        assert sum(expected) == N


def doubled_roots():
    for size in (1, 2):
        for support in combinations(range(4), size):
            for signs in product((-2, 2), repeat=size):
                v = [0] * 4
                for i, s in zip(support, signs):
                    v[i] = s
                yield tuple(v)
    yield from product((-1, 1), repeat=4)


def determinant(R, J):
    out = np.zeros(N, dtype=np.int64)
    for perm in permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(4), 2))
        out += (-1) ** inversions * R.prod(J[i, j] for i, j in enumerate(perm))
    return out % P


def check(row):
    h = tuple(row["target"])
    f = np.array(row["modulus"], dtype=np.int64)
    assert len(f) == N + 1 and f[-1] == 1 and ((0 <= f) & (f < P)).all()
    R = Algebra(f)
    assert R.unit(f[1:] * np.arange(1, N + 1, dtype=np.int64))
    z = [np.array(row[s], dtype=np.int64) for s in ("z1", "z2", "z3", "z4")]
    u = np.array(row["u"], dtype=np.int64)
    for t in (*z, u):
        assert len(t) == N and ((0 <= t) & (t < P)).all() and R.unit(t)
    D = R.prod(z)
    assert np.array_equal(R.mul(u, u), D)
    assert np.array_equal((u + 2 * z[0] + 3 * z[1]) % P, R.q)
    # Sum the 48 roots directly. Each monomial is scaled by the same unit u*D.
    scaled = R.mul(u, D)
    value = np.zeros((4, N), dtype=np.int64)
    J = np.zeros((4, 4, N), dtype=np.int64)
    roots = list(doubled_roots())
    assert len(set(roots)) == 48
    for v in roots:
        if abs(v[0]) == 1:
            m = R.mul(D, R.prod(t for t, s in zip(z, v) if s > 0))
        else:
            m = R.mul(u, R.prod(t for t, s in zip(z, v) for _ in range(1 + s // 2)))
        a = np.array(v, dtype=np.int64)
        value += a[:, None] * m
        J += np.outer(a, a)[:, :, None] * m
    for i in range(4):
        assert not ((value[i] - 36 * h[i] * scaled) % P).any()
    assert R.unit(determinant(R, J))
    R.verify_degrees(EXPECTED[h])
    print("Verified", h, EXPECTED[h], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run this verifier")
    data = json.loads(
        Path(__file__).with_name("f4_arithmetic_witnesses.json").read_text()
    )
    assert data["prime"] == P and all(P % d for d in range(2, math.isqrt(P) + 1))
    assert [tuple(row["target"]) for row in data["witnesses"]] == list(EXPECTED)
    for item in data["witnesses"]:
        check(item)
    assert all(223 % d for d in range(2, math.isqrt(223) + 1))
    assert N // 2 < 223 <= N - 3 and 223 in next(iter(EXPECTED.values()))
    assert {(N - len(c)) % 2 for c in EXPECTED.values()} == {0, 1}
    print("Both signs and an isolatable Jordan prime at p =", P)
