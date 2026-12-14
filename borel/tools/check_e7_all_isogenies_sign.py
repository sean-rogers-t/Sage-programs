"""Lattice and sign controls for E7_ALL_ISOGENIES_SIGN.md.

All operations are over integers or the rationals. No Weyl-group data
other than the Dynkin graph are supplied.
"""

from fractions import Fraction
from itertools import product
from math import gcd

I = tuple(range(7))
D = I[1:]
EDGES = {(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)}
C = tuple(
    tuple(2 * int(i == j) - int((min(i, j), max(i, j)) in EDGES) for j in I) for i in I
)


def unit(i):
    return tuple(int(i == j) for j in I)


def mul(v, n):
    return tuple(x * n for x in v)


def mod(v, n=2):
    return tuple(x % n for x in v)


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def dynkin(v):
    return tuple(dot(row, v) for row in C)


def coroots(v):
    A = [list(map(Fraction, C[i] + (v[i],))) for i in I]
    for i in I:
        # Positive definiteness guarantees nonzero pivots.
        A[i] = [x / A[i][i] for x in A[i]]
        for j in I:
            if j != i:
                A[j] = [a - A[j][i] * b for a, b in zip(A[j], A[i])]
    result = tuple(row[-1] for row in A)
    assert dynkin(result) == v
    return result


def integral(v):
    w = tuple(int(a) for a in v)
    assert v == w
    return w


def orbit(v, nodes, act):
    queue = [v]
    seen = set(queue)
    for w in queue:
        for i in nodes:
            x = act(w, i)
            if x not in seen:
                queue.append(x)
                seen.add(x)
    return seen


def reflect_label(v, i):
    return add(v, mul(C[i], -v[i]))


def reflect_binary(v, i):
    return mod(add(v, mul(unit(i), -dot(C[i], v))))


def fundamental_sizes(nodes):
    def projected(v, i):
        w = reflect_label(v, i)
        return tuple(x if j in nodes else 0 for j, x in enumerate(w))

    return [len(orbit(unit(i), nodes, projected)) for i in nodes]


def lattice():
    zero = (0,) * 7
    b = (0, 1, 0, 0, 1, 0, 1)
    mu = unit(6)
    theta = integral(coroots(unit(0)))
    assert theta == (2, 2, 3, 4, 3, 2, 1)
    assert dot(mu, theta) == dot(mu, b) == 1
    beta = add(mu, mul(C[0], -1))
    assert dot(beta, theta) == 0 and dot(beta, b) % 2 == 1
    sizes = fundamental_sizes(I)
    assert sizes == [126, 576, 2016, 10080, 4032, 756, 56]
    assert [j for j in I if sizes[j] % 4] == [0]
    for j in I:
        c = mod(integral(coroots(mul(unit(j), 2))))
        assert c == mul(b, b[j])
        if c == b:
            assert sizes[j] % 8 == 0
    O = orbit(unit(0), I, reflect_label)
    positive = {integral(coroots(v)) for v in O if all(x >= 0 for x in coroots(v))}
    assert len(positive) == 63
    total = tuple(sum(v[j] for v in positive) for j in I)
    assert dynkin(total) == (2,) * 7 and mod(total) == b
    binary = set(product(range(2), repeat=7))
    fixed = {v for v in binary if mod(dynkin(v)) == zero}
    fixed_D = {v for v in binary if mod(dynkin(v))[1:] == zero[1:]}
    assert fixed == {b, zero}
    assert fixed_D == {b, zero, mod(theta), mod(add(theta, b))}
    binary.remove(zero)
    binary_sizes = []
    while binary:
        R = orbit(min(binary), I, reflect_binary)
        assert R <= binary
        binary -= R
        binary_sizes.append(len(R))
    assert sorted(binary_sizes) == [1, 63, 63]
    print("E7 coweights", sizes, "binary", sorted(binary_sizes))
    D_sizes = fundamental_sizes(D)
    assert D_sizes == [32, 32, 240, 160, 60, 12]
    assert all(s % 4 == 0 for s in D_sizes)
    assert mod(add(C[1], C[2])) == unit(0)
    print("D6 coweights", D_sizes, "sum of positive coroots", total)


def sign_controls():
    # At each hyperplane the powers of i agree modulo 4.
    for entries in product(range(-4, 5), repeat=4):
        n = sum(entries)
        if n % 2:
            continue
        negative = sum(e for e in entries if e < 0)
        assert (n + 2 * negative - sum(map(abs, entries))) % 4 == 0

    # Check both parity classes of a and d (coprime), both parities
    # of r and all exponents e modulo 8 including negative orders.
    count = 0
    for a, d, r in product(range(1, 9), range(1, 9), range(1, 3)):
        if gcd(a, d) != 1:
            continue
        epsilon = (a + d) % 2
        # c^mu has exponent a+d, c^beta has exponent d in mu_(2d).
        assert (d * (a + d) - epsilon * d) % (2 * d) == 0
        assert gcd(gcd(a + d, d), 2 * d) == 1
        for e in range(-8, 9):
            if (2 * e + 4 * a * r) % 8 == 0:
                assert e % 2 == 0
                assert (abs(e) // 2 + epsilon * r - d * r) % 2 == 0
                count += 1
    print("root cancellation controls", count)


if __name__ == "__main__":
    lattice()
    sign_controls()
    print("PASS E7 isogenies sign")
