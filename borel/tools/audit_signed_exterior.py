"""Tests of axial exterior-fold separation, independent of compactification."""

from itertools import product
from sage.all import (
    GaussianIntegers,
    PolynomialRing,
    QQ,
    WeylCharacterRing,
    ZZ,
    prod,
    vector,
)


def separation(m):
    # Fix z_1=0,z_2=1 and clear row denominators. Exclude all diagonals.
    R = PolynomialRing(QQ, ["u"] + ["z%d" % i for i in range(3, m + 1)])
    u, *z = R.gens()
    z = [R(0), R(1)] + z
    b = [2, 3, 7, 11, 19][:m]
    L = [
        sum(b[l] * (b[j] - b[l]) / (z[j] - z[l]) for l in range(m) if l != j)
        for j in range(m)
    ]
    V = prod(z[j] - z[l] for j in range(m) for l in range(j))
    I = R.ideal([u * V - 1] + [R((e - L[0]).numerator()) for e in L[1:]])
    assert R.one() in I
    print("distinct positions excluded", m, flush=True)


def check(letter, n, k):
    A = WeylCharacterRing(letter + str(n), style="coroots")
    highest = [0] * n
    highest[k - 1] = 1
    if k == n and letter == "B":
        highest[-1] = 2
    if k == n - 1 and letter == "D":
        highest[-1] = 1
    K = GaussianIntegers().fraction_field()
    I = K.gen()
    assert I**2 == -1
    weights = [
        (vector(K, w.to_vector()), tuple(map(ZZ, w.to_vector())), K(m))
        for w, m in A(*highest).weight_multiplicities().items()
    ]
    assert all(max(map(abs, w)) <= 1 for _, w, _ in weights)

    def terms(t):
        return [(v, m * prod(a**e for a, e in zip(t, w))) for v, w, m in weights]

    def eval_map(t):
        p = terms(t)
        return sum(u * v for v, u in p), sum(u * v.column() * v.row() for v, u in p)

    t = [K(j + 2) for j in range(n)]
    F, H = eval_map(t)
    x = [a + 1 / a for a in t]
    y = [a - 1 / a for a in t]
    for j in range(n):
        assert H[j, j] * y[j] == F[j] * x[j]
        for l in range(j):
            assert H[j, l] * (x[l] - x[j]) == y[l] * F[j] - y[j] * F[l]

    t = [I] + [K.one()] * (n - 1)
    F, H = eval_map(t)
    assert F[0] and not any(F[1:])
    assert H.is_diagonal() and not H[0, 0] and H.rank() == n - 1
    p = terms(t)

    def third(a, b, c):
        return sum(u * v[a] * v[b] * v[c] for v, u in p)

    assert third(0, 0, 0) == F[0]
    c = -third(0, 1, 1) / H[1, 1] ** 2
    assert c
    for j in range(1, n):
        for l in range(1, n):
            assert -third(0, j, l) == int(j == l) * c * H[j, j] * H[l, l]

    # Exhaust candidate interior limits directly on the original weights.
    accepted = []
    for signs in product([1, -1], repeat=n):
        ts = [a * b for a, b in zip(t, signs)]
        if sum(u * v[0] for v, u in terms(ts)) == F[0]:
            accepted.append(signs)
    expected = [(1,) * n]
    if letter != "B":
        expected.append(((-1) ** (k - 1),) + (-1,) * (n - 1))
    assert sorted(accepted) == sorted(expected)
    print(letter, n, k, "weights", len(weights), "a", F[0], "c", c, flush=True)


if __name__ == "__main__":
    for m in range(2, 6):
        separation(m)
    for n in (3, 4, 5):
        for letter in "BCD":
            if letter == "D" and n == 3:
                continue
            for k in range(2, n + int(letter != "D")):
                check(letter, n, k)
