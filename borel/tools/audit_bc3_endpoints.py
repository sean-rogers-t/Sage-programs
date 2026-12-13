"""Check the cancellation test on vector-axis arcs of signed alternants."""

from itertools import permutations, product
from sage.all import (
    CyclotomicField,
    Permutation,
    PolynomialRing,
    QQ,
    ZZ,
    matrix,
    prod,
    vector,
)


def check(m, p, q, r, h):
    a = QQ(m) / 2
    k = vector(QQ, [p + q + a * r, q + a * r, a * r])
    lm = k - vector(QQ, [2 + a, 1 + a, a])
    # Coordinates ordered x,y,z as in the vector-axis edge proof.
    weight = vector(QQ, [sum(lm) / m, lm[0] + lm[1], lm[0]])
    ax, ay, az = weight
    assert az * (p + q) == ay * p
    K = CyclotomicField(h)
    x = K.zeta(h)
    assert x**r == x ** (2 * q // m) == 1 and x ** (2 * p // m) != 1
    L = sum(x**j for j in range(2 // m + 1))
    if L:
        s, coeff, order = 1, -L * (az / ay) ** 2, 2
    else:
        base = 3 if m == 1 else 4
        s = min(q, base)
        E = int(s == base) - (1 + 2 * QQ(q) / (m * r)) * int(s == q)
        coeff = -s * s * E * (az / ay) ** 2
        order = min(q, m * r, 2 * s)
    # Evaluate all needed Laurent derivatives directly on the chart arc.
    # No implicit graph formulas for the determinant are used here.
    M = p + q + s * p
    cutoff = M + order + 1
    R = PolynomialRing(K, "u")
    u = R.gen()
    rows = []
    for perm in permutations(range(3)):
        parity = Permutation([i + 1 for i in perm]).signature()
        for signs in product([1, -1], repeat=3):
            v = [k[i] * eps for i, eps in zip(perm, signs)]
            power = (
                ZZ((sum(k) - sum(v)) / m),
                ZZ(k[0] + k[1] - v[0] - v[1]),
                ZZ(k[0] - v[0]),
            )
            rows.append((parity * prod(signs), power))

    def cut(f):
        return R(f).truncate(cutoff)

    def numerator(x_arc, indices):
        ans = R.zero()
        for sign, power in rows:
            i, j, l = power
            if j + s * l >= cutoff or any(power[t] == 0 for t in indices):
                continue
            # The displacement has order M, so its square is zero to
            # the working precision.
            xp = x**i + i * x ** (i - 1) * (x_arc - x)
            ans += (
                sign
                * prod(power[t] for t in indices)
                * coeff**l
                * xp
                * u ** (j + s * l)
            )
        return cut(ans)

    # Solve N=0 exactly to the requested precision by series Newton.
    xa = R(x)
    n0 = numerator(xa, [])
    slope = numerator(xa, [0])
    assert n0.valuation() == M and slope[0]
    xa = cut(xa - x * n0 * slope.truncate(order + 1).inverse_mod(u ** (order + 1)))
    assert numerator(xa, []) == 0
    # Use the root lattice independently to avoid hand assumptions at a double bond.
    from sage.all import RootSystem

    roots = [
        tuple(reversed(alpha.to_vector()))
        for alpha in RootSystem("B3" if m == 1 else "C3")
        .root_lattice()
        .positive_roots()
    ]
    g = list(map(R, weight))
    for root in roots:
        i, j, l = root
        t = R(x**i * u ** (j + s * l) * coeff**l).truncate(order + 1)
        deriv = (-t * (1 - t).inverse_mod(u ** (order + 1))).truncate(order + 1)
        g = [a + root[i] * deriv for i, a in enumerate(g)]
    # On N=0 the Hessian is (up to a unit) N''-g N'^t-N' g^t.
    V = [numerator(xa, [i]) for i in range(3)]
    H = matrix(
        [
            [cut(numerator(xa, [i, j]) - g[i] * V[j] - g[j] * V[i]) for j in range(3)]
            for i in range(3)
        ]
    )
    # In every determinant term at least one entry from the angular
    # two-by-two block occurs. All of those start in order M, since
    # swapping the last sign cancels every earlier numerator term and
    # its angular derivatives. Thus truncating g after order terms
    # above has no effect on this determinant through order M+order.
    assert all(not H[i, j] or H[i, j].valuation() >= M for i in (1, 2) for j in (1, 2))
    J = cut(
        sum(
            H[0, j]
            * (
                H[1, (j + 1) % 3] * H[2, (j + 2) % 3]
                - H[2, (j + 1) % 3] * H[1, (j + 2) % 3]
            )
            for j in range(3)
        )
    )
    assert J.valuation() == M + order
    print("BC", m, p, q, r, "root order", h, "arc order", J.valuation(), flush=True)


if __name__ == "__main__":
    for data in [
        (1, 7, 3, 6, 6),
        (1, 4, 3, 15, 3),
        (1, 8, 6, 33, 3),
        (1, 100, 12, 6, 3),
        (1, 13, 9, 39, 3),
        (2, 6, 4, 8, 4),
        (2, 3, 2, 4, 2),
        (2, 55, 10, 4, 2),
        (2, 13, 10, 32, 2),
        (2, 15, 8, 10, 2),
    ]:
        check(*data)
