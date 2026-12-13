"""Compute the F4 late-layer pole in Q(zeta_3)[T,U] by full character jets."""

from itertools import permutations

from sage.all import CartanMatrix, CyclotomicField, PolynomialRing, QQ, prod, vector
from audit_regular_ade import low_rows

K = CyclotomicField(3)
xi = K.gen()
B = PolynomialRing(K, names=("T", "U"))
T, U = B.gens()
R = PolynomialRing(B, "e")
e = R.gen()
A = CartanMatrix("F4")


def check(labels):
    _, q, P, p = labels
    assert p < q and P % 3 == 0 and p % 3 and q % 3
    c, b, _, a = map(K, A.inverse() * vector(QQ, [h - 1 for h in labels]))
    L = 1 + xi
    bs = -P / (1 - xi)
    r0 = bs * p * p * (xi**p - 1) / (P * L)
    cz = bs * q * q * (xi ** (2 * q) - 1) / P
    # Y=1; the remaining directions T and U are algebraically independent.
    expected_g = -c * r0 * (b - a + (12 * a / P if p == 2 else 0)) * T
    if q == p + 1:
        expected_g += a * c * cz * T**q
    expected = expected_g**2 / (b**4 * r0 * L)
    n = 2 * p + 3

    def cut(a):
        return a.truncate(n)

    def inv(a):
        c = 1 / K(a[0])
        z = 1 - c * a
        g = R(c)
        for _ in range(n - 1):
            g = cut(R(c) + z * g)
        assert cut(a * g) == 1
        return g

    def words(lab):
        return [
            (s * U ** j[0] * T ** j[1] * e ** sum(j), j[:2] + (t,) + j[3:])
            for j, t, s in low_rows("F4", lab, 2, n - 1)
        ]

    N = words(labels)
    D = words([1] * 4)
    h = list(map(K, A.inverse() * vector(QQ, [v - 1 for v in labels])))

    def actual(w):
        def moments(x, rows):
            powers = [R.one()]
            for _ in range(max(j[2] for term, j in rows)):
                powers.append(cut(x * powers[-1]))
            vals = [(cut(term * powers[j[2]]), j) for term, j in rows]
            return lambda *idx: sum(v * prod(j[k] for k in idx) for v, j in vals)

        x = R(xi)
        for _ in range(n.bit_length() + 1):
            num, den = moments(x, N), moments(x, D)
            val = num() - w * den()
            if not cut(val):
                break
            x = cut(x - x * val * inv(num(2) - w * den(2)))
        assert cut(val) == 0
        d = inv(den())
        grad = [cut((num(i) - w * den(i)) * d) for i in range(4)]
        mat = {}
        for i in range(4):
            for j in range(4):
                second = cut(
                    (num(i, j) - grad[i] * den(j) - grad[j] * den(i) - w * den(i, j))
                    * d
                )
                mat[i, j] = cut(
                    second - h[i] * grad[j] - h[j] * grad[i] + h[i] * h[j] * w
                )
        ans = R.zero()
        for perm in permutations(range(4)):
            sign = (-1) ** sum(
                perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4)
            )
            value = R(sign)
            for i in range(4):
                value = cut(value * mat[i, perm[i]])
            ans += value
        return cut(ans)

    scale = e ** (p - 1)
    # The leading determinant at order 2p is quadratic in the scaled value.
    derivative = (actual(scale * (r0 + 1))[2 * p] - actual(scale * (r0 - 1))[2 * p]) / 2
    assert derivative == U * K(derivative(T=0, U=1)) and derivative != 0
    value = actual(scale * r0)
    assert value.valuation() >= 2 * p + 1
    first = B(-value[2 * p + 1] / derivative)
    value = actual(scale * (r0 + e * first))
    assert value.valuation() >= 2 * p + 2
    corrected = B(-U * value[2 * p + 2] / derivative)
    residue = B(corrected.subs({U: 0}))
    assert residue == expected and residue[2, 0] != 0
    print(labels, "exact residue", residue, flush=True)


if __name__ == "__main__":
    check([2, 4, 3, 2])
    check([2, 5, 3, 4])
