"""Spin tensor-square spectral equation from weights, norms and Galois controls."""

from itertools import product

from sage.all import QQ, pari, polygen, prod


x = polygen(QQ, "x")


def inverse_equation(c):
    return prod(x**2 - a**2 for a in c) - 4**len(c) * x**(2*len(c)-1)


def check_weights(n):
    v = [QQ(i+2) for i in range(n)]
    weights = [(sign, prod(t**e for t, e in zip(v, sign)))
               for sign in product((-1, 1), repeat=n)]
    spin = sum(m for _, m in weights)
    p = spin**2
    # z_i=v_i^2. Each Spin weight exponent of z_i is sign_i/2.
    c = [spin*sum(sign[i]*m for sign, m in weights) for i in range(n)]
    assert inverse_equation(c)(p) == 0
    assert all((p+h)/(p-h) == t**2 for h, t in zip(c, v))
    assert p == prod((t+1/t)**2 for t in v)


def check_sheet_products(c):
    q = inverse_equation(c)
    assert q.is_squarefree() and q[0] != 0
    algebra = q.parent().quotient(q, "p")
    p = algebra.gen()
    for h in c:
        z = (p+h)/(p-h)
        assert z.matrix().det() == -1


def order(polynomial):
    assert polynomial.is_irreducible()
    return int(pari(polynomial).polgalois()[0])


if __name__ == "__main__":
    for n in range(1, 7):
        check_weights(n)
        check_sheet_products(tuple(range(1, n+1)))
    ordered = inverse_equation((2, 3))
    unordered = x**4 - 16*x**3 + 3*x**2 + 7
    assert order(ordered) == order(unordered) == 24
    assert order(ordered(x**2)) == 192
    assert order(unordered(x**2)) == 384
    print("Spin weights and effective norm -1 passed in ranks 1 through 6.")
    print("Rank two Galois orders: effective 24, ordered lifts 192, unordered lifts 384.")
