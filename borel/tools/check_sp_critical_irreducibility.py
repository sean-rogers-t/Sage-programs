"""Exact symplectic plane sections; add --orthogonal for the B,D base cases."""

import argparse
from itertools import product
from sage.all import GF, PolynomialRing, diagonal_matrix, matrix, prod


def check(n, family="C"):
    field = GF(101)
    ring = PolynomialRing(field, names=("X", "Y"))
    X, Y = ring.gens()
    coefficients = [(1, 3, 4), (3, 7, 11), (5, 19, 23), (13, 17, 31),
                    (29, 7, 13), (31, 53, 71)]
    z = [a*X+b*Y+c for a,b,c in coefficients[:n]]
    m = prod(z)
    x = [m*zi + m//zi for zi in z]
    w = [m*zi - m//zi for zi in z]
    tau = sum(x) + (m if family=="B" else 0)
    if family == "C":
        h = [2*xi**2+tau*xi-4*m**2 for xi in x]
        cancel_power = n-1
        expected_degree = n*(n+3)
    else:
        h = [tau*xi-2*xi**2+4*m**2 for xi in x]
        cancel_power = n
        expected_degree = 7 if n == 2 else n*(n+2)
    diag = prod(h)
    numerator = diag + sum(w[i]**2 * (diag//h[i]) for i in range(n))
    gram = matrix(ring, n, n, lambda i,j: w[i]*w[j])
    assert numerator == (diagonal_matrix(ring, h)+gram).det()
    jacobian, remainder = numerator.quo_rem(m**cancel_power)
    assert not remainder
    assert jacobian.total_degree() == expected_degree
    factors = [(p.total_degree(), e) for p,e in jacobian.factor()]
    assert factors == [(expected_degree, 1)], factors
    dx, dy = jacobian.derivative(X), jacobian.derivative(Y)
    for a,b in product(field, repeat=2):
        if jacobian(a,b)==0 and (dx(a,b)!=0 or dy(a,b)!=0):
            print(f"{family}_{n}: absolutely irreducible degree-{expected_degree} section, "
                  f"smooth F101 point ({a},{b}).")
            return
    raise AssertionError("no smooth rational point")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orthogonal", action="store_true")
    args = parser.parse_args()
    if args.orthogonal:
        for n in range(2, 7):
            check(n, "B")
            if n >= 4:
                check(n, "D")
    else:
        for n in (2, 3, 4):
            check(n)
