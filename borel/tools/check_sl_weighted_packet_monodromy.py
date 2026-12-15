"""Exact tests of weighted adjoint SL class packets. Run using sage -python."""

from itertools import product
from sage.all import QQ, identity_matrix, matrix, pari, polygen, prod


a = polygen(QQ, "a")


def scalar_norm(weights, target):
    add = matrix(a.parent(), 1, 1)
    for weight, value in zip(weights, target):
        block = weight*matrix(a.parent(), [[0, value**2 + 4*a], [1, 0]])
        add = (add.tensor_product(identity_matrix(a.parent(), 2))
               + identity_matrix(a.parent(), add.nrows()).tensor_product(block))
    return (2*a*identity_matrix(a.parent(), add.nrows()) - add).det().monic()


def check_effective_groups():
    # Unconstrained c (an inactive block can absorb the trace).
    for weights, target, expected in [([1, 1], [2, 5], 24),
                                      ([1, 1, 1], [2, 5, 11], 40320),
                                      ([1, 1, 2], [4, 8, -9], 40320)]:
        norm = scalar_norm(weights, target)
        assert norm.is_irreducible()
        assert int(pari(norm).polgalois()[0]) == expected
        half = prod(sum(i*j*h for i, j, h in zip((1,)+signs, weights, target))
                    for signs in product([1, -1], repeat=len(weights)-1))
        assert norm(0) == (half / QQ(2)**(2**(len(weights)-1)))**2


def two_block_check(m, n, k, l):
    A, B, C, J = k*n+l*m, k*m+l*n, m*n, m*m+n*n
    numerator = (a**2-1)*(A*(a**2+1)+2*B*a)
    denominator = 2*a*(m*a+n)*(m+n*a)
    degree = (numerator // numerator.gcd(denominator)).degree()
    assert degree == (2 if m*l == n*k else 4)
    if m*l != n*k:
        for target in range(1, 15):
            polynomial = numerator - target*denominator
            if polynomial.is_irreducible() and int(pari(polynomial.monic()).polgalois()[0]) == 24:
                break
        else:
            raise AssertionError((m,n,k,l))
    for u in map(QQ, [2, 3, 5]):
        R = u*(m*u+n)/(m+n*u)
        x2 = (k*u+l+R*(k/u+l))/(2*R)
        x1, p = u*x2, x2*x2*R
        c1, c2 = x1-p/x1, x2-p/x2
        assert m*c1+n*c2 == 0 and 2*p == k*(x1+p/x1) + l*(x2+p/x2)
        assert c1/n == numerator(u)/denominator(u)
        q = (m+n-k-l)//2
        assert (-p)**q*x1**k*x2**l == (-1)**q*x2**(m+n)*R**q*u**k


def equal_blocks():
    for m, k, l in [(5, 1, 3), (4, 2, 2), (7, 5, 3)]:
        q = m - (k+l)//2
        for sign in [-1, 1]:
            K = k+sign*l
            if K == 0:
                continue
            for u in map(QQ, [2, 3, 5]):
                x = K*(u+1)/2
                p, c = x*x/u, K*(u-1/u)/2
                other = p/x if sign == 1 else -x
                exponent = q+l if sign == 1 else q
                assert x-p/x == c and other-p/other == -c
                assert ((-p)**q*x**k*other**l / (x**(2*m)/u**exponent)) in [-1,1]


if __name__ == "__main__":
    check_effective_groups()
    for pair in [(4,3,2,1),(5,3,1,1),(5,4,3,4),(6,3,2,1)]:
        two_block_check(*pair)
    equal_blocks()
    print("Verified 3 effective groups, 4 two-block maps and 5 equal-block components.")

