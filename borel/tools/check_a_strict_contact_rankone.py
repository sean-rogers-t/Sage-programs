"""Exact quartic controls for A_STRICT_PINNED_CYCLES_REVIEW.md.

The coefficient of z^4 in the determinant with columns
exp(z X_j B)e_j is evaluated by Newton's trace identities.
A direct evaluation at the five interpolation nodes for s
extracts [s^2] with a rank-one R and off-block M, B=R+sM.
"""
from itertools import product
from random import Random

import sympy as sy


def det_degree_four(B, x):
    """Compute by power sums of the nonconstant column matrix."""
    C = [(B**j) * sy.diag(*(t**j for t in x)) / sy.factorial(j)
         for j in range(1, 5)]
    L = [sy.S.Zero] * 5
    for k in range(1, 5):
        for indices in product(range(1, 6 - k), repeat=k):
            d = sum(indices)
            if d > 4:
                continue
            A = sy.eye(B.rows)
            for i in indices:
                A *= C[i-1]
            L[d] += sy.Rational((-1)**(k-1), k) * A.trace()
    E = [sy.S.One]
    for j in range(1, 5):
        E.append(sum(i*L[i]*E[j-i] for i in range(1, j+1))/j)
    return E[4]


def verify_case(l, a, b, x):
    assert sum(l) == 0 and all(l)
    assert sum(b) * sum(x*y for x, y in zip(a, l)) == 0
    n = len(l) + 1
    R = sy.Matrix(n, n, lambda i, j: l[j] if max(i, j) < n-1 else 0)
    M = sy.zeros(n)
    M[:-1, -1] = sy.Matrix(a)
    M[-1, :-1] = sy.Matrix(b).T
    samples = {i: det_degree_four(R + i*M, x) for i in (-2, -1, 0, 1, 2)}
    c = (-samples[2]+16*samples[1]-30*samples[0]
         +16*samples[-1]-samples[-2])/24
    y = sy.Matrix([t-x[-1] for t in x[:-1]])
    y3 = y.applyfunc(lambda t: t**3)
    d = sy.Matrix([u*v for u, v in zip(a, l)])
    l = sy.Matrix(l)
    expected = (l.dot(y)*d.dot(y3)-d.dot(y)*l.dot(y3))*sum(b)/6
    assert sy.expand(c-expected) == 0
    return expected


def run():
    rng = Random(1921)
    l = [4, 2, -1, -5]
    a = [1, 4, 2, 2]
    b = [1, -1, 3, 1]
    Y = sy.symbols('Y0:4')
    H = verify_case(l, a, b, Y+(0,))
    rows = [sy.Poly(sy.diff(H, y), *Y) for y in Y]
    monomials = set().union(*(set(row.monoms()) for row in rows))
    assert sy.Matrix([[f.coeff_monomial(m) for f in rows] for m in monomials]).rank() == 4
    cases = 0
    for k in (4, 5, 7):
        make = lambda n: [rng.randrange(-5, 6) for _ in range(n)]
        for zero_side in ('left', 'right'):
            for _ in range(4):
                l = list(range(1, k))
                l += [-sum(l)]
                a, b, x = make(k), make(k), make(k+1)
                if zero_side == 'left':
                    b[0] -= sum(b)
                else:
                    a[0] -= sum(x*y for x, y in zip(a, l))
                verify_case(l, a, b, x)
                cases += 1
    print('symbolic full-rank quartic and', cases, 'numeric exact cases passed')


if __name__ == '__main__':
    run()
