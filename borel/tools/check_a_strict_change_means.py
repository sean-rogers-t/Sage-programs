"""Exact controls for the velocity moments and the shifted cluster transfer.

Run python -B tools/check_a_strict_change_means.py from borel.
These check the local algebra, not existence or exclusion of moving families.
"""

from itertools import permutations, product
from math import prod

import sympy as s


def pair_expansion():
    # Check the entrywise asymmetry, before taking residues, against
    # diagonal matrix products, not against the later skew equations.
    B = s.Matrix(3, 3, s.symbols("b0:9"))
    F = s.diag(*s.symbols("f0:3"))
    R = B**2*F-B*F*B
    terms = B.multiply_elementwise(R.T)
    for i in range(3):
        for j in range(3):
            direct = sum((F[i, i]-F[l, l])*B[i, j]*B[j, l]*B[l, i]
                         for l in range(3))
            assert s.expand(terms[i, j]-direct) == 0
        first = sum(terms[i, j] for j in range(3))
        second = sum((F[i, i]+F[j, j])*terms[i, j]
                     + (F[i, i]-F[j, j])*terms[j, i] for j in range(3))
        for W, check in [(F, first), (F**2, second)]:
            assert s.expand((B**3*W-B**2*W*B)[i, i]-check) == 0
    e = s.Matrix(3, 3, s.symbols("e0:9"))
    skew = e - e.T
    for i in range(3):
        projection = sum((F[i, i]+F[j, j])*skew[i, j]
                         + (F[i, i]-F[j, j])*skew[j, i] for j in range(3))
        assert s.expand(projection-2*(skew*F*s.ones(3, 1))[i]) == 0
    print("weighted commutators, pair terms and skew projection passed")


def actual_derivatives():
    # Move genuine Laurent evaluation columns. The chosen log velocity
    # vanishes on a reference and the isolated slot, including negative letters.
    eps = s.Rational(2, 3)
    velocity = s.diag(0, eps**3, -5*eps**3, 3*eps**4, 0)
    slots = s.Matrix([2, -7, 3, 13, -5])
    orders = [(7, 3, 0, -2, -8), (2, 1, 0, -1, -2)]
    p, r = 5, 3
    for frequencies in orders:
        theta = s.diag(*frequencies)
        E = s.Matrix(5, 5, lambda i, j: slots[j]**frequencies[i])
        adj = E.inv()
        B = eps**p * adj*theta*E
        dE = theta*E*velocity
        tangent = p*B + eps**p * adj*theta*dE - adj*dE*B
        F = velocity/eps**r
        R = B*(B*F-F*B)
        assert R == eps**(p-r)*(tangent-p*B)
        for i, j in permutations(range(5), 2):
            pair_prime = tangent[i, j]*B[j, i]+B[i, j]*tangent[j, i]
            assert (R[i, j]*B[j, i]+B[i, j]*R[j, i]
                    == eps**(p-r)*(pair_prime-2*p*B[i, j]*B[j, i]))
        if frequencies == orders[1]:
            for i, j, l in permutations(range(5), 3):
                num = eps**(3*p)*slots[i]*slots[j]*slots[l]
                den = (slots[j]-slots[i])*(slots[l]-slots[j])*(slots[i]-slots[l])
                assert B[i, j]*B[j, l]*B[l, i] == num/den
    print("actual evaluation-column derivatives and reference triangle signs passed")


def orders_and_ratios():
    B = s.Matrix(4, 4, s.symbols("b0:16"))

    def cycle(*slots):
        return prod(B[i, j] for i, j in zip(slots, slots[1:]+slots[:1]))

    for i, h, j, l in permutations(range(4)):
        # Replace i by h in a distant triangle via two nearer triangles.
        assert cycle(i, j, l)/cycle(h, j, l) == (
            cycle(h, i, j)*cycle(i, h, l)
            / (cycle(h, j)*cycle(h, l)*cycle(i, h)))
    seen = [0, 0, 0]
    for d in range(3, 24):
        for x, y, z in product(range(1, (d+1)//2), repeat=3):
            largest = max(x, y, z)
            if (x, y, z).count(largest) == 1:
                continue
            total = x+y+z
            assert min(d, total)+d-2*max(x, y) > d
            assert 2*total+d-2*largest >= total+d
            seen[(total > d) - (total < d)+1] += 1
        for shift in range(1, d+2):
            for h in range(1, (d+1)//2):
                assert min(d-2*h, d-shift) > d-shift-2*h
    assert all(seen)
    print("triangle ratio and comparison orders below, at and above threshold", seen)


def moment_elimination():
    x, y = s.symbols("xi eta")
    block = s.Matrix([[x, 0], [0, y], [y, 2*x]])
    assert {block[list(I), :].det() for I in [(0, 1), (0, 2), (1, 2)]} == {
        x*y, 2*x**2, -y**2}
    f, v, var, a, b, mean, r, norm = s.symbols("f v var a b mean r S")
    kappa = (2*f*x-y)/(f**2+var)
    dl = -kappa*(v-mean)
    shifted = (f**2-var)*dl+y*v-f*(2*f*dl+2*x*v)
    assert s.cancel(shifted-(y-2*f*x)*mean) == 0
    m = a-2*dl/(norm*v)
    mr = m.subs(v, r)
    assert s.cancel(v*(m+b)-r*(mr+b)-(v-r)*(a+2*kappa/norm+b)) == 0
    print("moment equations, centered eigenvalue and third-cluster compression passed")


def shifted_transfer():
    z, q, h, tau, scalar = s.symbols("z q h tau c")
    A = s.Matrix([[z, z], [-z, -z]])
    C = s.diag(2*z+tau*q, -2*z-tau*q)-A-s.eye(2)*scalar
    assert C.trace() == -2*scalar
    assert s.expand(C.det()-scalar**2+tau*q*(tau*q+2*z)) == 0
    X = s.Matrix(2, 2, s.symbols("x0:4"))
    opposite = s.Matrix(2, 2, lambda i, j: (-1)**(i+j)*q*h/X[j, i])
    assert s.cancel(opposite.det()*prod(X)+(q*h)**2*X.det()) == 0
    # Check the nilpotent case against transpose jet evaluation at 0,1.
    L = s.Matrix([[1, 1], [0, 1]])
    assert L.inv()*s.Matrix([[0, 0], [1, 1]]) == A.subs(z, -1)
    print("shifted transfer trace, determinant and reciprocal rank passed")


if __name__ == "__main__":
    pair_expansion()
    actual_derivatives()
    orders_and_ratios()
    moment_elimination()
    shifted_transfer()
