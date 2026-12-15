"""Additional exact audit of F4 geometry. Run with Python and SymPy."""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

import sympy as s

from check_f4_mixed_geometry import d, euclidean_data, hessian, zero


def basis_cases(inverse, roots):
    for order in ("23", "123", "234", "1234"):
        active = [int(z) - 1 for z in order]
        letters = s.Matrix.hstack(*(s.Matrix(c) for c, _, _ in roots
                                     if sum(c[i] for i in active) == 1))
        assert abs(letters.det()) == 1
        coefficients = letters.inv() * inverse[:, active]
        assert all(h > 0 for h in coefficients)
        assert all(sum(coefficients[:, i]) == sum(inverse[j, k] for j in active)
                   for i, k in enumerate(active))
        assert all(2 * sum(inverse[:, j]) <= 3 * sum(coefficients[:, i])
                   for i, j in enumerate(active))
        assert sum(coefficients) >= 24
        print(order, "minimum H/g", sum(coefficients))


def lower_roots(roots):
    x, z, n = s.symbols("x z n")
    for h, (p, i, q, r) in enumerate(((0, 1, 2, 3), (3, 2, 1, 0)), start=1):
        first, second = (
            sum(x**c[i] * z**(grade - 2*c[r]) for c, _, _ in roots
                if c[p] == 0 and c[q] == grade)
            for grade in (1, 2)
        )
        poly = lambda k: sum(x**j for j in range(k + 1))
        assert zero(first - poly(h)*(z + 1/z))
        second_grade = (second + (first.subs({x: x**2, z: z**2}) - first**2)/2
                        + poly(2*h))
        assert zero(second_grade + x*(h - 1)*poly(2)*(z**2 + 1 + 1/z**2))
    # Impose the root-of-unity condition formally with b=x^n before evaluation.
    b = s.symbols("b")
    D = lambda expr: d(expr, x) + n*d(expr, b)
    S = (1 - x*b)/(1 - x)
    H = D(D(S)/S).subs(b, 1)
    assert zero(H + n*(n + 2)*x/(1 - x)**2)
    assert zero(D(S).subs(b, 1)**2/H + x*n/(n + 2))
    print("Both lower-string reconstructions passed.")


def angular_end_rays():
    x, y, z, X = s.symbols("x y z X")
    letters = (x, y, z)
    xx = [t + 1/t for t in letters]
    P = prod(xx) + sum(xx)
    S, T, Q = x + y + z, x*y + x*z + y*z, x*y*z
    assert zero(Q*P - (Q**2 + 1 + S**2 + T**2 - T - Q*S))
    bracket = 2*S - Q + z*(2*T - 1)
    assert zero(d(P, x) - d(P, y) - (x - y)*bracket/Q)
    assert zero(sum(d(bracket, i) for i in letters) - (2*S - z + 3*(2*z*T - Q)))
    assert zero((2*S - z).subs(z, x) - (3*x + 2*y))
    assert zero((2*z*T - Q).subs(z, x) - x**2*(2*x + 3*y))
    assert s.Matrix([[3, 2], [2, 3]]).det() != 0
    H = hessian(P, letters).subs({y: x, z: x})
    assert zero(sum(H[0, :]) - xx[0]*(3*xx[0]**2 - 7))
    assert zero(H[0, 0] - H[0, 1] - 5*xx[0])
    # Symmetric square via the diagonal evaluation and the doubled argument.
    p = X**3 + 3*X
    q1 = 1 + ((3*X)**2 + 3*(X**2 - 2))/2
    q2 = 1 + (p**2 + p.subs(X, X**2 - 2))/2
    at = s.sqrt(s.Rational(7, 3))
    for q, ratio in ((q1, s.Rational(9, 40)), (q2, s.Rational(17, 16))):
        assert zero((s.diff(q, X) - ratio*p*s.diff(p, X)).subs(X, at))
    # B3 in half-coordinate logs, divided by four to switch to vector logs.
    spin = prod(xx)
    r = (x**2 - 1)/(x**2 + 1)
    H = hessian(spin, letters).subs({y: x, z: x})/4
    assert zero(sum(H[0, :]) - xx[0]**3*(1 + 2*r**2)/4)
    assert zero(H[0, 0] - H[0, 1] - xx[0]**3*(1 - r**2)/4)
    assert s.discriminant((X - 1)**3 - 64*X**2, X) != 0
    p2 = (X + 2)**3
    q1 = 2 + 3*X
    q2 = 1 + 3*X + (p2 + X**3)/2
    at = s.Rational(2, 3)
    for q, ratio in ((q1, s.Rational(9, 32)), (q2, s.Rational(43, 32))):
        assert zero((2*s.diff(q, X) - ratio*s.diff(p2, X)).subs(X, at))
    print("Both diagonal conormal and velocity calculations passed.")


def group_bounds():
    # Degrees versus the independent configuration bounds, including d=1.
    assert 24*21**4 < 7*2**21
    assert 24*6*12*16*8 < 7*2**17
    assert 384 < 7*2**(2*47 - 5)
    assert 96*2**4 < min(2**11, 2**12 - 1, 2**5*(2**6 - 1))
    assert (s.Rational(3, 2))**4 < 2**6
    # The dimensions below exhaust the short d=1 candidates of degree <=96.
    assert 3**5 > 96 and (3**6 - 1)//2 > 96
    assert 2**7 - 1 > 96 and 2**3*(2**4 - 1) > 96
    assert prod(2**j - 1 for j in range(1, 7)) % 25
    assert prod(2**(2*j) - 1 for j in range(1, 4)) % 25
    for order in (44352000, 495766656000):
        assert order % 13 and order % 121 and order % 625
    for order in (660, 2520, 7920, 95040, 443520, 10200960, 244823040):
        assert order % 25 and order % 121 and order % 13
    print("Group comparisons passed.")


def invariant_dimensions():
    # An independent upper bound using signed permutations and one half reflection.
    points = [p for p in combinations_with_replacement(range(5), 4) if sum(p) % 2 == 0]
    def reflected(p):
        return tuple(x - sum(p)//2 for x in p)
    def moment_basis(p, j):
        Q = sum(x*x for x in p)
        def S(k):
            return sum((x + y)**k + (x - y)**k for x, y in combinations(p, 2))
        values = [Q**j]
        if j >= 3:
            values.append(Q**(j-3)*S(6))
        if j >= 4:
            values.append(Q**(j-4)*S(8))
        return values
    for j, dim in enumerate((1, 1, 1, 2, 3, 3)):
        partitions = [c for c in combinations_with_replacement(range(j+1), 4)
                      if sum(c) == j]
        def monomials(p):
            return [sum(prod(x**(2*n) for x, n in zip(p, coeff))
                        for coeff in set(permutations(c))) for c in partitions]
        equations = [[x - y for x, y in zip(monomials(p), monomials(reflected(p)))]
                     for p in points]
        assert len(partitions) - s.Matrix(equations).rank() == dim
        # Twice rho and twice each fundamental translate.
        rho = (11, 5, 3, 1)
        doubled = [(2, 2, 0, 0), (4, 2, 2, 0), (3, 1, 1, 1), (2, 0, 0, 0)]
        sample = [rho] + [tuple(x+y for x, y in zip(rho, w)) for w in doubled]
        assert s.Matrix([moment_basis(p, j) for p in sample]).rank() == dim
    print("Moment interpolation dimensions verified by one reflection.")


if __name__ == "__main__":
    inverse, roots = euclidean_data()
    basis_cases(inverse, roots)
    lower_roots(roots)
    angular_end_rays()
    group_bounds()
    invariant_dimensions()
