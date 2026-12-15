"""Exact controls for A_STRICT_CONTACT_CYCLE_FACTOR.md and the sign audit.

Independently generate the allowed monomials by omitted stretches along
one cycle, then reduce on a linear hyperplane. No floating-point data.
"""
from itertools import combinations

import sympy as sy
from sympy.polys.matrices import DomainMatrix


def support_columns(x, reversals):
    """All gap monomials on the cycle, plus possible reversed low pairs."""
    d = len(x)
    out = []
    for length in range(1, d + 1):
        for selected in combinations(range(d), length):
            term = sy.S.One
            for start in range(d):
                end = start
                while end not in selected:
                    end = (end + 1) % d
                term *= x[end]
            out.append(term)
    for i in reversals:
        out.append(x[i] * x[(i + 1) % d]**(d - 1))
    return out


def hyperplane_kernel(x, columns):
    """Exact kernel in the given monomial basis on the sum-zero plane."""
    data = [sy.Poly(m.subs(x[0], -sum(x[1:])), *x[1:]).as_dict()
            for m in columns]
    rows = sorted(set().union(*data))
    matrix = sy.Matrix([[p.get(e, 0) for p in data] for e in rows])
    return DomainMatrix.from_Matrix(matrix).to_field().nullspace().to_Matrix()


def active_controls():
    x = sy.symbols('x:4')
    a, b, c, d = x
    terms = support_columns(x, [0, 2])
    ker = hyperplane_kernel(x, terms)
    assert ker.rows == 2
    indices = [terms.index(m) for m in (a**3*b, a*b**3, c*d**3)]
    # Recover the relation from the kernel. This does not use the
    # coefficient-extraction functional in the proof.
    relations = ker[:, indices].nullspace()
    assert len(relations) == 1
    assert relations[0] * (20 / relations[0][0]) == sy.Matrix([20, 7, 3])
    for degree in (5, 6):
        x = sy.symbols('x:' + str(degree))
        terms = support_columns(x, range(0, degree - 1, 2))
        assert hyperplane_kernel(x, terms).rows == 0


def omitted_controls():
    for degree in (4, 5, 6):
        h = sy.Symbol('h')
        active = sy.symbols('x:' + str(degree - 1))
        for edge in (0, degree - 1):
            terms = support_columns((h,) + active, [edge])
            for exponent in range(1, degree + 1):
                reduced = [m.coeff(h, exponent) for m in terms
                           if m.coeff(h, exponent)]
                ker = hyperplane_kernel(active, reduced)
                if degree == 4 and exponent == 1:
                    x, y, z = active
                    assert ker.rows == 1
                    polynomial = (ker * sy.Matrix(reduced))[0]
                    assert sy.expand(polynomial - polynomial.coeff(z, 3)
                                     * z * (z - y) * (x + y + z)) == 0
                else:
                    assert ker.rows == 0
    x, y, z = sy.symbols('x y z')
    assert sy.expand((y**3 + z**3 + x*(y**2 + z**2)).subs(x, -y-z)) != 0
    assert sy.expand((z**3 - z*(x**2 + y**2)).subs(z, -x-y)) != 0


def one_negative_control():
    """Recover the sign-audit equation from direct Laplacian differentiation."""
    pos = sy.symbols('p:4')
    neg = sy.Symbol('X')
    weights = [1, 3, 4, 9]
    total = sum(weights)
    l = -total
    norm = sum(i*i for i in weights) + total**2
    beta = 2*total**2 - norm
    star = sy.Symbol('s')
    # Two sources, two receivers, algebraically independent edge coefficients.
    r = sy.zeros(4)
    for i in [0, 1]:
        for j in [2, 3]:
            r[i, j] = sy.Symbol('r%d%d' % (i, j))
    cubic = sum(r[i, j] * weights[j] * (pos[i]**2 * pos[j]/2 - pos[i]**3/6)
                for i in range(4) for j in range(4))
    D = [sum(r[:, i]) / (6*total**2) for i in range(4)]
    b = sum(v*(d + star)*x for v, d, x in zip(weights, D, pos))
    L = sum(v*x for v, x in zip(weights, pos))
    B0 = sum((v + total)*sy.diff(b, x) for v, x in zip(weights, pos))
    B1 = 6*norm*star + 6*B0
    u = l**3 * star
    F = (L + l*neg)*cubic - L**3*b + neg**3*(u*L - l**3*b) + l*u*neg**4
    frame = pos + (neg,)
    trace = sum(sy.diff(F, x, 2) for x in frame)
    common = sum(sy.diff(F, x) for x in frame)
    lap = sy.expand((trace + sum(sy.diff(common, x) for x in frame)).subs(neg, 0))
    for i, j in combinations(range(4), 2):
        mixed = sy.diff(lap, pos[i], pos[j]) / (2*weights[i]*weights[j])
        expected = r[i, j] + r[j, i] - B1 + 3*beta*(D[i] + D[j])
        assert sy.expand(mixed - expected) == 0


if __name__ == '__main__':
    active_controls()
    omitted_controls()
    one_negative_control()
    print("Passed exact gap kernels, omitted-letter restrictions and sign Laplacian.")
