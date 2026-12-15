"""Exact algebra controls for A_STRICT_PARITY_ENDPOINT.md and _RESIDUE.md.

Run from borel/ with Python and SymPy. The real null-residue examples test
the matrix mechanism, not the existence of an actual marked competitor.
"""

from itertools import combinations
from sympy.polys.matrices import DomainMatrix

from sympy import I, Matrix, Rational, cancel, fraction, prod, symbols


def scattering():
    """Use rational Pythagorean triples whose numerator has full degree."""
    for n in range(2, 9):
        roots = tuple(range(1, 2 * n + 1))
        residues = []
        for z in roots:
            p = z ** (n - 1)
            q = prod(z - w for w in roots if w != z)
            residues.append(Matrix([1 - p*p, 2*p, 1 + p*p]) / q)
        metric = Matrix.diag(1, 1, -1)
        r = Matrix.hstack(*residues)
        c = r.T * metric * r
        assert r * Matrix.ones(2*n, 1) == Matrix.zeros(3, 1)
        assert all(c[i, i] == 0 for i in range(2*n))
        d = Matrix.zeros(2*n)
        j = Matrix.zeros(2*n)
        for i, z in enumerate(roots):
            for k, w in enumerate(roots):
                if i == k:
                    continue
                d[i, k] = c[i, k] / (z - w)**2
                j[i, k] = c[i, k] / (z - w)
            d[i, i] = -sum(d.row(i))
        x = Matrix.diag(*roots)
        v = Matrix(roots)
        assert j == x*d - d*x
        assert j * Matrix.ones(2*n, 1) == Matrix.zeros(2*n, 1)
        assert j * v == Matrix.zeros(2*n, 1)
        assert len(DomainMatrix.from_Matrix(j).rref()[1]) == 2*n - 2
        # Three projective motions lie in the tangent kernel.
        kernel = DomainMatrix.from_Matrix(d).nullspace().to_Matrix().T
        assert 3 <= kernel.cols <= n + 1
        assert kernel.T * j * kernel == Matrix.zeros(kernel.cols)


def branch_pairing():
    """Test mixed and horizontal principal parts at ramification 2,...,7."""
    x = symbols('x')
    for e in range(2, 8):
        t = 1 + x**e
        eta = t.diff(x) / t
        q = I + x**(e - 1)
        coeff = Matrix([1 - q*q, 2*q]) / (1 + q*q)
        assert cancel(coeff.dot(coeff)) == 1
        assert all(fraction(cancel(a*eta))[1].subs(x, 0) != 0 for a in coeff)
        o1 = Rational(2, 3) / t
        o2 = -Rational(4, 7) / t
        b1 = Matrix([1 + x, x*x - 3])
        b2 = Matrix([x**3 - 2, 1 + 2*x])
        f1 = b1 - coeff*o1
        f2 = b2 - coeff*o2
        # Coefficients of psi relative to eta.
        p1 = f1.dot(coeff)
        p2 = f2.dot(coeff)
        assert cancel(p1 - b1.dot(coeff) + o1) == 0
        assert cancel(p2 - b2.dot(coeff) + o2) == 0
        assert cancel(f1.dot(f2) + o1*p2 + o2*p1 - b1.dot(b2) + o1*o2) == 0


def conic_tests():
    """Check both roots of the scalar identities in §5 of the conic proof."""
    a, b, c, m = symbols('a b c m', nonzero=True)
    for sign in (-1, 1):
        alpha = sign * a
        beta = b
        ci = c / (2*alpha)
        # Opposite intercept -b and bounded threshold b.
        weight = m * (b - ci) / (2*b)
        assert cancel(weight / (ci-beta) + (m-weight) / (ci+beta)) == 0
        assert cancel(weight + weight.subs(c, -c) - m) == 0
    # Recover the two row values from the leading stationary equations.
    d1, d2 = symbols('d1 d2')
    rows = Matrix([[1, 1], [-d1, -d2]]).inv() * Matrix([0, m])
    assert all(cancel(v) != 0 for v in rows)


def involution():
    """Check the three paired endpoint-divisor alternatives in genus two."""
    t_orders = (-1, -1, -1, 1, 1, 1)
    total = 0
    for zeros in combinations(range(6), 3):
        y = tuple(1 if i in zeros else -1 for i in range(6))
        assert any(y[i] != y[i + 3] for i in range(3))
        if any(y[i] == y[i + 3] == 1 for i in range(3)):
            continue
        if len(set(y[:3])) == 1:
            continue
        options = [tuple(z + s*t for z, t in zip(y, t_orders)) for s in (-1, 1)]
        assert any(sorted(a) == [-2, 0, 0, 0, 0, 2] for a in options)
        total += 1
    assert total == 6


if __name__ == "__main__":
    scattering()
    branch_pairing()
    conic_tests()
    involution()
    print("7 null residue matrices, 6 ramification orders, conic and genus-two tests passed.")
