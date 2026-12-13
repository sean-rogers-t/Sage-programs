"""Exact transverse-line and rank-two checks, independent of ridge limits.

Run from borel with sage -python. No imports from the project.
"""

from math import gcd

from sage.all import PolynomialRing, QQ, ZZ, WeylCharacterRing, matrix, prod


def line(n, k):
    """Intersect the affine branch with a fixed line through zero.

    Construct the symmetric representation through the Weyl character ring,
    form the trace equations in the ratio chart x_n=1, and use the actual
    relative Jacobian on determinant-one directions. For every critical ratio
    point, applying the product constraint yields r equally spaced values
    of the scalar along the line. A squarefree characteristic polynomial for
    its r-th power separates all of these sets simultaneously.
    """
    A = WeylCharacterRing("A%d" % (n - 1), style="coroots")
    V = A(*([k] + [0] * (n - 2)))
    R = PolynomialRing(QQ, "x", n - 1)
    x = R.gens()
    F = [R.zero() for _ in x]
    for w, mult in V.weight_multiplicities().items():
        # Dynkin labels are differences. Restore total k before taking
        # projected monomials in the affine ratio chart.
        dif = [ZZ(w.inner_product(h)) for h in A.space().simple_coroots()]
        rel = [sum(dif[i:]) for i in range(n - 1)] + [0]
        base = ZZ(QQ(k - sum(rel)) / n)
        assert min(rel) + base >= 0 and mult == 1
        mon = prod(t ** (b + base) for t, b in zip(x, rel))
        for i in range(n - 1):
            F[i] += rel[i] * mon

    # On a homogeneous degree-k expression in the x_n=1 chart,
    # D_n equals k minus the sum of the displayed Euler derivatives.
    def row(f):
        d = [t * f.derivative(t) for t in x]
        return [b + sum(d) - k * f for b in d]

    J = matrix([row(f) for f in F]).det()
    # Direction coordinates, none zero or repeated after restoring
    # the last (reference) coordinate to the projected difference frame.
    coeff = [1, 5, 19, 47, 101]
    I = R.ideal([J] + [F[i] - coeff[i] * F[0] for i in range(1, n - 1)])
    count = (n - 1) * k ** (n - 1)
    assert I.vector_space_dimension() == count
    basis = list(I.normal_basis())

    def action(f):
        rows = []
        for b in basis:
            reduced = I.reduce(b * f)
            rows.append([reduced.monomial_coefficient(t) for t in basis])
        return matrix(QQ, rows)

    d = gcd(n, k)
    r, a = n // d, k // d
    M = action(F[0]) ** r * action(prod(x)).inverse() ** a
    f = M.charpoly()
    assert f.degree() == count and f[0] and f.is_squarefree()
    # In particular no ratio solution has all F_i zero, so zero is not a
    # branch point and the test line cannot lie in the branch.
    print("SL", n, "Sym", k, "distinct critical values", r * count, flush=True)


def edge(k):
    """Eliminate the binary critical point, then test all edge collisions.

    Use the discriminant of the actual binary pullback rather than the
    critical-ratio equation or modulus estimates in the argument.
    """
    R = PolynomialRing(QQ, "p")
    p = R.gen()
    t = PolynomialRing(R, "t").gen()
    pullback = sum((j - p * (k - j)) * t**j for j in range(k + 1))
    f = pullback.discriminant()
    assert f.degree() == 2 * (k - 1) and f.is_squarefree()
    assert f(0) * f(1)
    other = sum(a * p**j * (p - 1) ** (f.degree() - j) for j, a in enumerate(f))
    assert f.gcd(other).degree() == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for exponent in range(2, 21):
        edge(exponent)
    print("Binary discriminants through k=20 separate", flush=True)
    for row in [(3, 2), (3, 3), (3, 4), (3, 5), (4, 2), (4, 3), (5, 2)]:
        line(*row)
