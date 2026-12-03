"""Exact arithmetic controls for SL trace-polynomial Cayley monodromy.

Run with sage -python. The proof of geometric monodromy is in the note.
Specialized arithmetic Galois groups can retain additional constant extensions.
"""

from sage.all import QQ, pari, polygen, prod


a = polygen(QQ, "a")


def determinant_polynomial(derivative, eigenvalues):
    rank = len(eigenvalues)
    assert sum(eigenvalues) == 0
    shift = a * derivative / rank
    return prod(shift + value for value in eigenvalues) - derivative**rank


def check_galois_order(polynomial, expected):
    assert polynomial.is_irreducible()
    actual = int(pari(polynomial.monic()).polgalois()[0])
    assert actual == expected, (polynomial, actual, expected)


def ordered_specializations():
    for derivative, eigenvalues, expected in [
        (QQ(1), (-5, -1, 6), 6),
        (1 + 2*a, (-5, -1, 6), 720),
        (1 + 2*a, (-5, -4, 3, 6), 40320),
        (2*a, (-5, -4, 3, 6), 384),
        # The pure cubic's splitting field over QQ contains the cube roots
        # of unity from ratios within each block. The geometric group has
        # order 162; the extra cyclotomic automorphism doubles this value.
        (3*a**2, (-5, -1, 6), 324),
    ]:
        check_galois_order(determinant_polynomial(derivative, eigenvalues), expected)


def rank_one_specializations():
    for degree, full_order, even_flip_order in [(2, 8, 4), (3, 48, 24), (4, 384, 192)]:
        for invariant, expected in [(3, full_order), ((-1)**(degree + 1) * 25, even_flip_order)]:
            # Choose the sign so the product of the quadratic parameters w_i
            # is a rational square in the second test, also for even degree.
            polynomial = a**(2*degree - 2) * (a**2 - 4) - 4*QQ(invariant)/degree**2
            check_galois_order(polynomial, expected)
    for derivative, expected in [(1+2*a, 24), (1+2*a+3*a**2, 720),
                                 (1+2*a+3*a**2+4*a**3, 40320)]:
        for invariant in [3, 25]:
            check_galois_order((a**2 - 4)*derivative**2 - 4*invariant, expected)


def test_inertia_divisors():
    derivative = 24*a**3*(a**2 + 1)**2
    # If a target has a repeated eigenvalue the reconstruction polynomial
    # need not ramify. Check this even for a derivative with repeated zeros.
    for trace_derivative, spectrum in [
        (1 + 2*a, (2, 2, -4)), (2*a, (1, 1, 2, -4)), (derivative, (1, 1, 2, -4))
    ]:
        polynomial = determinant_polynomial(trace_derivative, spectrum)
        assert polynomial.gcd(polynomial.derivative()).degree() == 0

    # At det(target)=0, zero AND a nonzero root can ramify simultaneously.
    # The square-root blocks are labeled by w=a^2. The gcd detects one
    # double root at w=0 and one at w=-1, with twelve simple sheets left.
    shift = a*derivative/4
    polynomial = shift**4 + 3*shift**2 + 5*shift - derivative**4
    assert all(polynomial[i] == 0 for i in range(1, polynomial.degree()+1, 2))
    w = polygen(QQ, "w")
    quotient = w.parent()([polynomial[i] for i in range(0, polynomial.degree()+1, 2)])
    assert quotient.degree() == 16
    assert quotient.gcd(quotient.derivative()).monic() == w*(w + 1)
    assert quotient % (w**2*(w+1)**2) == 0


if __name__ == "__main__":
    ordered_specializations()
    rank_one_specializations()
    test_inertia_divisors()
    print("Verified 17 specialized Galois groups, 3 spectral walls and simultaneous root inertia.")

