"""Exact characteristic-zero branch certificate for the B2/C2 adjoint line."""

from sage.all import QQ, PolynomialRing


def verify():
    base = PolynomialRing(QQ, "t")
    t = base.gen()
    line = PolynomialRing(base, "z")
    z = line.gen()
    a = (z**2 - 2*z*(z**2 - 1) - 3*(z**2 - 1)**2) * (z**2 + z + 1)**2
    b = z**2 * (z**2 - 1)**2
    discriminant = base((a-t*b).discriminant())
    octic, remainder = discriminant.quo_rem(t**2)
    assert remainder == 0 and octic[0] and octic.degree() == 8
    assert octic.gcd(octic.derivative()).degree() == 0
    rational_line = PolynomialRing(QQ, "v")
    v = rational_line.gen()
    finite_numerator = (v**2 - 2*v*(v**2-1) - 3*(v**2-1)**2)
    assert finite_numerator.gcd(finite_numerator.derivative()).degree() == 0
    assert finite_numerator.gcd(v**2+v+1).degree() == 0
    assert all(finite_numerator(i) != 0 for i in [-1,0,1])
    print("B2/C2: degree-eight line with eight simple nonzero folds and four simple zeros.")


if __name__ == "__main__":
    verify()

