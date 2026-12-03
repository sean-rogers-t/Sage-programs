"""Exact branch-parameter, implicit-degree and absolute-irreducibility checks."""

from sage.all import GF, PolynomialRing, QQ


def check_parameter(name, q, z, field, expected_degree):
    # q,z may be scaled by nonzero rational constants in this check.
    f = field(q)
    g = field(z)
    line = PolynomialRing(field, "v")
    v = line.gen()
    same_q = f.numerator()(v)-f*f.denominator()(v)
    same_z = g.numerator()(v)-g*g.denominator()(v)
    assert same_q.gcd(same_z).monic() == v-field.gen()
    coeff = PolynomialRing(QQ, names=("Q", "Z"))
    Q, Z = coeff.gens()
    aux = PolynomialRing(coeff, "x")
    x = aux.gen()
    resultant = (f.numerator()(x)-Q*f.denominator()(x)).resultant(
        g.numerator()(x)-Z*g.denominator()(x))
    factors = list(resultant.factor())
    assert len(factors) == 1 and factors[0][1] == 1
    implicit = factors[0][0]
    assert max(2*i+6*j for i, j in implicit.exponents()) == expected_degree
    assert g/f**3 not in QQ
    print(f"{name}: birational branch parameter; marked degree {expected_degree}.")


def check_marked_critical():
    ring = PolynomialRing(GF(101), names=("a", "b"))
    a, b = ring.gens()
    ab = a*b
    s = (a+b)*ab+1
    t = a+b+ab**2
    x = s+t+ab
    y = s*t+(s+t)*ab-ab**2
    for f, degree, point in [
        (y-2*ab**2, 7, (1, 10)),
        (-9*x**3-5*x**2*ab+26*x*y+21*x*ab**2+30*y*ab+25*ab**3,
         12, (1, 66)),
    ]:
        assert f.total_degree() == degree
        factors = list(f.factor())
        assert len(factors) == 1 and factors[0][1] == 1 and f(*point) == 0
        assert any(f.derivative(w)(*point) != 0 for w in (a, b))
    print("Both cleared torus critical polynomials have a smooth F_101 point "
          "and are irreducible in the retained degree.")


if __name__ == "__main__":
    field = PolynomialRing(QQ, "x").fraction_field()
    x = field.gen()
    y = 2
    discriminant = x**2+2*x-4*y-7
    check_parameter("minimal", x**2-4*x-y-7,
                    discriminant*(2*x**2+13*x+y+13)**2, field, 12)
    y = (9*x**3+5*x**2-21*x-25)/(26*x+30)
    discriminant = x**2+2*x-4*y-7
    s = 9*x**3-27*x**2*y-11*x**2-18*x*y+18*y**2+23*x+17*y-13
    check_parameter("adjoint", -3*x**3-5*x**2+6*x*y+3*y**2+11*x+2*y-7,
                    discriminant*s**2, field, 36)
    check_marked_critical()
