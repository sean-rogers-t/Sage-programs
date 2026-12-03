"""Compare exact adjoint regular-orbit counts for the two G2 maximal Levis."""

import sympy as sp


def quotient_counts():
    x, z, c = sp.symbols("x z c")
    trace = z + 1 / z
    short_stationary = -2 * x / (3 * x**2 - 2)
    short_moment_squared = (
        (short_stationary**2 - 4)
        * (x**3 - 2*x + 2*short_stationary)**2
    )
    expected = -4*x**6*(3*x**2-8)**2*(9*x**2-4)*(x**2-1)/(3*x**2-2)**4
    assert sp.cancel(short_moment_squared - expected) == 0
    numerator, denominator = sp.fraction(sp.cancel(short_moment_squared))
    assert sp.gcd(numerator, denominator) == 1
    assert max(sp.degree(numerator, x), sp.degree(denominator, x)) == 14

    long_value = trace**2 - 2 - (trace**3 - 2*trace)**2/4
    long_moment = sp.cancel(z*sp.diff(long_value, z))
    numerator, denominator = sp.fraction(long_moment)
    assert sp.gcd(numerator, denominator) == 1
    assert max(sp.degree(numerator, z), sp.degree(denominator, z)) == 12
    return {"short": 14, "long": 12}


def torus_counts():
    a, b, c = sp.symbols("a b c")
    positive = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2)]
    character = 2 + sum(a**i*b**j + a**(-i)*b**(-j) for i, j in positive)
    a_moment = sp.expand(a*sp.diff(character, a))
    b_moment = sp.expand(b*sp.diff(character, b))
    models = [
        ("short", a, b, 2*a_moment - 3*b_moment, b_moment, 9, 14),
        ("long", b, a, -a_moment + 2*b_moment, a_moment, 15, 12),
    ]
    counts = {}
    for name, v, t, normal, central, coordinate_order, degree in models:
        stationary = sp.fraction(sp.cancel(normal/(v - 1)))[0]
        target = sp.fraction(sp.cancel(central - c))[0]
        # At any nonzero t the stationary polynomial has nonzero leading
        # and constant v-coefficients. Thus v=0 and v=infinity are absent.
        for coefficient in (sp.Poly(stationary, v).LC(), stationary.subs(v, 0)):
            assert len(sp.Poly(coefficient, t).terms()) == 1
        chain = sp.subresultants(stationary, target, v)
        eliminant = sp.Poly(sp.resultant(stationary, target, v), t)
        order = min(exponents[0] for exponents, _ in eliminant.terms())
        assert order == coordinate_order
        residual = sp.Poly(sp.cancel(eliminant.as_expr()/t**order), t)
        assert residual.degree() == degree
        assert sp.degree(chain[-2], v) == 1

        # A full-degree specialization with these gcds nonzero certifies
        # squarefreeness, unique reconstruction, and wall exclusion over Q(c).
        sample = sp.Poly(residual.as_expr().subs(c, 11), t, domain=sp.QQ)
        assert sample.degree() == degree and sample.TC() != 0
        assert sample.gcd(sample.diff()).degree() == 0
        linear_coefficient = sp.Poly(chain[-2], v).LC().subs(c, 11)
        assert sample.gcd(sp.Poly(linear_coefficient, t, domain=sp.QQ)).degree() == 0
        wall = sp.Poly(stationary.subs(v, 1), t, domain=sp.QQ)
        assert wall.degree() > 0
        assert sample.gcd(wall).degree() == 0
        counts[name] = degree
        print(f"{name}: coordinate order {order}; residual degree {degree}; "
              "squarefree, unique torus lift, no generic reflection-wall points")
    return counts


if __name__ == "__main__":
    covers = quotient_counts()
    open_torus = torus_counts()
    assert covers == open_torus == {"short": 14, "long": 12}
    for name, count in covers.items():
        print(f"{name}: {count // 2} regular conjugacy classes")
