"""Check the two low-rank orthogonal adjoint critical fibers over the rationals."""

from sympy import Poly, QQ, discriminant, diff, expand, groebner, resultant, symbols


def check(rank, point, target):
    u, s, p, q, t, v = symbols("u s p q t v")
    coordinates = (s, p) if rank == 2 else (s, p, q)
    source = u**2 - s * u + p if rank == 2 else u**3 - s * u**2 + p * u - q
    spectral = (u**2 - 4) * (s + 1 - u)**2
    h = (s + 1) * u - 2 * u**2 + 4
    determinant = resultant(source, h + v * (u**2 - 4), u)
    jacobian = (determinant + diff(determinant, v)).subs(v, 0)
    expected = (s - 7) * p + 4 * s**2 - 16
    if rank == 3:
        expected = (
            4 * q**2 + (s**2 + 22 * s - 11) * q
            - 16 * p**2 + 4 * p * s**2 + 4 * p * s
            - 96 * p + 32 * s**2 - 16 * s - 128
        )
    assert expand(jacobian - expected) == 0
    frequencies = Poly(resultant(source, t - spectral, u), t).all_coeffs()[1:]
    specialization = dict(zip(coordinates, point))
    specialized_source = source.subs(specialization)
    assert discriminant(specialized_source, u) != 0
    assert specialized_source.subs(u, 2) * specialized_source.subs(u, -2) != 0
    assert tuple(x.subs(specialization) for x in frequencies) == target
    specialized_target = t**rank + sum(c * t**i for i, c in enumerate(reversed(target)))
    assert target[-1] != 0 and discriminant(specialized_target, t) != 0
    equations = [jacobian] + [x - y for x, y in zip(frequencies, target)]
    basis = groebner(equations, *coordinates, domain=QQ, order="grevlex")
    expected_basis = [x - y for x, y in zip(coordinates, point)]
    assert [entry.as_expr() for entry in basis.polys] == expected_basis
    print(f"B{rank}: unique reduced critical quotient point {point} at {target}.")


if __name__ == "__main__":
    check(2, (3, 5), (-51, 3645))
    check(3, (-3, -2, 9), (19, 22, 7))
