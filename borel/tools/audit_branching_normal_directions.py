"""Exact controls for the vertical normal-direction theorem, in characteristic zero."""

from collections import Counter
from itertools import combinations, product

import sympy as sp


def d4_root_characters():
    """Restrict the defining D4 root set to a pairwise orthogonal A1 frame."""
    frame = ((1, -1, 0, 0), (1, 1, 0, 0), (0, 0, 1, -1), (0, 0, 1, 1))
    weights = Counter({(0, 0, 0, 0): 4})
    for i, j in combinations(range(4), 2):
        for left, right in product((-1, 1), repeat=2):
            root = [0] * 4
            root[i], root[j] = left, right
            weights[tuple(sum(v * w for v, w in zip(root, coroot)) for coroot in frame)] += 1
    branch = Counter(product((-1, 1), repeat=4))
    for factor in range(4):
        for weight in (-2, 0, 2):
            vector = [0] * 4
            vector[factor] = weight
            branch[tuple(vector)] += 1
    assert weights == branch


def d4_stationary_values():
    x, y, v, a = sp.symbols("x y v a")
    coords = (x, y, v)
    potential = x**2 + y**2 + v**2 + a*x*y*v + a**2 - 4
    gradient = sp.Matrix([potential.diff(p) for p in coords])
    hessian = gradient.jacobian(coords)
    origin = dict.fromkeys(coords, 0)
    assert hessian.subs(origin).det() == 8
    assert potential.subs(origin) == a**2 - 4
    # Each equality follows by multiplying two gradient equations by their
    # own variable and subtracting. A zero coordinate forces all to vanish.
    for i, j in combinations(range(3), 2):
        assert sp.expand(coords[i]*gradient[i] - coords[j]*gradient[j]) == 2*(coords[i]**2-coords[j]**2)
    assert gradient.subs(a, 0) == 2*sp.Matrix(coords)
    stationary = 0
    for signs in product((-1, 1), repeat=3):
        if sp.prod(signs) == -1:
            point = {p: 2*e/a for p, e in zip(coords, signs)}
            assert gradient.subs(point).applyfunc(sp.cancel) == sp.zeros(3, 1)
            assert hessian.subs(point).det() == -32
            assert sp.cancel(potential.subs(point) - (a**2 + 4/a**2 - 4)) == 0
            stationary += 1
    assert stationary == 4
    z = sp.symbols("z")
    for scalar in (a**2 - 4, a**2 + 4/a**2 - 4):
        central_moment = sp.cancel(z*sp.diff(scalar.subs(a, z + 1/z), z))
        assert sp.diff(central_moment, z) != 0


def first_normal_jets():
    u, v, z, w = sp.symbols("u v z w")
    variables = (u, v)
    # At the compatible central point z=w=1 all derived variables are free.
    # The chain rule independently recovers the contribution of each weight.
    coefficients = {(0, 0): -u-v**2-u*v, (1, 0): u+v**2, (0, 1): u*v}
    potential = sum(z**a*w**b*f for (a, b), f in coefficients.items())
    moment = sp.Matrix([z*potential.diff(z), w*potential.diff(w)])
    slopes = moment.jacobian(variables).subs({z: 1, w: 1})
    wedge = 0
    for (a, f), (b, g) in combinations(coefficients.items(), 2):
        wedge += sp.Matrix([a, b]).det()*sp.Matrix([f, g]).jacobian(variables).det()
    assert sp.expand(slopes.det() - wedge) == 0
    assert sp.expand(wedge) == u - 2*v**2
    # Proportional modulo constants and one-dimensional gradient image are
    # distinct dependencies for codimension-two normal quadrics.
    for pair in ((u*v, 5*u*v+2), (u+v, (u+v)**2-1)):
        assert sp.expand(sp.Matrix(pair).jacobian(variables).det()) == 0
    for order in (1, 2):
        model = (z-1)**order * u**2 / 2
        normal_slope = (z*model.diff(z)).diff(u).subs(z, 1)
        assert normal_slope == (u if order == 1 else 0)


if __name__ == "__main__":
    d4_root_characters()
    d4_stationary_values()
    first_normal_jets()
    print("Passed D4 full-character and stationary-branch checks, charge wedges and normal-rank controls.")
