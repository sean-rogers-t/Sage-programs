"""Check the full F4 adjoint branching for its two pure A2 Levis.

One calculation uses Euclidean roots and compares all joint weights.
The second checks the Schur-complement formulas and exceptional boundaries.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product

import sympy as sp


def doubled_roots():
    """Twice the 48 F4 roots in an orthonormal basis."""
    roots = set(product((-1, 1), repeat=4))
    for i, j in combinations(range(4), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0]*4
            v[i], v[j] = a, b
            roots.add(tuple(v))
    for i in range(4):
        for a in (-2, 2):
            roots.add(tuple(a if i == j else 0 for j in range(4)))
    assert len(roots) == 48
    return sorted(roots)


def check_branching_and_derivatives():
    # Long complement roots e2-e3,e3-e4. Short simple roots e1 and
    # (-e1+e2+e3+e4)/2. Record all four Dynkin labels.
    actual = Counter({(0, 0, 0, 0): 4})
    for a, b, c, d in doubled_roots():
        temp = (Fraction(b-c, 2), Fraction(c-d, 2),
                Fraction(a), Fraction(-a+b+c+d, 2))
        assert all(v.denominator == 1 for v in temp)
        actual[tuple(map(int, temp))] += 1
    standard = [(1, 0), (-1, 1), (0, -1)]
    square = [(a+c, b+d) for (a, b), (c, d) in
              combinations_with_replacement(standard, 2)]
    adjoint = [(a-c, b-d) for (a, b), (c, d) in product(standard, repeat=2)]
    adjoint.remove((0, 0))
    answers = []
    for sign in (-1, 1):
        predicted = Counter([(w+(0, 0)) for w in adjoint] +
                            [((0, 0)+w) for w in adjoint])
        for u, w in product(standard, square):
            weight = u+tuple(sign*v for v in w)
            predicted[weight] += 1
            predicted[tuple(-v for v in weight)] += 1
        answers.append(predicted == actual)
    assert sum(answers) == 1
    a, b, x, y = sp.symbols("a b x y")
    phi = x*y + a*b - 2 + a*(x**2-y) + b*(y**2-x)
    pt = {a: 3, b: 3, x: sp.Rational(3, 7), y: sp.Rational(3, 7)}
    assert [sp.diff(phi, v).subs(pt) for v in (x, y)] == [0, 0]
    assert [sp.diff(phi, v).subs(pt) for v in (a, b)] == [sp.Rational(135, 49)]*2
    assert sp.hessian(phi, (x, y)).det() == 4*a*b-1
    # On the determinant zero set compatibility is exactly equality of
    # the two augmented 2 x 2 minors. One follows from the other there.
    augmented = sp.Matrix([[2*a, 1, b], [1, 2*b, a]])
    assert augmented[:, (0, 2)].det() == 2*a**2-b
    assert augmented[:, (1, 2)].det() == a-2*b**2
    assert sp.expand((a-2*b**2).subs(b, 2*a**2) - a*(1-8*a**3)) == 0
    assert sp.factor((4*a*b-1).subs(b, 2*a**2)) == (2*a-1)*(4*a**2+2*a+1)
    # Exchanging the two A2 factors gives the long-Levi character.
    long_phi = x*y+a*b-2+x*(a**2-b)+y*(b**2-a)
    long_graph = {x: -(b**2-a), y: -(a**2-b)}
    psi = long_phi.subs(long_graph)
    assert sp.expand(psi - (a*b-2-(a**2-b)*(b**2-a))) == 0
    assert [sp.diff(psi, v).subs({a:3,b:3}) for v in (a,b)] == [-27, -27]
    # The same relative Hessian appears in the genuine A4 Levi (3,1,1).
    z, u, v = sp.symbols("z u v", nonzero=True)
    type_a = (z*x+u+v)*(y/z+1/u+1/v)-1
    assert sp.hessian(type_a, (x, y)) == sp.hessian(long_phi, (x, y))
    assert type_a.subs({x: -(u+v)/z, y: -z*(1/u+1/v)}) == -1
    print("Verified 52 branching weights and long/short Hessian and boundary identities.")


if __name__ == "__main__":
    check_branching_and_derivatives()

