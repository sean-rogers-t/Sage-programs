"""Characteristic-zero checks of the two-A2 branching and determinant boundaries.

The dominance check differentiates the full character before solving any
derived partial. All determinants are calculated over the rationals.
"""
from itertools import combinations

from sympy import Matrix, Rational, diff, expand, factor, hessian, symbols


x, xb, y, yb, a, b, d, e = symbols("x xb y yb a b d e")
variables = (x, xb, y, yb)


def character(kind):
    adjoint = x*xb + y*yb + a*b - 3 + a*x*y + b*xb*yb
    if kind == 6:
        return adjoint
    representation = x*yb + xb*a + y*b
    dual = xb*y + x*b + yb*a
    complement = 1 if kind == 7 else d*e - 1
    return adjoint + complement + d*representation + e*dual


def test_boundary_equations():
    phi = character(8)
    linear_x = diff(phi, x) - xb
    linear_xb = diff(phi, xb) - x
    reduced = phi.subs({x: -linear_xb, xb: -linear_x}, simultaneous=True)
    matrix = Matrix([[-2*a*e, 1-a*b-d*e], [1-a*b-d*e, -2*b*d]])
    linear = Matrix([b*(d-e**2) - d*a**2, a*(e-d**2)-e*b**2])
    assert hessian(reduced, (y, yb)) == matrix
    assert all(expand(v) == 0 for v in
               Matrix([diff(reduced, w).subs({y: 0, yb: 0}) for w in (y, yb)]) - linear)
    assert expand(reduced.subs({y: 0, yb: 0}) - (a*b+d*e-a*b*d*e-4)) == 0
    assert expand(matrix.det() - (4*a*b*d*e-(1-a*b-d*e)**2)) == 0
    # Samples on the two components p=0, on p=4, and on the E8 conic.
    samples = ({a: 0, b: 1, d: 2, e: Rational(1, 2)},
               {a: 1, b: 0, d: 2, e: Rational(1, 2)},
               {a: 1, b: 4, d: 1, e: 1}, {a: 1, b: 1, d: 1, e: 4})
    for sample in samples:
        assert matrix.subs(sample).rank() == 1
        assert matrix.row_join(linear).subs(sample).rank() == 2
    u, v = symbols("u v", nonzero=True)
    w = 1/(u*v)
    p = (u+v+w)*(1/u+1/v+1/w)
    assert factor(p-1-(u+v)*(v+w)*(w+u)) == 0


def traces(u, v):
    return u+v+1/(u*v), 1/u+1/v+u*v


def dominance_witness(kind, extra=False):
    u, v, t, s = symbols("u v t s", nonzero=True)
    central = (u, v, t, s)[:kind-4]
    assignments = dict(zip((a, b), traces(u, v)))
    if kind == 7:
        assignments.update({d: t, e: 1/t})
    if kind == 8:
        assignments.update(dict(zip((d, e), traces(t, s))))
    phi = character(kind).subs(assignments)
    torus_point = (2, 3, 2, 5) if extra else (1, 1, 1, 1)
    at = dict(zip(central, torus_point))
    grad = Matrix([diff(phi, z) for z in variables])
    hh = grad.jacobian(variables).subs(at)
    zero = dict.fromkeys(variables, 0)
    point = -hh.inv()*grad.subs(at).subs(zero)
    lift = {**at, **dict(zip(variables, point))}
    assert grad.subs(lift).is_zero_matrix
    mixed = Matrix([[z*diff(g, z) for z in central] for g in grad]).subs(lift)
    log_hess = Matrix([[z1*diff(z2*diff(phi, z2), z1) for z2 in central]
                       for z1 in central]).subs(lift)
    effective = log_hess - mixed.T*hh.inv()*mixed
    assert hh.det() != 0 and effective.det() != 0
    return hh.det(), effective.det()


def check_standard_subsets(rank):
    edges = {(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)}
    count = {}
    for size in range(4, rank+1, 2):
        count[size] = sum(
            all(sum(i in edge and set(edge).issubset(nodes) for edge in edges) == 1
                for i in nodes) for nodes in combinations(range(1, rank+1), size)
        )
    assert count[4] == {6: 1, 7: 4, 8: 8}[rank]
    assert all(count[size] == 0 for size in count if size > 4)
    return count[4]


if __name__ == "__main__":
    test_boundary_equations()
    for rank in (6, 7, 8):
        count = check_standard_subsets(rank)
        hh, det = dominance_witness(rank)
        dominance_witness(rank, extra=True)
        print(f"E{rank}: {count} pairs, no triples, identity determinants {hh}, {det}; "
              "second rational dominance witness verified.")
