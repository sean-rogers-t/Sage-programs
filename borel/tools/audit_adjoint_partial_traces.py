"""Exact partial-trace checks for the branching families in the proof note."""

from itertools import permutations
from math import isqrt

from sympy import I, Matrix, diff, eye, simplify, sqrt, symbols, zeros

from audit_affine_branching_certificates import cartan


def check_trace_ranks(charges, differentials, expected, direction):
    """At a vertical critical point the sum is fixed; the moments test the rest."""
    t = differentials.cols
    affine_weights = Matrix([[1, *a] for a in charges]).T
    moments = (affine_weights * differentials).applyfunc(simplify)
    assert moments.row(0) == zeros(1, t)
    packet_rank, normal_rank = differentials.rank(), moments.rank()
    assert (t, packet_rank, normal_rank) == expected

    # A generic central translation separates weight characters. For the trace
    # hierarchy only the weights with nonconstant partial traces are needed.
    eigenvalues = [sum(x*y for x, y in zip(row, direction)) for row in charges]
    assert len(set(eigenvalues)) == len(eigenvalues)
    vandermonde = Matrix([[x**j for x in eigenvalues] for j in range(len(charges))])
    assert vandermonde.det() != 0
    surviving = moments.nullspace()
    kernel = Matrix.hstack(*surviving) if surviving else zeros(t, 0)
    higher = (vandermonde * differentials * kernel).applyfunc(simplify)
    assert higher[:2, :] == zeros(min(2, len(charges)), kernel.cols)
    assert higher.rank() == packet_rank - normal_rank
    assert len(differentials.nullspace()) + higher.rank() == kernel.cols


def check_single_a5():
    # A finite central cover has independent SL3 and SL2 torus factors.
    # The three vertical variables are x2,x3,x4. At the common zero of
    # the fundamental traces the derived differentials of the other terms vanish.
    omega = (-1 + sqrt(-3))/2
    a2_weights = [(1, 0), (0, 1), (-1, -1)]
    values = [1, omega, simplify(omega**2)]
    for rank in (6, 7, 8):
        charges, rows = [], []
        if rank >= 7:
            for weight, value in zip(a2_weights, values):
                a = (*weight, 0) if rank == 8 else weight
                charges.extend([a, tuple(-v for v in a)])
                rows.extend([[value, 0, 0], [0, 0, simplify(1/value)]])
        if rank in (6, 8):
            a = (1,) if rank == 6 else (0, 0, 1)
            charges.extend([a, tuple(-v for v in a)])
            rows.extend([[0, I, 0], [0, -I, 0]])
        direction = {6: (1,), 7: (1, 3), 8: (1, 3, 7)}[rank]
        expected = (3, rank-5, rank-5)
        check_trace_ranks(charges, Matrix(rows), expected, direction)
        print(f"E{rank} single A5: vertical dimension, partial-trace rank, "
              f"normal rank = {expected}")


def check_nonlinear_control():
    z, x, y, w = symbols("z x y w")
    phi = (z-1)*x + (z-1)**2*y**3
    assert diff(phi, x) == z-1
    assert diff(phi, y).subs(z, 1) == 0
    assert (z*diff(phi, z)).subs(z, 1) == x
    packets = Matrix([phi.expand().coeff(z, k) for k in range(3)])
    jac = packets.jacobian([x, y, w])
    check_trace_ranks([(0,), (1,), (2,)], jac, (3, 2, 1), (1,))
    assert jac[:, 1] == 3*y**2*Matrix([1, -2, 1])
    assert jac * eye(3)[:, 2] == zeros(3, 1)
    print("Nonlinear polynomial control: one trace-invisible direction and "
          "one direction detected by the second central derivative.")


def check_positive_quotients():
    # Mixed E7 on the sheet z=1, u=-1: stationarity gives x4=-x2.
    # Only x2 varies in the graded characters; x3 is absent.
    charges = [(1,),(-2,),(-1,),(2,)]
    rows = Matrix([[-1,0],[1,0],[1,0],[-1,0]])
    check_trace_ranks(charges,rows,(2,1,1),(1,))
    assert Matrix([a[0] for a in charges]).T * rows == Matrix([[-6,0]])
    indices = []
    for ambient, complement in (("E6",2),("E7",3)):
        determinant = int(Matrix(cartan(ambient)).det())
        quotient, remainder = divmod(6*complement,determinant)
        index = isqrt(quotient)
        assert remainder == 0 and index**2 == quotient
        indices.append(index)
    assert indices == [2,3]
    mixed_index = 2*indices[1]
    orders = set(permutations(range(3)))
    orbits = set()
    for sheet in orders:
        orbit = frozenset(tuple((i+k)%3 for i in sheet) for k in range(indices[1]))
        assert len(orbit) == indices[1] and orbit <= orders
        orbits.add(orbit)
    assert (2//indices[0],len(orbits),6//mixed_index) == (1,2,1)
    print("Fundamental-group indices and central-sheet descent: one plane, two lines, one line.")


if __name__ == "__main__":
    check_single_a5()
    check_nonlinear_control()
    check_positive_quotients()
