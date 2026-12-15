"""Independent determinant and matrix checks for BC/D trace-polynomial data."""

from sage.all import QQ, ZZ, block_diagonal_matrix, identity_matrix, matrix, polygen


a = polygen(QQ, "a")


def radical_determinant_at(value, derivative, trace_shift, target):
    """Multiply in a tensor product of honest quadratic algebras at a scalar."""
    trace_derivative = derivative(value)
    additive = matrix(ZZ, 1, 1)
    for entry in target:
        radicand = entry**2 + 4*trace_derivative**2
        operator = matrix(ZZ, [[0, radicand], [1, 0]])
        additive = (additive.tensor_product(identity_matrix(ZZ, 2))
                    + identity_matrix(ZZ, additive.nrows()).tensor_product(operator))
    dimension = additive.nrows()
    scalar = (value - trace_shift)*trace_derivative
    return (scalar*identity_matrix(ZZ, dimension) - additive).det()


def polynomial_from_matrices(derivative, trace_shift, target):
    degree = (derivative.degree()+1) * 2**len(target)
    points = [(i, radical_determinant_at(i, derivative, trace_shift, target))
              for i in range(degree+1)]
    polynomial = a.parent().lagrange_polynomial(points)
    assert polynomial.degree() == degree
    assert polynomial(-2) == radical_determinant_at(-2, derivative, trace_shift, target)
    return polynomial


def test_lengths():
    cases = [
        (a, 0, [3, 3]), (a, 1, [3, 3]),
        (a - 1, 1, [2, 5, 7]), (a**2, 0, [2, 5, 7]),
        (a**2*(a+1), 0, [2, 5, 7]),
        (a + 1, 0, [2, 3, 7, 12]), (a + 1, 1, [1, 3, 7, 11]),
        (a, 0, [1, 2, 4, 8, 15]),
    ]
    for derivative, trace_shift, target in cases:
        polynomial = polynomial_from_matrices(derivative, trace_shift, target)
        remaining = polynomial
        for root, _ in derivative.roots(QQ):
            while remaining(root) == 0:
                remaining, residue = remaining.quo_rem(a - root)
                assert residue == 0
        lost = polynomial.degree() - remaining.degree()
        assert lost == 2*derivative.degree() + 2*int(derivative(trace_shift) == 0)
    for target in [[2, 3], [2, 3, 7], [1, 2, 4, 8]]:
        derivative = a*(a+1)
        polynomial = polynomial_from_matrices(derivative, 0, target)
        assert polynomial.gcd(derivative).degree() == 0


def symplectic_jordan_block():
    first = matrix(QQ, [[1, 2], [0, 1]])
    second = matrix(QQ, [[2, 0], [0, QQ(1)/2]])
    source = block_diagonal_matrix(first, second)
    derivative_value = 2*source.trace()  # F(a) = a^2
    target = derivative_value*(source - source.inverse())
    assert target[:2, :2] != 0 and target[:2, :2]**2 == 0
    for i, block in enumerate([first, second]):
        local_target = target[2*i:2*i+2, 2*i:2*i+2]
        b = derivative_value*block.trace()
        assert (local_target + b)/(2*derivative_value) == block
        assert local_target**2 + 4*derivative_value**2 == b**2*identity_matrix(QQ, 2)


if __name__ == "__main__":
    test_lengths()
    symplectic_jordan_block()
    print("Verified eight wall lengths, three off-wall targets and rank-two Jordan reconstruction.")

