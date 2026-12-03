"""Run with sage -python. Exact defining-matrix and nonzero-wall controls."""
from math import factorial
from sage.all import NumberField, PolynomialRing, QQ, block_diagonal_matrix, identity_matrix, matrix, zero_matrix


def check_translated_cubic():
    base = PolynomialRing(QQ, "a")
    a = base.gen()
    field = NumberField(a**4 + 4*a**2 + 1, "xi")
    xi = field.gen()
    x = xi + 1/xi
    assert x*x == -2
    ident = identity_matrix(field, 4)
    j = matrix(field, 4, 4, lambda i, k: int(k == i+1))
    exp_j = sum((j**l/factorial(l) for l in range(1,4)), ident)
    g_top = xi * exp_j
    b = block_diagonal_matrix(xi*ident, ident/xi)
    g = block_diagonal_matrix(g_top, g_top.inverse().transpose())
    form = matrix.block([[zero_matrix(field,4), ident], [ident,zero_matrix(field,4)]])
    assert g.transpose()*form*g == form
    assert b.trace() == g.trace() == 4*x

    def adjoint_unnormalized(m):
        inv = m.inverse()
        return m.trace()*(m-inv) - (m*m-inv*inv)
    top = 4*j**3
    assert adjoint_unnormalized(g)-adjoint_unnormalized(b) == block_diagonal_matrix(top,-top.transpose())
    print("Spin8: exact nonsign cubic on a principal GL4 nilpotent verified.")


def check_wall_series():
    base = PolynomialRing(QQ, "l")
    l = base.gen()
    ring = PolynomialRing(base, "z")
    z = ring.gen()
    plus = ring(2)
    for power in range(1,9):
        residual = (1-z*plus)**2 * (plus**2-4) - l*z*z
        plus -= ring(residual[power]/4)*z**power
    expected = 2*l*z**3 + 16*l*z**5 + (10*l*l+96*l)*z**7
    assert plus - plus(-z) == expected
    print("Spin nonproper quadric: orders 3, 5 and 7 verified symbolically.")


def check_cyclic_inverse():
    for b in range(1,9):
        j = matrix(QQ, b, b, lambda i, k: int(k == i+1))
        ident = identity_matrix(QQ,b)
        for eps in (-1,1):
            # A residual nonzero scalar permits testing the b=1 orthogonal case.
            u = QQ(2)
            residual = QQ(5)
            tau = eps*(b*(u+1/u)+residual)
            def f(g):
                inv = g.inverse()
                return (tau*ident-g-inv)*(g-inv)
            fprime = (tau*(u+1/u)-2*(u+1/u)**2+4)/u
            assert fprime
            scaled = (tau-u-1/u)*(u-1/u)
            g = u*ident
            for k in range(1,b):
                error = f(g)-scaled*ident-j
                g -= (error[0,k]/fprime)*j**k
            assert f(g) == scaled*ident+j
            assert tau == eps*(g.trace()+g.inverse().trace()+residual)
            # Fixed-trace inverse is polynomial in J, so has exactly the target block.
            assert (g-u*ident).rank() == b-1
    print("Sixteen exact nonsemisimple block inversions and their trace constraints verified.")


if __name__ == "__main__":
    check_translated_cubic()
    check_wall_series()
    check_cyclic_inverse()

