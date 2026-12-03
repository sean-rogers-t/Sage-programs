"""Count isolated simple discriminant roots on affine lines over QQ using Sage."""

from math import comb

from sage.all import PolynomialRing, QQ


def check(direction, offset):
    n = len(direction)
    assert sum(direction) == sum(offset) == 0
    coefficients = PolynomialRing(QQ, "t")
    t = coefficients.gen()
    parameters = PolynomialRing(coefficients, "p")
    p = parameters.gen()
    algebra = PolynomialRing(parameters, "x")
    x = algebra.gen()

    # Iterating simultaneous conjugates constructs prod(x - sum v_i),
    # v_i^2 = c_i^2 + 4p, without adjoining any algebraic numbers.
    product = x
    for a, b in zip(direction, offset):
        square = parameters((a*t + b)**2) + 4*p
        even, odd = algebra.zero(), algebra.zero()
        for j, coefficient in enumerate(product.list()):
            for k in range(j+1):
                term = coefficient * comb(j, k) * x**(j-k) * square**(k//2)
                if k % 2:
                    odd += term
                else:
                    even += term
        product = even**2 - square * odd**2

    norm = product(2*p)
    assert norm.valuation() == 2  # two tautological sections
    residual = norm // p**2
    assert residual.degree() == 2**n - 2
    assert residual.leading_coefficient().is_constant()
    discriminant = residual.discriminant()
    assert discriminant
    # Removing the repeated part discards apparent branch values where the
    # primitive coordinate p agrees on distinct unramified sheets.
    repeated = discriminant.gcd(discriminant.derivative())
    squarefree = discriminant // repeated
    simple = squarefree // squarefree.gcd(repeated)
    degree = n * (2**n - 4)
    assert simple.degree() == degree, (n, simple.degree(), degree)
    print(f"SL_{n}: {degree} simple discriminant roots on a translated line.")


if __name__ == "__main__":
    check((1, 2, -3), (4, -1, -3))
    check((1, 3, 7, -11), (4, -12, 5, 3))
