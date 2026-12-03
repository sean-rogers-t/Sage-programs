"""Check the effective-sheet norm by multiplication in the full quadratic algebra."""

from itertools import combinations

from sage.all import QQ, TermOrder, matrix, prod
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing


def check(target, coupling):
    n = len(target)
    assert sum(target) == 0 and len(coupling) == n
    ring = PolynomialRing(QQ, n, names="y", order=TermOrder("degrevlex", n))
    y = ring.gens()
    basis = [prod((y[i] for i in range(n) if mask & (1 << i)), ring.one())
             for mask in range(2**n)]
    equations = [y[i]**2 - target[i]**2 - 2*coupling[i]**2*sum(y)
                 for i in range(n)]
    # Pairwise coprime leading monomials y_i^2 give a Groebner basis.
    common = 1 + sum(QQ(k)**2/c for k, c in zip(coupling, target))
    assert common != 0
    for j in range(n):
        x = (target[j] + y[j])/2
        rows = []
        for monomial in basis:
            reduced = (x*monomial).reduce(equations)
            rows.append([reduced.monomial_coefficient(m) for m in basis])
        characteristic = matrix(QQ, rows).charpoly()
        variable = characteristic.parent().gen()
        # The two persistent P=0 sections have x_j=0 and x_j=c_j.
        residual, remainder = characteristic.quo_rem(variable*(variable-target[j]))
        assert remainder == 0 and residual.degree() == 2**n - 2
        others = [target[i] for i in range(n) if i != j]
        subset_product = prod(sum(subset) for size in range(1, n)
                              for subset in combinations(others, size))
        predicted = -coupling[j]**(2*(2**(n-1)-1))*common*subset_product
        assert predicted != 0 and residual[0] == predicted
    print(f"N={n}, coupling={coupling}: all {n} multiplication norms agree.")


if __name__ == "__main__":
    for target in [(1, 2, -3), (1, 2, 4, -7), (1, 2, 4, 8, -15)]:
        check(target, (1,)*len(target))
        check(target, tuple(range(1, len(target)+1)))
