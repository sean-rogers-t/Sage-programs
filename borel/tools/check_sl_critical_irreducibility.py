"""Exact small-base-case absolute irreducibility certificates for the log Jacobian."""

from collections import Counter
from itertools import product

from sage.all import GF, PolynomialRing, matrix, prod


def tree_edges(word, n):
    """Recover the labeled tree encoded by its Prüfer word."""
    degrees = [1 + word.count(i) for i in range(n)]
    edges = []
    for j in word:
        i = degrees.index(1)
        edges.append((i, j))
        degrees[i] -= 1
        degrees[j] -= 1
    edges.append(tuple(i for i in range(n) if degrees[i] == 1))
    return edges


def log_jacobian_terms(n):
    # Matrix-tree expansion, with the final torus coordinate set to 1.
    # Multiply by the product of each remaining coordinate to the n-1 power.
    terms = Counter()
    for word in product(range(n), repeat=n-2):
        edges = tree_edges(word, n)
        for signs in product((-1, 1), repeat=n-1):
            exponents = [n-1] * n
            for (i, j), sign in zip(edges, signs):
                exponents[i] += sign
                exponents[j] -= sign
            terms[tuple(exponents[:-1])] += 1
    return terms


def check(n):
    field = GF(101)
    ring = PolynomialRing(field, names=("x", "y"))
    x, y = ring.gens()
    parameters = [(1, 3, 4), (3, 7, 11), (5, 19, 23), (13, 17, 31)]
    linear = [a*x+b*y+c for a, b, c in parameters[:n-1]]
    powers = [[line**e for e in range(2*n-1)] for line in linear]
    terms = log_jacobian_terms(n)
    degree = n*(n-1)
    assert max(map(sum, terms)) == degree
    section = ring.zero()
    for exponents, coefficient in terms.items():
        term = ring(coefficient)
        for table, exponent in zip(powers, exponents):
            term *= table[exponent]
        section += term
    # Independent construction by direct determinant. Multiplying every
    # row by the product of coordinates clears every edge denominator.
    coordinates = linear + [ring.one()]
    laplacian = matrix(ring, n-1, n-1)
    for i in range(n-1):
        for j in range(n):
            if i == j:
                continue
            scale = prod(coordinates[k] for k in range(n) if k not in (i, j))
            edge = scale * (coordinates[i]**2 + coordinates[j]**2)
            laplacian[i, i] += edge
            if j < n-1:
                laplacian[i, j] -= edge
    assert laplacian.det() == section
    assert section.total_degree() == degree
    factors = list(section.factor())
    assert len(factors) == 1 and factors[0][1] == 1, factors
    dx, dy = section.derivative(x), section.derivative(y)
    for a, b in product(field, repeat=2):
        if section(a, b) == 0 and (dx(a, b) != 0 or dy(a, b) != 0):
            print(f"SL_{n}: degree {degree} plane section irreducible over F_101; "
                  f"smooth rational point ({a},{b}).")
            return
    raise AssertionError("no smooth rational point found")


if __name__ == "__main__":
    for n in (3, 4, 5):
        check(n)
