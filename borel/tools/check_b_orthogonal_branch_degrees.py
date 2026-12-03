"""Independently count regular-spectrum ordered B2/B3 branch values on one line."""

from sage.all import GF, PolynomialRing, matrix, prod


def check(rank, expected):
    names = ["s", "p", "t"] if rank == 2 else ["s", "p", "q", "t"]
    ring = PolynomialRing(GF(1009), names, order="degrevlex")
    s, p = ring.gens()[:2]
    t = ring.gens()[-1]
    polynomials = PolynomialRing(ring, "u")
    u = polynomials.gen()
    source = u**2 - s*u + p
    if rank == 3:
        source = u**3 - s*u**2 + p*u - ring.gen(2)

    def multiplication(value):
        columns = [(value*u**i) % source for i in range(rank)]
        return matrix(ring, rank, rank, lambda i, j: columns[j][i])

    h = multiplication((s + 1)*u - 2*u**2 + 4)
    w_squared = multiplication(u**2 - 4)
    jacobian = h.det()
    for j in range(rank):
        replace = h.__copy__()
        replace.set_column(j, w_squared.column(j))
        jacobian += replace.det()

    spectrum = multiplication((u**2 - 4)*(s + 1 - u)**2)
    actual = spectrum.charpoly("y")
    c = [t + 3, 3*t + 7, 5*t + 13][:rank]
    y = actual.parent().gen()
    prescribed = prod(y - a**2 for a in c)
    ideal = ring.ideal([jacobian] + (actual - prescribed).list())
    basis = ideal.groebner_basis(algorithm="libsingular:slimgb")
    computed = ring.ideal(basis)
    assert computed.vector_space_dimension() == expected
    lex = computed.transformed_basis(algorithm="fglm")
    eliminant, = [
        f.univariate_polynomial() for f in lex
        if tuple(str(x) for x in f.variables()) == ("t",)
    ]
    assert eliminant.degree() == expected and eliminant.is_squarefree()
    walls = prod(c) * prod(c[i]**2 - c[j]**2 for i in range(rank) for j in range(i))
    assert eliminant.gcd(eliminant.parent()(walls.univariate_polynomial())).degree() == 0
    print(f"B{rank}: {expected} distinct regular-spectrum branch values over F1009-bar.")


if __name__ == "__main__":
    check(2, 16)
    check(3, 120)
