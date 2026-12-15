"""Direct algebra checks for multiples of rho. Run in Sage."""

from itertools import combinations, permutations
from sage.all import (
    GF,
    QQ,
    PolynomialRing,
    matrix,
    prod,
    vector,
    RootSystem,
    CartanMatrix,
    Permutation,
)


def a3(field):
    R = PolynomialRing(field, "x", 3)
    x = list(R.gens()) + [R.one()]
    Phi = prod(a + b for a, b in combinations(x, 2))

    # Log derivative along the i-th coordinate minus the final coordinate,
    # applied to a homogeneous degree-six expression in the chart x4=1.
    def DF(f):
        d = [a * f.derivative(a) for a in x[:-1]]
        return [g + sum(d) - 6 * f for g in d]

    F = DF(Phi)
    J = matrix([DF(f) for f in F]).det()
    K = J // Phi
    assert K * Phi == J
    # At a single target test the full effective fiber independently.
    U = R.ideal([F[0] ** 2 - prod(x) ** 3, F[1] - 5 * F[0], F[2] - 31 * F[0]])
    for f in x[:-1] + [Phi]:
        U = U.saturation(R.ideal(f))[0]
    assert U.vector_space_dimension() == 96
    assert (U + R.ideal(K)).vector_space_dimension() == 0
    print("effective fiber length", 96, flush=True)
    L = F[0] + 7 * F[1] + 19 * F[2]
    I = R.ideal([K, L**2 - prod(x) ** 3, F[2] - 31 * F[0] - 11 * F[1]])
    for f in x[:-1] + [Phi, L]:
        I = I.saturation(R.ideal(f))[0]
    basis = list(I.normal_basis())
    print("critical ratio length", len(basis), flush=True)
    assert len(basis) == 384

    def matrix_of(f):
        rows = []
        for b in basis:
            d = I.reduce(b * f).dict()
            rows.append([d.get(t.exponents()[0], 0) for t in basis])
        return matrix(field, rows)

    assert matrix_of(x[0]).charpoly().is_squarefree()
    A = matrix_of(F[0]) * matrix_of(L).inverse()
    P = A.charpoly()
    g = P.gcd(P.derivative())
    assert g.degree() == 192 and g**2 == P and g[0] and g.is_squarefree()
    print("distinct nonzero line values", g.degree(), flush=True)


def edge(typ, i, d, dual):
    roots = RootSystem(typ).root_lattice().positive_roots()
    A = CartanMatrix(typ)
    n = A.nrows()
    longest = max(b.norm_squared() for b in roots)

    def weight(b):
        return 2 * d + 1 if dual and b.norm_squared() != longest else d

    a = sum(weight(b) * vector(QQ, b.to_vector()) for b in roots) / 2
    labels = A * a
    P = [j for j in range(n) if A[i, j] == -1]
    assert len(P) >= 2
    R = PolynomialRing(QQ, "x", n)
    x = R.gens()
    w = x[i]
    target = n - 2 + len(P) - 1
    pole = int(labels[i] % 2)
    Jdegree = target + pole * (n - 2)

    def cut(f, m):
        return R({u: c for u, c in f.dict().items() if sum(u) <= m})

    # Expand the full product first. Differentiate actual monomials in the
    # shifted chart before truncating the normalized log Hessian determinant.
    f = R.one()
    for b in roots:
        z = cut(
            prod((x[j] - int(i == j)) ** v for j, v in enumerate(b.to_vector())),
            Jdegree + 2,
        )
        f = cut(f * sum(z**q for q in range(weight(b) + 1)), Jdegree + 2)

    def op(f, j):
        return (x[j] - int(i == j)) * f.derivative(x[j]) - a[j] * f

    H = [[cut(op(op(f, j), l), Jdegree) for l in range(n)] for j in range(n)]
    J = R.zero()
    for p in permutations(range(n)):
        term = R(Permutation([v + 1 for v in p]).signature())
        for j, l in enumerate(p):
            term = cut(term * H[j][l], Jdegree)
        J += term
    assert J and not cut(J, Jdegree - 1)
    lead = cut(f, pole)
    k = J // (lead ** (n - 2))
    assert k * lead ** (n - 2) == J
    tau = 1 if pole else 1 + 4 / (labels[i] * (labels[i] + 2))
    V = w - sum(x[j] for j in P)
    c = {j: 4 * ((1 if labels[j] >= 2 else -1) - int(A[j, i] == -2)) + 2 for j in P}
    B = matrix(
        [
            [int(j == l) * x[j] * (V + c[j] * x[j]) - tau * x[j] * x[l] for l in P]
            for j in P
        ]
    )
    av = vector([a[j] for j in P])
    q = (av * B.adjugate() * av) * prod(x[j] for j in range(n) if j not in P + [i])
    assert k / k.lc() == q / q.lc()
    print(
        typ,
        i,
        d,
        "dual" if dual else "uniform",
        "initial degree",
        k.degree(),
        flush=True,
    )


if __name__ == "__main__":
    for typ in ["A3", "B3", "D4", "F4"]:
        for d in (1, 2):
            for dual in [False, True] if typ in ("B3", "F4") else [False]:
                edge(typ, 1, d, dual)
    a3(GF(65537))
