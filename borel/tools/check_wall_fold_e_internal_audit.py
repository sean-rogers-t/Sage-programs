"""Independent d=1 pencil audit for WALL_DET_INTERNAL_RAYS.

Run with sage -python. Reuses only the supplied residue-field points.
Instead of restricting to spectator blocks, vary an actual angular letter,
take the lowest-order term of the entire first-layer Hessian determinant
with second layer perturbation, and differentiate the full determinant
coefficient. The Levi Cartan squares come from Sage's own character rings.
"""

from collections import Counter
from itertools import permutations, combinations_with_replacement, product
from functools import lru_cache

from sage.all import (
    CartanMatrix,
    GF,
    PolynomialRing,
    RootSystem,
    WeylCharacterRing,
    ZZ,
    matrix,
    vector,
    prod,
    identity_matrix,
    zero_matrix,
)

from check_wall_det_internal import WITNESS

K = GF(101)


@lru_cache(None)
def square(C, highest):
    n = len(highest)
    for typ in "ADE":
        try:
            D = CartanMatrix([typ, n])
        except (ValueError, TypeError):
            continue
        for perm in permutations(range(n)):
            if C != D.matrix_from_rows_and_columns(perm, perm):
                continue
            A = WeylCharacterRing([typ, n], style="coroots")
            lam = tuple(highest[perm.index(j)] for j in range(n))
            cor = A.space().simple_coroots()
            weights = A(tuple(2 * h for h in lam)).weight_multiplicities()
            result = {}
            for w, m in weights.items():
                labels = vector([w.inner_product(cor[j + 1]) for j in perm])
                exps = C.inverse() * (2 * vector(highest) - labels)
                result[tuple(map(ZZ, exps))] = m
            return result
    raise ValueError((C, highest))


@lru_cache(None)
def layers(n, i):
    rs = RootSystem(["E", n])
    C = rs.cartan_type().cartan_matrix()
    J = [j for j in range(n) if j != i]
    M = C.matrix_from_rows_and_columns(J, J)
    highest = vector([-C[i, j] for j in J])
    wt = M.inverse() * highest
    components = []
    terms = []
    for j in range(n - 1):
        if highest[j] == 0:
            continue
        todo = {j}
        while True:
            more = todo.union(*[{k for k in range(n - 1) if M[l, k] < 0} for l in todo])
            if more == todo:
                break
            todo = more
        ids = sorted(todo)
        D = M.matrix_from_rows_and_columns(ids, ids)
        D.set_immutable()
        terms.append(square(D, tuple(highest[j] for j in ids)))
        components.append(ids)
    P, Q = Counter(), Counter()
    for b in rs.root_lattice().positive_roots():
        if b[i + 1] in (1, 2):
            (P if b[i + 1] == 1 else Q)[tuple(b[j + 1] for j in J)] += 1
    for a, b in combinations_with_replacement(P, 2):
        Q[tuple(x + y for x, y in zip(a, b))] += 1
    for choice in product(*(q.items() for q in terms)):
        v = [0] * (n - 1)
        for ids, (ex, m) in zip(components, choice):
            for j, k in zip(ids, ex):
                v[j] = k
        Q[tuple(v)] -= prod(m for _, m in choice)
    assert min(Q.values()) >= 0
    return wt, components, P, Q


def monomial(w, z):
    return prod(x**k for x, k in zip(z, w))


def hessian(F, z, shift, derivs=()):
    M = zero_matrix(K, len(z))
    for w, m in F.items():
        v = vector(K, w) - shift
        M += m * monomial(w, z) * prod(w[j] for j in derivs) * v.column() * v.row()
    return M


def check(w, point, regular):
    n, i, l = w
    wt, parts, P, Q = layers(n, i)
    z = vector(K, point)
    assert all(z)
    wt = vector(K, wt)
    ids = parts[l]
    outside = [k for k in range(n - 1) if k not in ids]
    m = len(outside) - 1
    for h, arm in enumerate(parts):
        terms = {tuple(x[j] for j in arm) for x in P}
        values = [z[j] for j in arm]
        assert bool(sum(monomial(x, values) for x in terms)) == (h != l)
    k = next(j for j in ids if max(x[j] for x in P) == 1)
    assert sum(x[k] * monomial(x, z) for x in P)
    H = hessian(P, z, wt)
    A = hessian(P, z, wt, (k,))
    B = hessian(Q, z, 2 * wt)
    assert H.nullity() == m
    R = PolynomialRing(K, names="h,t")
    h, t = R.gens()
    pencil = (
        (H + t * (A * h + B)).determinant().coefficient({t: m}).univariate_polynomial()
    )
    if regular:
        assert pencil.degree() == m and pencil.is_irreducible()
    else:
        assert pencil.degree() == m - 1
        for j in outside:
            U = hessian(P, z, wt, (j,))
            V = hessian(P, z, wt, (k, j))
            f = (H + t * A + h * (U + t * V)).determinant()
            if f.monomial_coefficient(h * t**m):
                break
        else:
            raise AssertionError("No transverse simple zero")
    return m


if __name__ == "__main__":
    for w, (p, q) in WITNESS.items():
        assert check(w, p, True) == check(w, q, False)
    print(len(WITNESS), "full Hessian pencil and pole tests passed.")
