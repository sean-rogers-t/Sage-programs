"""Independent E8 volume audit via products of reflections. Run with sage -python."""

from collections import Counter
from math import factorial, isqrt, prod
from sage.all import ZZ, RootSystem, PermutationGroup, matrix, identity_matrix, vector


def table(T):
    """Order and lattice volume in the root lattice, with no factorial."""
    r = int(T[1:])
    R = RootSystem(T).root_lattice()
    W = R.weyl_group(prefix="s")
    roots = list(R.roots())
    index = {a: i for i, a in enumerate(roots)}
    M = matrix(ZZ, [list(x.to_vector()) for x in roots])
    C = matrix(ZZ, R.cartan_type().cartan_matrix())
    ip = (M * C * M.transpose()).rows()
    base = [index[a] for a in R.simple_roots()]
    assert M.matrix_from_rows(base) == identity_matrix(r)

    # GAP enumerates conjugacy classes in the faithful root permutation action.
    G = PermutationGroup(
        [[index[s.action(a)] + 1 for a in roots] for s in W.simple_reflections()]
    )
    classes = G.conjugacy_classes_representatives()
    assert G.order() == W.cardinality()

    def signature(w):
        # Both statistics are class functions. Check injectivity on classes
        # before using them for transition lookup.
        profile = Counter(ip[i][t - 1] for i, t in enumerate(w.domain()))
        return tuple(w.cycle_type()), tuple(sorted(profile.items()))

    assert len(set(map(signature, classes))) == len(classes)
    refl = {
        G([index[a - int(ip[i][j]) * b] + 1 for i, a in enumerate(roots)])
        for j, b in enumerate(roots)
        if b.is_positive_root()
    }
    assert len(refl) == len(roots) // 2

    def determinant(w):
        mat = matrix(ZZ, [M[w(i + 1) - 1] for i in base])
        assert mat * C * mat.transpose() == C
        return (identity_matrix(r) - mat).determinant()

    edges = {signature(w): Counter(signature(w * g) for g in refl) for w in classes}
    dets = {signature(w): determinant(w) for w in classes}
    assert all(
        set(row) <= set(edges) and sum(row.values()) == len(refl)
        for row in edges.values()
    )

    # Dynamic count of ordered reflection words. A class state stores the
    # total count for that entire class, not the count for a representative.
    counts = Counter({signature(G.one()): 1})
    for _ in range(r):
        new = Counter()
        for a, n in counts.items():
            for b, m in edges[a].items():
                new[b] += n * m
        counts = new
    assert sum(counts.values()) == len(refl) ** r
    hist = Counter()
    for a, n in counts.items():
        d = dets[a]
        if not d:
            continue
        k = isqrt(int(d // C.det()))
        assert k * k * C.det() == d
        hist[k] += n
    for k in hist:
        assert hist[k] % factorial(r) == 0
        hist[k] //= factorial(r)
    # Squared-minor checksum from all positive roots by Cauchy--Binet.
    assert (
        sum(k * k * n for k, n in hist.items()) == (M.transpose() * M / 2).determinant()
    )
    volume = sum(k * n for k, n in hist.items())
    print(
        T,
        "classes",
        len(classes),
        "order",
        G.order(),
        "indices",
        dict(sorted(hist.items())),
        "volume",
        volume,
        flush=True,
    )
    return G.order(), volume


def components(C, omitted):
    remaining = set(range(C.nrows())) - {omitted}
    while remaining:
        I = {min(remaining)}
        while True:
            J = I | {j for j in remaining if any(C[i, j] for i in I)}
            if J == I:
                break
            I = J
        remaining -= I
        yield C.matrix_from_rows_and_columns(sorted(I), sorted(I))


def path_lattice(C):
    """Use the inverse Cartan test, with no prescribed paths or congruence rows."""
    roots = RootSystem("E8").root_lattice().positive_roots()
    supports = [tuple(i for i, c in enumerate(a.to_vector()) if c) for a in roots]
    # Every connected node set is the support of its simple-root sum.
    # A connected size-s subset is A_s iff it contains s(s+1)/2 positive roots.
    rows = list((420 * identity_matrix(ZZ, 8)).rows())
    counts = Counter()
    all_blocks = []
    for I in sorted(set(supports)):
        s = len(I)
        block = C.matrix_from_rows_and_columns(I, I)
        path = 2 * sum(set(J) <= set(I) for J in supports) == s * (s + 1)
        far = [j for j in range(8) if j not in I and all(C[i, j] == 0 for i in I)]
        if path and far:
            counts[s] += 1
        if not far and path:
            continue
        shifted = []
        for r in block.inverse().rows():
            u = vector(ZZ, 8)
            for i, v in zip(I, r):
                u[i] = ZZ(420 * v)
            shifted.append(u)
        if far and path:
            rows.extend(shifted)
        all_blocks.extend(shifted)
    assert sorted(counts.items()) == list(enumerate([8, 7, 7, 6, 3, 1], 1))
    Q = matrix(ZZ, rows)
    E = Q.row_module().basis_matrix()
    assert E.nrows() == 8
    assert all(u in Q.row_module() for u in all_blocks)
    factors = [420 // i for i in reversed(E.elementary_divisors())]
    assert factors == [2, 6, 60, 60, 60, 60, 60, 420]
    assert prod(factors) == 3919104000000
    sharp = Q * vector(ZZ, [1, 1, 1, 2, 1, 1, 1, 1])
    assert all(any((g * m) % 420 for g in sharp) for m in range(1, 420))
    print(
        "Eligible A counts",
        sorted(counts.items()),
        "full-volume label factors",
        factors,
    )


def main():
    known = ("A1", "A2", "A3", "A4", "A6", "A7", "D5", "D7", "E6", "E7", "E8")
    data = {T: table(T) for T in known}
    # These finite ADE blocks are distinguished by rank and Cartan determinant.
    key = {
        (int(T[1:]), RootSystem(T).cartan_type().cartan_matrix().det()): T
        for T in known
    }
    assert len(key) == len(known)
    group_order, volume = data["E8"]
    C = matrix(ZZ, RootSystem("E8").cartan_type().cartan_matrix())
    assert C.det() == 1
    path_lattice(C)
    rho = C.inverse() * vector(ZZ, [1] * 8)
    assert all(4 * C.inverse()[i, j] <= rho[i] for i in range(8) for j in range(8))
    print("rho", rho)
    total = 0
    pyramids = 0
    for i in range(8):
        types = [key[B.nrows(), B.det()] for B in components(C, i)]
        order = prod(data[t][0] for t in types)
        assert group_order % order == 0
        count = group_order // order
        area = factorial(7) * prod(data[t][1] for t in types)
        contribution = count * area
        print(i + 1, "+".join(sorted(types, reverse=True)), count, area, contribution)
        total += contribution
        pyramids += contribution * rho[i]
    N = volume * factorial(8)
    assert N == pyramids == 17667869767833600
    assert total == 460141391001600
    print("N, area, affine branch degree at d=1", N, total, 8 * N)
    print("Genus coefficients", 7 * N // 2, -total // 2, 1)
    for d in (2, 4):
        degree = N * d**8
        surface = total * d**7
        print(
            "d, degree, area, genus",
            d,
            degree,
            surface,
            1 + (7 * degree - surface) // 2,
        )


if __name__ == "__main__":
    main()
