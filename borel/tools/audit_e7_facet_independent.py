"""Independent E7 direction audit with SageMath 9.5 and Singular.

No project data files, quotient coefficients, or stored inverse points enter.
Use OPENBLAS_NUM_THREADS=1 sage -python tools/audit_e7_facet_independent.py
Optional positional arguments restrict to pair indices 0 through 27.
"""

from itertools import combinations, permutations, product
from random import Random
import sys
from time import monotonic

from sage.all import (
    GF,
    ZZ,
    QQ,
    Polyhedron,
    PolynomialRing,
    matrix,
    vector,
    prod,
    diagonal_matrix,
)

p = 1000003
F = GF(p)
degrees = (2, 5, 6, 8, 9, 12)
R = PolynomialRing(F, names=["a", "b", "c", "d", "e", "f"], order="degrevlex")
T = (756590, 840776, 239875, 619870, 991189, 833108)
Y = (170839, 678706, 573590, 975496, 370167, 20032, 1)


def roots():
    # A7 realization on the sum-zero hyperplane. S8 acts by permutations.
    def diff(i, j):
        return vector(QQ, [int(k == i) - int(k == j) for k in range(8)])

    def half(positive):
        return vector(QQ, [1 if k in positive else -1 for k in range(8)]) / 2

    a = matrix([diff(0, 1), half([3, 4, 5, 6]), *[diff(i, i + 1) for i in range(1, 6)]])
    B = a * a.transpose()
    assert B.det() == 2
    convert = a.transpose() * B.inverse()
    phi = matrix(
        [diff(i, j) for i, j in permutations(range(8), 2)]
        + [half(s) for s in combinations(range(8), 4)]
    )
    coords = (phi * convert).change_ring(ZZ)
    assert coords.nrows() == 126
    weights = matrix([r[:6] for r, k in zip(phi * a.transpose(), coords) if k[6] == 1])
    levi = matrix([r[:6] for r, k in zip(phi * a.transpose(), coords) if not k[6]])
    assert (weights.nrows(), levi.nrows()) == (27, 72)
    assert max(abs(k[6]) for k in coords) == 1
    assert all(-r in phi.rows() for r in phi.rows())
    C = B[:6, :6]
    assert C.det() == 3 and weights.transpose() * weights == 6 * C
    diffs = matrix([w - weights[0] for w in weights])
    assert (diffs * C.inverse()).change_ring(ZZ).transpose().elementary_divisors() == [
        1
    ] * 6
    return (a, convert, phi, coords, B, weights.change_ring(ZZ), levi.change_ring(ZZ))


def simplex(phi, coords):
    # All 576 directions found explicitly. The prior facet count proves
    # exhaustion. Check heights, determinants and every coordinate.
    normals = set()
    for s in [(-7,) + (1,) * 7, (-3,) * 3 + (1,) * 4 + (5,)]:
        for u in set(permutations(s)):
            normals.add(u)
            normals.add(tuple(-v for v in u))
    assert len(normals) == 576
    y = vector(F, Y)
    for v in normals:
        heights = phi * (vector(QQ, v) / 4)
        assert max(heights) == 2 and all(h in ZZ for h in heights)
        S = matrix([a for a, h in zip(coords, heights) if h == 2]).transpose()
        assert S.dimensions() == (7, 7) and abs(S.det()) == 2
        assert all(S.change_ring(F).solve_right(y))
    print("All 576 simplex directions verified", flush=True)


def torus(w, t):
    return vector(F, [prod(x**a for x, a in zip(t, r)) for r in w])


def fold(B, W, L):
    w = W.change_ring(F)
    t = tuple(map(F, T))
    vals = torus(W, t)
    f = sum(vals)
    h = w.transpose() * vals / f
    assert h == (B.change_ring(F) * vector(F, Y))[:6]
    rows = matrix([r - h for r in w])
    # Centered second moment, so the kernel is also the cokernel.
    K = rows.transpose() * diagonal_matrix(vals) * rows / f
    assert K.rank() == 5
    b = K.right_kernel().basis()[0]
    b = b / b[0]
    third = sum(v * x**3 for v, x in zip(vals, rows * b)) / f
    shift = torus(L, t) * (L.change_ring(F) * b)
    assert f and third and shift
    print(
        "f, kernel, normalized third derivative, displacement",
        f,
        b,
        third,
        shift,
        flush=True,
    )


def directions(a, convert, B, W, L):
    # Height-one normal for the standard frame is minus the projection
    # of e_7+e_8 onto sum-zero. The permutations thus cover 28 pairs.
    assert a * (vector(QQ, [1] * 6 + [-3, -3]) / 4) == vector([0] * 6 + [1])
    y = vector(F, Y) * a.change_ring(F)
    seen = set()
    Cinv = B[:6, :6].change_ring(F).inverse()
    result = []
    for pair in reversed(list(combinations(range(8), 2))):
        order = [i for i in range(8) if i not in pair] + list(pair)
        d = vector(F, [y[i] for i in order]) * convert.change_ring(F)
        assert d[6]
        angle = (B.change_ring(F) * d)[:6] / d[6]
        # Unnormalized E6 Lie Cartan target. The covector angle is in
        # fundamental coordinates. Use C^{-1} to pair it with weights.
        h = Cinv * angle
        assert all(L.change_ring(F) * h)
        w = W.change_ring(F)
        D = matrix([[F(k) * s ** (k - 1) for s in w * h] for k in degrees]) * w
        assert D.det()
        image = tuple(sum(s**k for s in w * h) for k in degrees)
        assert image not in seen
        seen.add(image)
        result.append(image)
    assert len(result) == 28
    return result


def allowed(C, d):
    # Character monomials whose highest weights are <= d*omega_1.
    inv = C.inverse()
    top = inv.column(0) * d

    def extend(prefix, bound):
        if len(prefix) == 6:
            if all(x in ZZ for x in bound):
                yield tuple(prefix)
            return
        v = inv.column(len(prefix))
        i = 0
        while all(x >= 0 for x in bound):
            yield from extend(prefix + [i], bound)
            bound = bound - v
            i += 1

    return list(extend([], top))


def elementary3(xs):
    # Trace, exterior square and exterior cube.
    a, b, c = F(0), F(0), F(0)
    for x in xs:
        a, b, c = a + x, b + x * a, c + x * b
    return a, b, c


def highest_weights(C, W, L):
    # Only the unit leading term is needed for triangularity. Verify it
    # without character tables or exterior-power decomposition routines.
    wedge2 = [a + b for a, b in combinations(W.rows(), 2)]
    wedge3 = [a + b + c for a, b, c in combinations(W.rows(), 3)]
    groups = (
        W.rows(),
        L.rows() + [vector(ZZ, 6)] * 6,
        wedge2,
        wedge3,
        [-a for a in wedge2],
        [-a for a in W],
    )
    inv = C.inverse()
    for i, weights in enumerate(groups):
        top = vector(ZZ, [int(a == i) for a in range(6)])
        assert weights.count(top) == 1
        D = (matrix([top - w for w in weights]) * inv).change_ring(ZZ)
        assert min(D.list()) >= 0


def base_points(C, W):
    # Translate by one weight and use the actual root lattice. For cubic
    # torsion, vanishing over Q(zeta_3) just means all three sums agree.
    V = (matrix([w - W[0] for w in W]) * C.inverse()).change_ring(ZZ)
    extended = [(1,) + tuple(row) for row in V]
    count = 0
    for s in product(range(3), repeat=6):
        chars = [int(q % 3) for q in V * vector(ZZ, s)]
        if any(chars.count(i) != 9 for i in range(3)):
            continue
        sums = [
            [sum(row[j] for row, r in zip(extended, chars) if r == k) for j in range(7)]
            for k in range(3)
        ]
        if not sums[0] == sums[1] == sums[2]:
            continue
        # Specialize zeta_3 to a primitive cube root modulo 7. A unit
        # determinant certifies nonvanishing in characteristic zero.
        A = V.change_ring(GF(7))
        H = A.transpose() * diagonal_matrix(GF(7), [2**r for r in chars]) * A
        assert H.det()
        count += 1
    assert count == 80
    print("80 distinct characteristic-zero cubic Morse base points", flush=True)


def volumes(coords, C, W):
    # Pulling triangulation in the effective simple-root lattice. Intersect
    # every face with ambient facets and retain maximal proper intersections.
    def volume(V):
        poly = Polyhedron(vertices=V.rows(), base_ring=QQ)
        vertices = [vector(ZZ, v) for v in poly.vertex_generator()]
        walls = [frozenset(f.ambient_V_indices()) for f in poly.facets()]

        def simplices(ids):
            if len(ids) == 1:
                yield [next(iter(ids))]
                return
            first = min(ids)
            candidates = {w & ids for w in walls if first not in w}
            maxima = []
            for face in sorted(candidates, key=len, reverse=True):
                if face and not any(face < m for m in maxima):
                    maxima.append(face)
                    for t in simplices(face):
                        yield [first] + t

        def determinant(indices):
            return abs(
                matrix([vertices[j] - vertices[indices[0]] for j in indices[1:]]).det()
            )

        return sorted(map(len, walls)), sum(
            determinant(t) for t in simplices(frozenset(range(len(vertices))))
        )

    V = (matrix([w - W[0] for w in W]) * C.inverse()).change_ring(ZZ)
    assert volume(V) == ([6] * 72 + [10] * 27, 360)
    assert volume(coords) == ([7] * 576 + [27] * 56, 21312)
    print("Facet types and effective volumes 360 and 21312", flush=True)


def interpolate(B, W, L):
    # Recompute all six invariant polynomials independently over F_p.
    C = B[:6, :6]
    highest_weights(C, W, L)
    H = W.change_ring(F) * C.change_ring(F).inverse() * W.change_ring(F).transpose()
    rng = Random(7903)
    sample = []
    for _ in range(370):
        t = [F(rng.randrange(1, p)) for _ in range(6)]
        vals = torus(W, t)
        a, c, d = elementary3(vals)
        f, e, _ = elementary3([1 / v for v in vals])
        b = F(6) + sum(torus(L, t))
        target = H * vals
        sample.append(
            ((a, b, c, d, e, f), tuple(sum(r**k for r in target) for k in degrees))
        )
    polys = []
    for j, (d, n) in enumerate(zip(degrees, (3, 19, 34, 82, 125, 370))):
        powers = allowed(C, d)
        assert len(powers) == n
        M = matrix(
            F,
            [
                [prod(x**i for x, i in zip(t, alpha)) for alpha in powers]
                for t, _ in sample[:n]
            ],
        )
        assert M.det()
        u = M.solve_right(vector(F, [v[j] for _, v in sample[:n]]))
        polys.append(R(dict(zip(powers, u))))
    print("Reconstructed invariant polynomials by full-rank interpolation", flush=True)
    return polys


def count(polys, image):
    # Keep the locus chi_1=0 in the ideal. Discard it using the zero
    # eigenvalue only after computing multiplication by chi_1.
    a = R.gen(0)
    eq = [g - z * a**k for g, z, k in zip(polys, image, degrees)]
    f = R.gen(5)
    c = eq[0].monomial_coefficient(f)
    assert c and eq[0].derivative(f) == c
    S = PolynomialRing(F, names=list(R.variable_names()[:5]), order="degrevlex")
    sub = S({tuple(e[:5]): -v / c for e, v in (eq[0] - c * f).dict().items()})
    phi = R.hom(list(S.gens()) + [sub], S)
    assert not phi(eq[0])
    I = S.ideal([phi(v) for v in eq[1:]])
    G = I.groebner_basis(algorithm="libsingular:slimgb")
    basis = list(S.ideal(G).normal_basis())
    assert len(basis) == 1080
    pos = {tuple(m.exponents()[0]): i for i, m in enumerate(basis)}

    def spectrum(ell):
        M = matrix(F, len(basis), len(basis))
        for i, m in enumerate(basis):
            for e, v in (m * ell).reduce(G).dict().items():
                M[i, pos[tuple(e)]] = v
        A = M.charpoly()
        zero = A.valuation()
        unit = A >> zero
        doubles = unit.gcd(unit.derivative())
        bad = doubles * doubles
        simple, rem = unit.quo_rem(bad)
        assert not rem and simple.is_squarefree() and not simple.gcd(doubles).degree()
        return int(zero), int(doubles.degree()), int(simple.degree())

    a = S.gen(0)
    degrees_found = spectrum(a)
    if degrees_found not in ((240, 3, 834), (240, 0, 840)):
        degrees_found = spectrum(a * (1 + S.gen(1) + 3 * S.gen(3) + 9 * S.gen(4)))
    return degrees_found


def main():
    start = monotonic()
    a, convert, phi, coords, B, W, L = roots()
    simplex(phi, coords)
    fold(B, W, L)
    base_points(B[:6, :6], W)
    volumes(coords, B[:6, :6], W)
    targets = directions(a, convert, B, W, L)
    polys = interpolate(B, W, L)
    for i in map(int, sys.argv[1:]) if len(sys.argv) > 1 else range(28):
        result = count(polys, targets[i])
        print(
            "Pair",
            i,
            "zero multiplicity, double gcd degree, simple count",
            result,
            "elapsed seconds",
            round(monotonic() - start),
            flush=True,
        )
        assert result == ((240, 3, 834) if i == 0 else (240, 0, 840))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
