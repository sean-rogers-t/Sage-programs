"""Independent face and axis tests for EXCEPTIONAL_LARGE_TARGET_AUDIT.md.

Run from borel with assertions enabled:

    sage -python tools/audit_large_target_axes.py

Uses Sage 9.5 polyhedra, integral linear algebra and exact cyclotomic
arithmetic. Reads no saved root tables, degree witnesses or project code.
"""

from collections import Counter
from itertools import product

from sage.all import (
    CartanMatrix, CyclotomicField, Polyhedron, QQ, ZZ, block_matrix,
    diagonal_matrix, identity_matrix, matrix, vector,
)


def root_polytope(rank):
    cartan = matrix(ZZ, CartanMatrix(["E", rank]))
    todo = list(identity_matrix(ZZ, rank).rows())
    roots = set()
    while todo:
        alpha = todo.pop()
        if tuple(alpha) in roots:
            continue
        roots.add(tuple(alpha))
        labels = cartan * alpha
        for i in range(rank):
            beta = vector(ZZ, list(alpha))
            beta[i] -= labels[i]
            todo.append(beta)
    assert len(roots) == {6: 72, 7: 126}[rank]
    polytope = Polyhedron(vertices=sorted(roots))
    facets = Counter((u.b(), len(list(u.incident())))
                     for u in polytope.inequalities())
    ridges = Counter(len(g.vertices()) for g in polytope.faces(rank - 2))
    assert facets == {6: {(1, 16): 54}, 7: {(2, 7): 576, (1, 27): 56}}[rank]
    assert ridges == {6: {5: 432, 8: 270}, 7: {6: 4032, 10: 756}}[rank]
    print("E%d (primitive height, facet size)" % rank, dict(facets),
          "ridge sizes", dict(ridges), flush=True)
    return cartan, roots, polytope


def check_e6_axes():
    cartan, roots, polytope = root_polytope(6)
    inverse = cartan.inverse()

    # On the auxiliary torus, the ridge sum will be sum(w_i^2+w_i^-2).
    # Its value and first moments vanish exactly at w_i = i^q_i with
    # two w_i^2 equal to +1 and two equal to -1. The next log derivative
    # matrix there is diagonal with entries 8 w_i^2, hence nonsingular.
    signs = [q for q in product(range(4), repeat=4) if sum(i % 2 for i in q) == 2]
    assert len(signs) == 96
    expected = block_matrix([[2*identity_matrix(4)], [-2*identity_matrix(4)]])
    count = 0
    for face in polytope.faces(4):
        if len(face.vertices()) != 8:
            continue
        heights = matrix(ZZ, [-u.A() for u in face.ambient_Hrepresentation()])
        assert heights.elementary_divisors() == [1, 1]
        # Choose an orthogonal splitting of the two heights. If a root
        # has heights (h,k) and tangent exponents m below, its monomial is
        # s^-h t^-k w^m on a finite tangent torus cover. Both normal
        # coordinates keep primitive order by the Smith check.
        section = inverse * heights.transpose()
        section *= (heights * section).inverse()
        layers = {}
        for row in roots:
            root = vector(QQ, row)
            pair = heights * root
            if 1 in pair:
                layers.setdefault(tuple(pair), []).append(root - section*pair)
        # Every omitted term in st*Phi is divisible by st and therefore
        # irrelevant on the axes, even after tangent differentiation.
        assert set(layers) == {(1, 1), (1, 0), (0, 1)}
        basis = matrix([v for v in layers[1, 1] if tuple(v) > tuple(-v)])
        assert basis * cartan * basis.transpose() == identity_matrix(QQ, 4)
        # All doubled tangent coordinates are integral even away from the
        # axes, so the displayed monomial substitution uses no fractional
        # powers. Checking it on the simple roots is enough.
        (2 * basis * cartan).change_ring(ZZ)
        for pair, vectors in layers.items():
            exps = (2 * matrix(vectors) * cartan * basis.transpose()).change_ring(ZZ)
            assert exps.nrows() == 8
            if pair == (1, 1):
                assert set(map(tuple, exps)) == set(map(tuple, expected))
                continue
            assert all(abs(k) == 1 for k in exps.list())
            for q in signs:
                phases = [sum(x*y for x, y in zip(q, b)) % 4 for b in exps]
                # Exact arithmetic in Z[i]. A sum of powers of i vanishes
                # iff its weights at opposite phases agree. Test scalar
                # and all four logarithmic first moments separately.
                for coefficients in [[1]*8] + list(exps.columns()):
                    totals = [sum(x for x, y in zip(coefficients, phases) if y == j)
                              for j in range(4)]
                    assert totals[:2] == totals[2:]
        count += 1
    assert count == 270
    print("All 270 E6 cross-ridge axis identities hold at all 96 lifted zeros.",
          flush=True)


def check_e7_bounds():
    cartan, roots, polytope = root_polytope(7)
    for u in polytope.inequalities():
        if u.b() == 2:
            assert abs(matrix(ZZ, [list(v) for v in u.incident()]).det()) == 2
    for face in polytope.faces(5):
        if len(face.vertices()) == 10:
            vertices = matrix(QQ, [list(v) for v in face.vertices()])
            center = sum(vertices.rows()) / 10
            shifted = matrix([v-center for v in vertices.rows()])
            assert shifted.rank() == 5 and all(-v in shifted.rows() for v in shifted.rows())

    normals = {tuple(-u.A()) for u in polytope.inequalities() if u.b() == 1}
    todo = [tuple([0]*6 + [1])]
    seen = set()
    while todo:
        x = todo.pop()
        if x not in seen:
            seen.add(x)
            todo.extend(tuple(vector(QQ, x) - x[i]*cartan.row(i)) for i in range(7))
    assert seen == normals

    # Translate the node-seven facet in its own full root difference
    # lattice. The six remaining simple-root coordinates are integral.
    face = sorted(v for v in roots if v[6] == 1)
    rows = matrix(ZZ, [vector(ZZ, v[:6]) - vector(ZZ, face[0][:6]) for v in face])
    assert rows.transpose().elementary_divisors() == [1]*6
    hull = Polyhedron(vertices=rows.rows())
    vertices = [vector(ZZ, list(v)) for v in hull.vertices()]
    volume = 0
    for simplex in hull.triangulate(engine="internal"):
        volume += abs(matrix(ZZ, [vertices[j]-vertices[simplex[0]]
                                  for j in simplex[1:]]).det())
    assert volume == 360

    field = CyclotomicField(3)
    zeta = field.gen()
    count = 0
    for a in product([0, 1, 2], repeat=6):
        values = vector(field, [zeta**k for k in rows*vector(ZZ, a)])
        if sum(values) == 0 and values*rows == 0:
            assert (rows.transpose()*diagonal_matrix(values)*rows).det() != 0
            count += 1
    assert count == 80
    print("E7 simplex determinants 2, one minuscule orbit, tangent volume 360,"
          " exactly 80 Morse zeros among the 729 cubic torsion points.")


if __name__ == "__main__":
    check_e6_axes()
    check_e7_bounds()
