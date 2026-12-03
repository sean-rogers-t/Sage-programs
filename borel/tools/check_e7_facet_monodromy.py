"""E7 at infinity. Use PYTHONPATH=src sage -python."""
from sage.all import (
    GF,
    ZZ,
    CartanMatrix,
    PolynomialRing,
    matrix,
    vector,
    diagonal_matrix,
    prod,
    identity_matrix,
)
import argparse, json
from exceptional_inverse_witness import obtain, verify
from importlib.resources import files

p = 1000003
F = GF(p)
data = json.loads(files("sage_borel").joinpath("data/e6_geometry.json").read_text())
A = matrix(F, CartanMatrix(["E", 7]))
C = A[:6, :6]
W = matrix(F, data["weights_27"])
roots = matrix(F, data["roots"])


def point():
    """A simple fold of the angular map Df/f, split by the next root layer."""
    t = vector(F, [756590, 840776, 239875, 619870, 991189, 833108])

    def terms(key):
        return vector(F, [prod(a**e for a, e in zip(t, w)) for w in data[key]])

    values = terms("weights_27")
    f = sum(values)
    assert f == 390838
    h = W.transpose() * values / f
    K = W.transpose() * diagonal_matrix(values) * W / f - h.column() * h.row()
    v = vector(F, [1, 95070, 690337, 241977, 327882, 76356])
    assert K.rank() == 5 and not any(K * v)
    assert sum(a * (r - h * v) ** 3 for a, r in zip(values, W * v)) == 525881
    assert (roots * v).dot_product(terms("roots")) == 961794
    target = vector(F, [170839, 678706, 573590, 975496, 370167, 20032, 1])
    assert target[6] == 1 and (A * target)[:6] == h
    return target


def frames(node):
    """Represent an oriented facet by the change sending it to the standard one."""
    I = identity_matrix(F, 7)
    s = [I - I.column(i).column() * A.row(i).row() for i in range(7)]
    todo = [I]
    known = {}
    while todo:
        M = todo.pop()
        key = tuple(M.row(node))
        if key in known:
            continue
        known[key] = M
        todo.extend(M * r for r in s)
    return known


def projections(y):
    fs = frames(6)
    assert len(fs) == 56
    vals = []
    seen = set()
    for key, M in fs.items():
        if tuple(-M.row(6)) in seen:
            continue
        seen.add(key)
        d = M * y
        assert d[6]
        h = C.inverse() * (A * d)[:6] / (6 * d[6])
        assert all(roots * h)
        J = matrix(
            F,
            [
                [
                    sum(
                        k * w[j] * (vector(F, w) * h) ** (k - 1)
                        for w in data["weights_27"]
                    )
                    for j in range(6)
                ]
                for k in data["degrees"]
            ],
        )
        assert J.det()
        vals.append(h)
    assert len(vals) == 28
    return vals


def equations(h):
    R = PolynomialRing(F, 6, names=["x%d" % i for i in range(1, 7)])
    eq = []
    for rec in data["representations"]["minimal"]["coordinates"]:
        k = rec["degree"]
        poly = R({tuple(e): F(c) for e, c in rec["terms"]}) / F(rec["scale"])
        eq.append(R(poly) - R.gen(0) ** k * sum(a**k for a in W * h))
    x = R.gen(5)
    coef = eq[0].derivative(x)
    assert coef and coef.is_constant() and eq[0].degree(x) == 1
    sol = R(-(eq[0] - coef * x) / F(coef))
    S = PolynomialRing(F, 5, names=["x%d" % i for i in range(1, 6)])
    sub = S({tuple(e[:5]): c for e, c in sol.dict().items()})
    phi = R.hom(list(S.gens()) + [sub], S)
    assert not phi(eq[0])
    return S, [phi(v) for v in eq[1:]]


def simplex_and_lattices(y):
    # Rebuild E7 roots in simple-root coordinates. All matrices over ZZ here.
    B = matrix(ZZ, CartanMatrix(["E", 7]))
    todo = [tuple(identity_matrix(ZZ, 7).column(0))]
    known = set()
    while todo:
        a = todo.pop()
        if a in known:
            continue
        known.add(a)
        for i, b in enumerate(B * vector(a)):
            v = list(a)
            v[i] -= b
            todo.append(tuple(v))
    assert len(known) == 126
    simplex = matrix(ZZ, [a for a in known if a[1] == 2]).transpose()
    assert simplex.ncols() == 7 and abs(simplex.det()) == 2
    fs = frames(1)
    assert len(fs) == 576
    inv = matrix(F, simplex).inverse()
    assert all(all(inv * M * y) for M in fs.values())
    weights = lambda k: sorted(tuple((B * vector(a))[:6]) for a in known if a[6] == k)
    assert weights(1) == sorted(map(tuple, data["weights_27"]))
    assert weights(0) == sorted(map(tuple, data["roots"]))
    assert weights(-1) == sorted(tuple(-vector(w)) for w in weights(1))
    assert all(abs(a[6]) <= 1 for a in known)
    D = matrix(ZZ, [vector(v) - vector(weights(1)[0]) for v in weights(1)])
    assert D.row_module().index_in(B[:6, :6].row_module()) == 1
    print("576 simplex frames, E6 layers and difference lattice verified", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--regenerate", action="store_true", help="use $MS instead of stored witnesses"
    )
    args = parser.parse_args()
    y = point()
    simplex_and_lattices(y)
    for i, h in enumerate(projections(y)):
        S, eq = equations(h)
        record = obtain("e7-%02d" % i, S, eq, invert=True, regenerate=args.regenerate)
        f, bad, _ = verify(record, S, eq, invert=True)
        count = f.degree() - bad.degree()
        assert count == (834 if i == 0 else 840)
        print(
            "opposite pair",
            i,
            "verified simple points before central quotient",
            count,
            flush=True,
        )
