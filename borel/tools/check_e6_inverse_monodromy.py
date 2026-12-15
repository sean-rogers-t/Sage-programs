"""Ordered E6 Frobenius certificates. Run with PYTHONPATH=src sage -python."""
import argparse
from exceptional_inverse_witness import obtain, verify
import json
from importlib.resources import files

from sage.all import (
    GF,
    PolynomialRing,
    matrix,
    vector,
    prod,
    CartanMatrix,
    diagonal_matrix,
)
from sage_borel import e6_adjoint_quotient


def fold_target(F, data):
    t = vector(F, [6189, 25333, 19220, 14454, 7863, 84])
    roots = data["roots"]
    V = matrix(F, roots)
    vals = vector(F, [prod(a**e for a, e in zip(t, w)) for w in roots])
    H = V.transpose() * diagonal_matrix(vals) * V
    v = vector(F, [1, 5594, 11063, 21915, 31355, 8014])
    assert H.rank() == 5 and not any(H * v)
    assert sum(a * b**3 for a, b in zip(vals, V * v)) == 31785
    return tuple(
        (24 * matrix(F, CartanMatrix(["E", 6]))).inverse() * V.transpose() * vals
    )


def equations(p, seed):
    F = GF(p)
    data = json.loads(files("sage_borel").joinpath("data/e6_geometry.json").read_text())
    if seed == 0:
        h = fold_target(F, data)
        assert tuple(map(int, h)) == (10041, 27794, 14904, 15211, 23892, 23516)
    else:
        h = tuple(
            map(
                F,
                {
                    1: [4402, 18651, 27768, 26288, 25027, 2067],
                    3: [7797, 19419, 17833, 4273, 12122, 30013],
                }[seed],
            )
        )
    pair = lambda w: sum(c * x for c, x in zip(w, h))
    assert all(pair(w) for w in data["roots"] + data["weights_27"])
    q = e6_adjoint_quotient(representation="adjoint")
    assert matrix(
        F,
        [
            [
                sum(d * w[j] * pair(w) ** (d - 1) for w in data["weights_27"])
                for j in range(6)
            ]
            for d in q.degrees
        ],
    ).det()
    target = [
        sum(pair(w) ** d for w in data["weights_27"]) / (12 if d == 2 else 1)
        for d in q.degrees
    ]
    R = PolynomialRing(F, names=["x%d" % i for i in range(1, 7)])
    eq = [
        R({tuple(e): F(c) for e, c in f.dict().items()}) - z
        for f, z in zip(q.character_polynomials, target)
    ]
    x = R.gen(3)
    coef = eq[0].derivative(x)
    assert coef and coef.is_constant() and eq[0].degree(x) == 1
    sol = -(eq[0] - coef * x) / F(coef)
    S = PolynomialRing(F, names=["x%d" % j for j in range(1, 6)])
    images = list(S.gens())
    images.insert(3, S({tuple(e[:3]) + tuple(e[4:]): c for e, c in sol.dict().items()}))
    phi = R.hom(images, S)
    assert not phi(eq[0])
    print(p, seed, h, flush=True)
    return S, [phi(f) for f in eq[1:]]


def solve(seed, regenerate):
    S, eq = equations(32003, seed)
    record = obtain("e6-%d" % seed, S, eq, regenerate=regenerate)
    f, bad, name = verify(record, S, eq)
    assert f[0] and name in ("x1", "x3", "x4", "x5")
    # This fundamental character has primitive central weight modulo three.
    g = f.parent()(f.list()[::3])
    assert f == g(f.parent().gen() ** 3)
    if seed == 0:
        assert (f.degree(), bad.degree()) == (2751, 3)
        print(
            "2748 simple quotient points plus the three lifts of the independent fold"
        )
        return
    assert f.degree() == 2754 and bad.degree() == 0
    cycles = sorted(int(v.degree()) for v, e in g.factor() for _ in range(e))
    assert cycles == {1: [402, 516], 3: [14, 313, 591]}[seed]
    print("verified", cycles, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--regenerate", action="store_true", help="use $MS instead of stored witnesses"
    )
    args = parser.parse_args()
    for seed in (1, 3, 0):
        solve(seed, args.regenerate)
