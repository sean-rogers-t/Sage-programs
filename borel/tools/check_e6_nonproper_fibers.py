"""Two exact specialized E6 quotient fibers on one nonproper hyperplane.

Run from borel with PYTHONPATH=src sage -python tools/check_e6_nonproper_fibers.py.
MSOLVE_BINARY optionally selects the existing msolve leading-monomial runner.
"""
import json
import os
import sys
from importlib.resources import files
from pathlib import Path
from sage.all import GF, PolynomialRing, prod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from exceptional_degree_fibers import msolve_leading
from sage_borel import e6_adjoint_quotient


def run(prime, h):
    F = GF(prime)
    h = tuple(F(x) for x in h)
    q = e6_adjoint_quotient(representation="adjoint")
    data = json.loads(files("sage_borel").joinpath("data/e6_geometry.json").read_text())
    pair = lambda w: sum(c*x for c, x in zip(w, h))
    assert sum(pair(w) == 0 for w in data["weights_27"]) == 1
    assert all(pair(w) != 0 for w in data["roots"])
    target = [sum(pair(w)**d for w in data["weights_27"])/(12 if d == 2 else 1)
              for d in q.degrees]
    R = PolynomialRing(F, names=["x%d" % i for i in range(1, 7)])
    eq = [R({tuple(e):F(c) for e,c in p.dict().items()}) - z
          for p,z in zip(q.character_polynomials, target)]
    i = 3
    x = R.gen(i)
    coef = eq[0].derivative(x)
    assert coef and coef.is_constant() and eq[0].degree(x) == 1
    sol = -(eq[0] - coef*x)/F(coef)
    S = PolynomialRing(F, names=["x%d" % j for j in range(1, 6)])
    sub = S({tuple(e[:i])+tuple(e[i+1:]): c for e,c in sol.dict().items()})
    images = list(S.gens())
    images.insert(i, sub)
    phi = R.hom(images, S)
    assert phi(eq[0]) == 0
    eq = [phi(f) for f in eq[1:]]
    binary = os.environ.get("MSOLVE_BINARY")
    if binary:
        initial, _, _ = msolve_leading(S, eq, prime, binary)
        I = S.ideal([prod(v**n for v,n in zip(S.gens(),e)) for e in initial])
    else:
        I = S.ideal(eq)
    assert I.dimension() == 0
    length = I.vector_space_dimension()
    print(prime, tuple(map(int,h)), "quotient length:", length, flush=True)
    assert length == 2694


if __name__ == "__main__":
    run(32003, (0,131,733,2071,367,1093))
    run(65521, (0,283,1301,691,2131,739))

