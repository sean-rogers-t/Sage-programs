"""Exact occupancy witnesses and boundary checks for proper F4 Levis."""
import json
from pathlib import Path

import sympy as sp

from audit_f4_adjoint_fibers import root_check


def polynomial(row):
    xs = sp.symbols("x:"+str(len(row["nodes"])))
    torus = sp.symbols("z:"+str(len(row["central_cocharacters"])))
    phi = sum(term["coefficient"] * sp.prod(v**k for v, k in zip(xs, term["exponent"]))
              * sp.prod(v**k for v, k in zip(torus, term["charge"])) for term in row["terms"])
    return xs, torus, phi


def log_hessian(f, torus):
    return sp.Matrix([[u*sp.diff(v*sp.diff(f, v), u) for v in torus] for u in torus])


def singletons(row):
    (x,), torus, f = polynomial(row)
    at = dict.fromkeys(torus, 1)
    hh = sp.diff(f, x, 2)
    linear = sp.diff(f, x).subs(x, 0)
    q = -linear.subs(at)/hh.subs(at)
    at[x] = q
    assert sp.diff(f, x).subs(at) == 0
    mixed = sp.Matrix([t*sp.diff(f, t, x) for t in torus]).subs(at)
    schur = log_hessian(f, torus).subs(at)-mixed*mixed.T/hh.subs(at)
    numerator = lambda expr: sp.cancel(expr).as_numer_denom()[0]
    assert sp.gcd(numerator(hh), numerator(linear)) == 1
    return q, schur.det()


def middle_pair(row):
    (x, y), (u, v), f = polynomial(row)
    a = u*v**2
    expression = a + 1/a + u + 1/u - 1
    assert sp.cancel(sp.diff(f, x)-expression) == 0
    assert sp.diff(f, y, 2) == 2
    assert sp.diff(f, x, y) == 0


def mixed_pairs():
    a, b, y = sp.symbols("a b y")
    linear = a*y*y+b*y+a*(b*b-3)
    residual = -linear**2/4+(b*b-1)*y*y+a*b*y+a*a-b*b
    at = {a: 2, b: 2, y: sp.Rational(1, 2)}
    assert residual.diff(y).subs(at) == 0
    assert (residual.diff(y, 2).subs(at), residual.diff(a).subs(at),
            residual.diff(b).subs(at)) == (-9, sp.Rational(45,16), -sp.Rational(135,8))


def mixed_triples(rows):
    for nodes in ((1, 2, 4), (1, 3, 4)):
        xs, (t,), f = polynomial(rows[nodes])
        if nodes == (1, 2, 4):
            a, b, x = xs
            graph = {a: -(f.diff(b)-a), b: -(f.diff(a)-b)}
            residual = f.subs(graph, simultaneous=True)
            target_x = sp.Rational(1, 2)
        else:
            x, a, b = xs
            hh = sp.hessian(f, (a,b))
            linear = sp.Matrix([f.diff(k).subs({a: 0, b: 0}) for k in (a,b)])
            residual = f.subs({a:0, b:0}) - (linear.T*hh.adjugate()*linear)[0]/(2*hh.det())
            target_x = -sp.Rational(7, 4)
            assert hh.det().subs({t: 1, x: target_x}) == sp.Rational(5,4)
        assert sp.cancel((t*residual.diff(t)).subs(t, 1)) == 0
        at = {t: 1, x: target_x}
        assert residual.diff(x).subs(at) == 0
        assert residual.diff(x, 2).subs(at) != 0
        assert (t*sp.diff(t*residual.diff(t),t)).subs(at) != 0


def main():
    source = Path(__file__).resolve().parents[1] / "f4-adjoint-fibers-verification.json"
    rows = {tuple(row["nodes"]): row for row in json.loads(source.read_text())["characters"]}
    assert len(rows) == 15
    for row in rows.values():
        root_check(row)
    assert singletons(rows[(1,)]) == (-7,-157464)
    assert singletons(rows[(3,)]) == (-sp.Rational(4,7),sp.Rational(78732000,117649))
    for nodes in ((2,), (4,)):
        assert singletons(rows[nodes])[1] != 0
    middle_pair(rows[(2,3)])
    for nodes, scalar in (((1,2,3), 1), ((2,3,4), -1)):
        xs, torus, f = polynomial(rows[nodes])
        assert f.diff(xs[1]) == scalar
    mixed_pairs()
    mixed_triples(rows)
    print("All 15 full characters verified, four singletons, three mixed pairs, two mixed triples, "
          "the B2 multiplier and the two unit derivative exclusions.")


if __name__ == "__main__":
    main()
