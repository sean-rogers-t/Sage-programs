"""Verify supplied finite point lists. No elimination or radical algorithm is trusted.

Each record is raw msolve parametrization data (univariate coefficients
in ascending order). The verifier checks parameter recovery, every input
equation, and invertibility of the Jacobian point by point using a gcd.
"""
from ast import literal_eval
from functools import lru_cache
import json
import os
from pathlib import Path
import subprocess
import tempfile

from sage.all import PolynomialRing

HERE = Path(__file__).resolve().parent
STORE = HERE / "exceptional_inverse_witnesses"


def obtain(label, ring, equations, invert=False, regenerate=False):
    if not regenerate:
        return json.loads((STORE / (label + ".json")).read_text())
    names = list(ring.variable_names())
    polynomials = list(map(str, equations))
    if invert:
        names.append("u")
        polynomials.append("x1*u-1")
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = Path(tmp) / "input.ms", Path(tmp) / "out.ms"
        src.write_text(
            ",".join(names)
            + "\n"
            + str(ring.characteristic())
            + "\n"
            + ",\n".join(polynomials)
            + "\n"
        )
        subprocess.run(
            [os.environ["MS"], "-f", str(src), "-o", str(dst), "-l", "2", "-t", "2"],
            check=True,
        )
        record = literal_eval(dst.read_text().strip().rstrip(":"))
        if os.environ.get("SAVE_INVERSE_WITNESSES") == "1":
            STORE.mkdir(exist_ok=True)
            (STORE / (label + ".json")).write_text(
                json.dumps(record, separators=(",", ":")) + "\n"
            )
        return record


def verify(record, ring, equations, invert=False):
    """Return eliminant, singular factor, parameter name. Count only verified points."""
    status, (prime, n, _, names, lin, (_, (el, den, nums))) = record
    assert status == 0 and prime == ring.characteristic()
    variables = list(ring.variable_names())
    expected = variables + (["u"] if invert else [])
    extra = n == len(expected) + 1
    assert sorted(names) == sorted(expected + (["A"] if extra else []))
    assert len(names) == n and len(nums) == n - 1
    R = PolynomialRing(ring.base_ring(), "t")
    f = R(el[1]).monic()
    assert f.degree() > 0 and f.is_squarefree()
    inv = R(den[1]).inverse_mod(f)
    points = dict(zip(names[:-1], [(-R(v[0][1]) * inv) % f for v in nums]))
    points[names[-1]] = R.gen()
    if extra:
        assert names[-1] == "A" and len(lin) == n and lin[-1] % prime
        assert sum(c * points[v] for c, v in zip(lin, names)) % f == 0
    if invert:
        assert (points["x1"] * points["u"]) % f == 1
    # Thus the parameter is recovered from a point, even when it uses u=1/x1.
    xs = [points[v] for v in variables]

    @lru_cache(None)
    def mon(e):
        if not any(e):
            return R.one()
        i = next(j for j, a in enumerate(e) if a)
        return (xs[i] * mon(e[:i] + (e[i] - 1,) + e[i + 1 :])) % f

    def ev(poly):
        return sum((c * mon(tuple(e)) for e, c in poly.dict().items()), R.zero())

    assert len(equations) == len(xs) and all(not ev(v) for v in equations)
    jac = [[ev(v.derivative(x)) for x in ring.gens()] for v in equations]

    @lru_cache(None)
    def det(cols):
        if not cols:
            return R.one()
        return (
            sum(
                (-1) ** i * jac[len(xs) - len(cols)][j] * det(cols[:i] + cols[i + 1 :])
                for i, j in enumerate(cols)
            )
            % f
        )

    singular = f.gcd(det(tuple(range(len(xs)))))
    mon.cache_clear()
    det.cache_clear()
    return f, singular, names[-1]
