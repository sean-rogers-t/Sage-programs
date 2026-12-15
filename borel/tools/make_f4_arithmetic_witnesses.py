"""Regenerate the two F4 witnesses using Sage. The separate NumPy checker
verifies the resulting points directly and needs no elimination software.
"""

from pathlib import Path
import json

from sage.all import GF, PolynomialRing, matrix, prod, vector

P = 32003
DEGREE = 384
OUT = Path(__file__).with_name("f4_arithmetic_witnesses.json")


def witness(h):
    field = GF(P)
    ring = PolynomialRing(field, "z1,z2,z3,z4,u,v", order="degrevlex")
    z = ring.gens()[:4]
    u, v = ring.gens()[4:]
    D, F = prod(z), prod(1 + t for t in z)
    # u^2 = prod z. Differentiate sum x_i + sum x_i*x_j + F/u,
    # where x_i = z_i + 1/z_i. Clear each row by the unit 2*u*D.
    eq = [u * u - D, v * u * D - 1]
    for i, t in enumerate(z):
        other = z[:i] + z[i + 1 :]
        weighted = sum((q * q + 1) * prod(s for s in other if s != q) for q in other)
        eq.append(
            2 * u * (t * t - 1) * (prod(other) + weighted)
            + D * (2 * t * F.derivative(t) - F)
            - 36 * h[i] * u * D
        )
    gb = ring.ideal(eq).groebner_basis(algorithm="libsingular:slimgb")
    basis = list(ring.ideal(gb).normal_basis())
    assert len(basis) == DEGREE
    pos = {tuple(m.exponents()[0]): i for i, m in enumerate(basis)}

    def vec(g):
        w = vector(field, DEGREE)
        for e, c in g.reduce(gb).dict().items():
            w[pos[tuple(e)]] = c
        return w

    ell = u + 2 * z[0] + 3 * z[1]
    M = matrix(field, [vec(ell * m) for m in basis])
    # Row j lists coordinates of ell^j in the standard monomial basis.
    w = vec(ring.one())
    rows = []
    for _ in range(DEGREE):
        rows.append(w)
        w = w * M
    Kinv = matrix(field, rows).inverse()
    f = PolynomialRing(field, "q")(list(-w * Kinv) + [1])
    assert f == M.charpoly("q") and f.is_squarefree()
    print(h, sorted(a.degree() for a, _ in f.factor()), flush=True)
    coords = {str(g): list(map(int, vec(g) * Kinv)) for g in (*z, u)}
    return dict(target=h, modulus=list(map(int, f.list())), **coords)


if __name__ == "__main__":
    rows = [witness([1, 2, 3, j]) for j in (5, 8)]
    OUT.write_text(json.dumps(dict(prime=P, witnesses=rows)) + "\n", encoding="ascii")
