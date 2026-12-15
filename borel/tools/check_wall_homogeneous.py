"""Exact homogeneous edge tests used in WALL_SHIFTED_RAYS.md.

All modular witnesses are reproducibly generated. A failed search
would abort, never count as evidence of a generic property.
"""
from math import prod
import random
import warnings

import sympy as S

from check_wall_geometry import diagram, orbit, refl, dot

P = 1000003
assert S.isprime(P)


def det(H):
    """Compute a determinant by fraction-free integer operations."""
    return int(S.Matrix(H).det(method="domain-ge")) % P


def rootset(A):
    n = len(A)
    return set().union(*(set(orbit(tuple(int(i == j) for j in range(n)), A))
                         for i in range(n)))


def raw(B, z):
    n = len(z)
    vv = [[a*pow(dot(b, z), -1, P) % P for a in b] for b in B]
    g = [-sum(v[i] for v in vv) % P for i in range(n)]
    C = [[(g[i]*g[j]+sum(v[i]*v[j] for v in vv)) % P
          for j in range(n)] for i in range(n)]
    return g, C


def plus(H, K, j):
    return [[(u+j*v) % P for u, v in zip(x, y)] for x, y in zip(H, K)]


def poly(H, K):
    n = len(H)
    # Interpolate by forward differences over the prime field.
    z = S.Symbol('z')
    values = [det(plus(H, K, j)) for j in range(n+1)]
    f = S.Poly(0, z, modulus=P)
    term = S.Poly(1, z, modulus=P)
    for j in range(n+1):
        f += term*values[0]
        term *= S.Poly(z-j, z, modulus=P)*pow(j+1, -1, P)
        values = [(b-a) % P for a, b in zip(values, values[1:])]
    assert int(f.eval(n+1)) % P == det(plus(H, K, n+1))
    return f.set_modulus(P)


def vector(q):
    return [int(x.p)*pow(int(x.q), -1, P) % P for x in q]


def inv_times(H, v):
    return vector(S.Matrix(H).inv()*S.Matrix(v))


def third(B, z, u):
    vv = [dot(b, u)*pow(dot(b, z), -1, P) % P for b in B]
    a = -sum(vv)
    return (a**3+3*a*sum(q*q for q in vv)-2*sum(q**3 for q in vv)) % P


def fold(B, C, z, H, K, h):
    cols = S.Matrix(plus(H, K, h)).adjugate().T.tolist()
    # Use an actual nonzero adjugate column modulo P.
    u = next([int(a) % P for a in v] for v in cols if any(int(a) % P for a in v))
    assert all(dot(row, u) % P == 0 for row in plus(H, K, h))
    return (third(B, z, u)+h*third(C, z, u)) % P != 0


def square(A, i, B, C, z):
    j = 3-i  # zero-based middle pair
    D = [refl(b, A, j) for b in C]
    E = [refl(b, A, i) for b in D]

    def coeff(R):
        a = pow(prod(dot(b, z) for b in R), -1, P)
        return det(raw(R, z)[1])*pow(a, len(A), P) % P

    vals = list(map(coeff, (B, C, D, E)))
    return min(vals) > 0 and (vals[0]*vals[3]-vals[1]*vals[2]) % P != 0


def run(t, i):
    A = diagram(t)
    n = len(A)
    R = rootset(A)
    assert len(R) == dict(E6=72, E7=126, E8=240, F4=48)[t]
    B = sorted(b for b in R if b[i] > 0)
    C = [refl(b, A, i) for b in B]
    v = vector(S.Matrix(A).inv()[:, i])
    w = [x-int(i == j) for j, x in enumerate(v)]
    rng = random.Random(44)
    need = {"cycle", "fix", "swap", "odd", "even", "jets", "fold"}
    if t == "F4" and i in (1, 2):
        need.add("square")
    proof = {}
    for k in range(400):
        z = [rng.randrange(1, P) for _ in A]
        if any(dot(b, z) % P == 0 for b in R):
            continue
        g, H = raw(B, z)
        h, K = raw(C, z)
        if not det(H) or not det(K):
            continue
        p = poly(H, K)
        if not int(p.discriminant()) % P:
            continue
        factors = p.factor_list()[1]
        assert all(m == 1 for _, m in factors)
        ds = sorted(f.degree() for f, _ in factors)
        assert sum(ds) == n
        sign = "odd" if (n-len(ds)) % 2 else "even"
        assert pow(int(p.discriminant()), (P-1)//2, P) == (
            P-1 if sign == "odd" else 1)
        proof.setdefault(sign, k)
        if ds == [n]:
            proof.setdefault("cycle", k)
        if ds == [1, n-1]:
            proof.setdefault("fix", k)
        if [d for d in ds if d % 2 == 0] == [2]:
            proof.setdefault("swap", k)
        if "fold" not in proof:
            for f, _ in factors:
                if f.degree() == 1:
                    a, b = map(int, f.all_coeffs())
                    if fold(B, C, z, H, K, -b*pow(a, -1, P) % P):
                        proof["fold"] = k
                        break
        if "jets" not in proof:
            diff = [a-b for a, b in zip(inv_times(H, v), inv_times(K, w))]

            def indep(x, y):
                return any((a*d-b*c) % P for a, b in zip(x, y) for c, d in zip(x, y))

            if indep(g, h) and indep(diff, z):
                proof["jets"] = k
        if "square" in need and "square" not in proof and square(A, i, B, C, z):
            proof["square"] = k
        if need <= proof.keys():
            print(t, i+1, proof, flush=True)
            return
    raise AssertionError((t, i, need-proof.keys()))


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    for t in ("E6", "E7", "E8", "F4"):
        for i in range(len(diagram(t))):
            run(t, i)

