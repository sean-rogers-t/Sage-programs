"""Independent E6 sign degree checks. Run with Python, NumPy and SymPy.

Weights come from a planar specialization of the Weyl alternant or from
Weyl orbits. The only numerical operations are exact integer operations.
See E6_ALL_SIGN_DEGREE_REVIEW.md for the deduction from the ranks.
"""
from collections import Counter
from itertools import permutations
from math import comb, prod

import numpy as np
import sympy as sp


CARTAN = 2 * np.eye(6, dtype=np.int64)
for i, j in ((1, 3), (3, 4), (4, 5), (5, 6), (2, 4)):
    CARTAN[i - 1, j - 1] = CARTAN[j - 1, i - 1] = -1
DUAL = np.array(3 * sp.Matrix(CARTAN).inv(), dtype=np.int64)
ID = np.eye(6, dtype=np.int64)
assert np.array_equal(CARTAN @ DUAL, 3 * ID)
REFLECTIONS = [ID - np.outer(root, e) for root, e in zip(CARTAN, ID)]
RHO = np.ones(6, dtype=np.int64)
ZERO = (0,) * 6
DEGREES = (2, 5, 6, 8, 9, 12)


def orbit(v):
    seen = {tuple(v)}
    queue = [v]
    for w in queue:
        for reflection in REFLECTIONS:
            z = reflection @ w
            if tuple(z) not in seen:
                seen.add(tuple(z))
                queue.append(z)
    return Counter(seen)


MINUSCULE = orbit(ID[0])
ROOTS = orbit(ID[1])
ADJOINT = ROOTS + Counter({ZERO: 6})
assert len(MINUSCULE) == 27 and len(ROOTS) == 72
POSITIVE = [DUAL @ v // 3 for v in ROOTS if min(DUAL @ v) >= 0]
D4 = [v for v in POSITIVE if v[0] == v[5] == 0]
assert len(POSITIVE) == 36 and len(D4) == 12
assert all(not np.any((DUAL @ v) % 3) for v in ROOTS)


def project(v):
    return (int(DUAL[0] @ v), int(DUAL[5] @ v))


def check_poles():
    A, B, C, r = sp.symbols("A B C r")
    letters = (A, B, C)
    s, t, p = A+B+C, A*B+A*C+B*C, A*B*C

    def lift(weights, degree):
        f, h = 0, 0
        for w, m in weights.items():
            a, b = project(w)
            exponents = (degree+a, degree+b-a, degree-b)
            assert all(i >= 0 and i % 3 == 0 for i in exponents)
            term = m * prod(x**(i//3) for x, i in zip(letters, exponents))
            f += term
            h += int(w[1])**2 * term
        return f, h

    f, h = lift(MINUSCULE, 2)
    dual, hd = lift(Counter({tuple(-i for i in v): 1 for v in MINUSCULE}), 4)
    adj, ha = lift(ADJOINT, 3)
    g = sp.expand(f*dual - p*adj - p**2)
    k = sp.expand(f*hd + h*dual - p*ha)
    assert sp.expand(f-s**2-6*t) == sp.expand(h-4*t) == 0
    assert sp.expand(ha-12*p-4*s*t) == 0
    assert sp.expand(g-(s**2+6*t)*(t**2+6*s*p)+8*s*t*p+7*p**2) == 0
    assert sp.expand(k-4*(t**3+p*s**3+11*p*s*t-3*p**2)) == 0

    def diff(u, x):
        return sp.expand(x*u.diff(x) - C*u.diff(C))

    Q = 2*A**2 + A + 2
    edge = {B: 1, C: 0}

    def red(u):
        return sp.rem(u.subs(edge), Q, A, domain=sp.QQ)

    sets = []
    for f0, moment, quad, derivative in (
        (f, h, 4*r**2-7*r+4, -7200*A-2880),
        (g, k, 34*r**2-67*r+34, (6907275*A+23583150)/16),
    ):
        U, V = diff(f0, A), diff(f0, B)
        J = sp.expand(diff(U, A)*diff(V, B)-diff(V, A)**2)
        if f0 == g:
            assert sp.expand(J.subs(edge)-144*A**5*Q) == 0
            assert sp.expand(U.subs(edge)-2*A**2*(2*A**2+12*A+1)) == 0
            assert sp.expand(V.subs(edge)-2*A**2*(A**2+12*A+2)) == 0
        assert red(J) == 0 and red(J.diff(A)) != 0 and red(moment) != 0
        det = J.diff(A)*(U*V.diff(C)-V*U.diff(C))-J.diff(C)*(U*V.diff(A)-V*U.diff(A))
        assert red(det-derivative) == 0
        assert sp.discriminant(quad, r) < 0
        assert red(U) != 0
        assert red(sp.cancel(quad.subs(r, V/U)*U**2)) == 0
        slopes = set()
        for point in permutations((A, sp.Integer(1), sp.Integer(0))):
            sub = dict(zip(letters, point))
            u, v = U.xreplace(sub), V.xreplace(sub)
            slope = red(v * sp.invert(red(u), Q, A))
            assert slope.coeff(A) != 0
            slopes.add(slope)
        assert len(slopes) == 6
        sets.append(slopes)
    assert sets[0].isdisjoint(sets[1])
    print("Orbit moments and pole identities passed, 6 + 6 distinct slopes")


def representatives():
    seen = {tuple(RHO)}
    queue = [(ID, 1)]
    for w, sign in queue:
        for reflection in REFLECTIONS:
            v = w @ reflection
            z = tuple(v @ RHO)
            if min(z[1:5]) > 0 and z not in seen:
                seen.add(z)
                queue.append((v, -sign))
    assert len(queue) == 270
    return queue


REPS = representatives()
X, Y = sp.symbols("x y")


def alternant(nu):
    values = Counter()
    for w, sign in REPS:
        z = w @ nu
        a, b = project(nu-z)
        assert min(a, b) >= 0 and a % 3 == b % 3 == 0
        values[a//3, b//3] += sign * prod(int(r @ z) for r in D4)
    return sp.Poly.from_dict(dict(values), (X, Y), domain=sp.ZZ)


DEN = alternant(RHO)


def plane_character(labels):
    h = alternant(RHO + labels).exquo(DEN)
    coeff = {k: int(v) for k, v in h.terms()}
    a, b = project(labels)
    if not any(labels[1:]):
        coeff = {(i-j, j): v for (i, j), v in coeff.items()}
        a -= b
    assert min(min(k) for k in coeff) >= 0 and min(coeff.values()) > 0
    assert sum(coeff.values()) * prod(int(r @ RHO) for r in POSITIVE) == prod(
        int(r @ (RHO+labels)) for r in POSITIVE
    )
    return coeff, a, b


def implicit(J, polys, p, N):
    """Evaluate polynomials on J(t,y(t))=0 by a triangular recurrence."""
    assert J.get((0, 0), 0) % p == 0
    iv = pow(int(J[0, 1]), -1, p)
    y = np.zeros((max(j for f in (J, *polys) for _, j in f)+1, N), dtype=np.int64)
    y[0, 0] = 1
    for n in range(1, N):
        y[2:, n] = y[1:-1, 1:n] @ y[1, n-1:0:-1] % p
        # The y^1 entry of this column is still zero.
        total = sum(int(y[j, n-i])*int(c) for (i, j), c in J.items() if i <= n)
        y[1, n] = -iv * total % p

    def evaluate(poly):
        out = np.zeros(N, dtype=np.int64)
        for (i, j), c in poly.items():
            if i < N:
                out[i:] += (int(c) % p) * y[j, :N-i]
        return out % p

    assert not np.any(evaluate(J))
    return list(map(evaluate, polys))


def powers(v, n, p):
    unit = np.zeros_like(v)
    unit[0] = 1
    out = [unit]
    for _ in range(n):
        out.append(np.convolve(out[-1], v)[:len(v)] % p)
    return out


def rank(columns, p):
    """Find the rank over F_p with the input columns as rows."""
    arr = np.stack(columns).copy()
    r = 0
    for i in range(arr.shape[1]):
        nz = np.flatnonzero(arr[r:, i])
        if not len(nz):
            continue
        j = r + nz[0]
        arr[[r, j]] = arr[[j, r]]
        arr[r, i:] = arr[r, i:] * pow(int(arr[r, i]), -1, p) % p
        arr[r+1:, i:] = (arr[r+1:, i:]-arr[r+1:, i:i+1]*arr[r, i:]) % p
        r += 1
        if r == len(columns):
            break
    return r


def plane_test(labels, d, N, primes, defect=0):
    m, a, b = plane_character(labels)
    U, V, J = Counter(), Counter(), Counter()
    for (i, j), n in m.items():
        r, s = a-3*i, b-3*j
        U[i, j], V[i, j] = n*r, n*s
        for (k, l), v in m.items():
            w, z = a-3*k, b-3*l
            J[i+k, j+l] += n*v*(r*r*z*z-r*s*w*z)
    assert J[0, 0] == 0 and J[0, 1] * J[1, 0] != 0
    assert (a+b) % 3 == 0
    h = (a+b)//3
    for p in primes:
        u, v, y = implicit(J, (U, V, {(0, 1): 1}), p, N)
        assert y[1] and (a != b or y[1] == p-1)
        # Z = x^h (y(x)/(x y'(0)))^(b/3), rescaled by a constant.
        Z = np.zeros(N, dtype=np.int64)
        Z[h] = 1
        beta = b * pow(3, -1, p) % p
        for i in range(1, N-h):
            val = sum(((beta+1)*j-i)*int(y[j+1])*int(Z[h+i-j]) for j in range(1, i+1))
            Z[h+i] = val * pow(i*int(y[1]), -1, p) % p
        up, vp, zp = [powers(w, d, p) for w in (u, v, Z)]
        cols = []
        for i in range(d+1):
            for j in range(d+1-i):
                uv = np.convolve(up[i], vp[j])[:N] % p
                cols.append(np.convolve(uv, zp[d-i-j])[:N] % p)
        r = rank(cols, p)
        assert r == comb(d+2, 2) - defect
        print("Plane", labels, sum(m.values()), p, d, N, f"{r}/{len(cols)}")


def translate(poly, origin, p):
    """Substitute origin + y for the second variable."""
    out = Counter()
    for (i, j), c in poly.items():
        for k in range(j+1):
            out[i, k] += int(c) * comb(j, k) * pow(origin, j-k, p)
    return {k: v % p for k, v in out.items() if v % p}


def hessian_det(hess, p):
    # Encode t^i y^j by the degree i + width*j. Even after six
    # products the t-degree cannot carry into the next y-degree.
    width = 1 + 6*max(i for i, j in hess)
    size = 1 + max(i + width*j for i, j in hess)
    arr = np.zeros((6, 6, size), dtype=np.int64)
    for (i, j), mat in hess.items():
        arr[:, :, i+width*j] = mat % p
    minors = {0: np.array([1], dtype=np.int64)}
    for row in range(6):
        next_minors = {}
        for cols, val in minors.items():
            for j in range(6):
                if cols >> j & 1:
                    continue
                key = cols | (1 << j)
                term = np.convolve(val, arr[row, j])
                if (cols >> j).bit_count() % 2:
                    term = -term
                next_minors[key] = (next_minors.get(key, 0) + term) % p
        minors = next_minors
    return {(k % width, k//width): int(a) for k, a in enumerate(minors[63]) if a}


def perturb(small, p, N):
    # Multiply the source by the cocharacter r evaluated at 1+t.
    # (t,y) is (x,y) for the adjoint or (C,A) with B=1 for the 27.
    weights = MINUSCULE if small else ADJOINT
    r = np.array([0, 1, 2, 3, 4, 0], dtype=np.int64)
    offset = -min(int(r @ w) for w in weights)
    grad = [Counter() for _ in range(6)]
    hess = {}
    for w, m in weights.items():
        a, b = project(w)
        i, j = (2-b, 2+a) if small else (3-a, 3-b)
        assert min(i, j) >= 0 and i % 3 == j % 3 == 0
        i, j = i//3, j//3
        k = offset + int(r @ w)
        assert 0 <= k <= 12
        for l in range(k+1):
            n = m * comb(k, l)
            hess[i+l, j] = hess.get((i+l, j), 0) + n * np.outer(w, w)
            for index in range(6):
                grad[index][i+l, j] += n * int(w[index])
    J = hessian_det(hess, p)
    origin = next(a for a in range(1, p) if (2*a*a+a+2) % p == 0) if small else 0
    # Common denominator of the scaled gradient, cubed for the 27.
    m, e = (3*offset, 2) if small else (offset, 1)
    denom = {(l+e, e): comb(m, l) for l in range(m+1)}
    polys = [translate(f, origin, p) for f in (J, *grad, denom)]
    data = implicit(polys[0], polys[1:], p, N)
    assert data[-1][2] != 0 and not any(data[-1][:2])
    return data, origin, polys[0][0, 1]


def ambient_test(small, p, N=420, d=23):
    M = np.array(list(MINUSCULE), dtype=np.int64) @ DUAL
    z = M @ np.array([7, 19, 1, 3, 17, 4]) % p
    jac = sp.Matrix([
        [k*sum(int(a)*pow(int(x), k-1, p) for a, x in zip(col, z)) for col in M.T]
        for k in DEGREES
    ])
    assert jac.det() % p != 0
    data, origin, derivative = perturb(small, p, N)
    inv = {k: 0 for k in DEGREES}
    for v in M @ np.stack(data[:-1]) % p:
        vp = powers(v, max(DEGREES), p)
        for k in DEGREES:
            inv[k] += vp[k]
    vals = [(0, powers(data[-1], 0, p)[0])]
    for k, v in inv.items():
        vals += [(n+k*i, np.convolve(q, vv)[:N] % p)
                 for i, vv in enumerate(powers(v % p, d//k, p)) if i
                 for n, q in vals if n+k*i <= d]
    assert len(vals) == 162
    group = 3 if small else 1
    zp = powers(data[-1], d//group, p)
    sizes = []
    for residue in range(group):
        top = d-((d-residue) % group)
        cols = [np.convolve(v, zp[(top-n)//group])[:N] % p
                for n, v in vals if n % group == residue]
        assert rank(cols, p) == len(cols)
        sizes.append(len(cols))
    print("Ambient", 27 if small else 78, p, "origin", origin, "derivative", derivative,
          "ranks", sizes, f"{sum(sizes)}/162")


if __name__ == "__main__":
    assert all(sp.isprime(p) for p in (1009, 1013, 1031))
    check_poles()
    vertices = [
        (0, 2, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0), (3, 0, 0, 0, 0, 0),
        (0, 0, 1, 0, 0, 0), (0, 1, 0, 1, 0, 0), (0, 3, 0, 0, 0, 0),
        (1, 1, 0, 0, 0, 1), (0, 0, 1, 0, 1, 0),
    ]
    for labels in vertices[:3]:
        plane_test(labels, 12, 180, (1013, 1031))
    plane_test((0, 1, 0, 0, 0, 0), 12, 180, (1013, 1031), defect=1)
    for labels in vertices:
        plane_test(labels, 23, 420, (1009, 1013))
    for p in (1009, 1013):
        ambient_test(False, p)
        ambient_test(True, p)
    print("PASS E6 degree review")
