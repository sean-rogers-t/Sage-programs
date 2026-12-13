"""Exact finite inputs for WALL_DET_END_RAYS.md (Python 3 with SymPy).

The two finite character identities are verified by comparing all weights.
Also compute both edge eigenvalue tests from those weights without using
the branching formulas for the one-parameter subgroups in the note.
The optional --ambient check uses Freudenthal on the ambient module
through grade two, independently of the Levi character formula.
"""
from collections import Counter
import itertools
import sys

import sympy as sp


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matvec(A, v):
    return tuple(dot(row, v) for row in A)


def orbit(C, start):
    out = {start}
    todo = [start]
    while todo:
        a = todo.pop()
        for k, q in enumerate(a):
            if q:
                b = tuple(x-q*y for x, y in zip(a, C[k]))
                if b not in out:
                    out.add(b)
                    todo.append(b)
    return out


def inverses(C):
    A = sp.Matrix(C)
    d = int(A.det())
    return d, [tuple(map(int, row)) for row in (d*A.inv()).tolist()]


def positive(C):
    _, inv = inverses(C)
    roots = set().union(*(orbit(C, row) for row in C))
    return [a for a in roots if min(matvec(inv, a)) >= 0]


def freudenthal(C, highest, allowed):
    """Generate weights by root lowering. Keep any downward order ideal of deficits."""
    r = len(C)
    d, inv = inverses(C)
    roots = [(a, tuple(x//d for x in matvec(inv, a))) for a in positive(C)]
    target = tuple(x+1 for x in highest)
    norm = dot(target, matvec(inv, target))
    out = {highest: 1}
    layer = {highest: (0,)*r}
    while layer:
        candidates = {}
        for v, z in layer.items():
            for i in range(r):
                delta = tuple(x+(j == i) for j, x in enumerate(z))
                if allowed(delta):
                    candidates[tuple(x-y for x, y in zip(v, C[i]))] = delta
        layer = {}
        for v, z in candidates.items():
            nu = tuple(x+1 for x in v)
            den = norm-dot(nu, matvec(inv, nu))
            if den <= 0:
                continue
            num = 0
            for a, c in roots:
                top = min(x//y for x, y in zip(z, c) if y)
                for k in range(1, top+1):
                    u = tuple(x+k*y for x, y in zip(v, a))
                    if u in out:
                        num += 2*d*out[u]*dot(u, c)
            assert num >= 0 and num % den == 0
            if num:
                out[v] = num//den
                layer[v] = z
    return Counter(out)


def graph(r):
    C = [[2*int(i == j) for j in range(r)] for i in range(r)]
    for i, j in [(0, 2), (1, 3)]+[(k, k+1) for k in range(2, r-1)]:
        C[i][j] = C[j][i] = -1
    return list(map(tuple, C))


def component(C, start):
    out = {start}
    while True:
        new = {i for j in out for i, x in enumerate(C[j]) if x == -1}
        if new <= out:
            return out
        out |= new


def shape(C, pos):
    return [tuple(row[i] for i in pos) for j, row in enumerate(C) if j in pos]


def edge_eigenvalues(r, i, C, nu, P, Q):
    # Pick the stated line intrinsically. For an exterior square, take
    # the closer endpoint. For a tensor, take the size-three summand.
    if i == 1:
        h = min((k for k, x in enumerate(nu) if x), key=lambda k: len(component(C, k)))
    elif i == 0 or (r, i) == (6, 5):
        h = next(k for k, row in enumerate(C)
                 if row.count(-1) == 1 and any(x == -1 and nu[j] for j, x in enumerate(row)))
    else:
        h = nu.index(1)
    perp = sorted(component(C, h)-{h})
    extra = sorted(set(range(len(C)))-component(C, h))
    assert len(component(shape(C, perp), 0)) == len(perp)
    assert not extra or len(component(shape(C, extra), 0)) == len(extra)
    den, inv = inverses(C)
    w = -min(sp.Rational(dot(inv[h], v), den) for v in P)
    y, c = sp.symbols("y c")

    def poly(char, shift, node=None):
        def summand(v, m):
            power = sp.Rational(dot(inv[h], v), den)+shift
            assert power.is_Integer and power >= 0
            return m*y**power*(v[node]**2 if node is not None else 1)
        return sp.expand(sum(summand(v, m) for v, m in char.items()))

    def D(f, z):
        return sp.expand(y*f.diff(y)-z*f)

    p, q = poly(P, w), poly(Q, 2*w)
    a, b = poly(P, w, perp[0]), poly(Q, 2*w, perp[0])
    scale = a.subs(y, 0)
    a, b = sp.expand(a/scale), sp.expand(b/scale)
    par = D(D(p, w), w)
    assert par.subs(y, 0) and a.subs(y, 0)
    rem = sp.rem(D(D(q, 2*w), 2*w)-c*D(p, w)**2, par, y)
    bad = sp.solve(sp.Poly(rem, y).all_coeffs(), c, dict=True)
    assert all(z[c] >= 1 for z in bad)
    if extra:
        m = len(extra)+1
        assert sp.simplify(b/a/(y+4)) == (m+1)/sp.Integer(2)
        assert p == m*(y+2)
        aa, bb = poly(P, w, extra[0]), poly(Q, 2*w, extra[0])
        assert aa.subs(y, -2) == 0 and bb.subs(y, -2) != 0
        assert bad == [{c: sp.Rational(5*(m+1), 6*m)}]
    else:
        assert sp.rem(b, a, y) != 0
        if i == 0 or (r, i) == (6, 5):
            assert sp.simplify((r-4)*a) == y+r-4
            assert sp.rem(b*(r-4), a, y) == [14, 32, 60][r-6]
            assert bad == [{c: [sp.Rational(7, 6), sp.Rational(16, 15), 1][r-6]}]
        elif r == 7:
            assert w == sp.Rational(3, 4) and a == 1+3*y
            assert sp.rem(b, a, y) == sp.Rational(26, 9)
            assert sp.expand(20*rem-(-576*c+873+y*(512*c-451))) == 0
        else:
            assert w == sp.Rational(2, 3) and a == 1+2*y
            assert sp.rem(b, a, y) == sp.Rational(15, 4)
            assert sp.expand(3*rem-(-180*c+248+y*(288*c-248))) == 0


def ambient(C, i, j, keep, P, Q, d):
    """Compare the actual first two restrictions modulo S_{d-1}(x)."""
    den, inv = inverses(C)
    lam = tuple(d*int(k == i) for k in range(len(C)))
    chi = freudenthal(C, lam, lambda z: z[j] <= 2)
    slices = [dict() for _ in range(3)]
    for v, m in chi.items():
        z = tuple(x//den for x in matvec(inv, tuple(t-u for t, u in zip(lam, v))))
        a = tuple(v[k] for k in keep)
        slices[z[j]].setdefault(a, Counter())[z[i]] += m
    assert slices[0] == {(0,)*len(keep): Counter(range(d+1))}
    assert slices[1] == {v: Counter(range(1, d+1)) for v in P}
    for a in set(slices[2]) | set(Q):
        coeff = [0]*d
        for k, m in slices[2].get(a, {}).items():
            coeff[k % d] += m
        coeff[1] += Q[a]
        # Vanishes at every nonidentity d-th root exactly when constant on residues.
        assert len(set(coeff)) == 1


def radial_check(C, i, a, den):
    # Compute central orders in the full and inactive lattices independently.
    rem = [j for j in range(len(C)) if j != i]
    B = shape(C, rem)
    attach = rem.index(C[i].index(-1))
    kden, kinv = inverses(B)
    k = sp.ilcm(*(sp.Rational(x, kden).q for x in kinv[attach]))
    assert a == sp.Rational(k, a.q)
    assert 3*sp.factorial(8)*180**8 < 2**78
    assert 2**43*3**8 > 4**8
    r = len(C)
    assert max(x for row in inverses(C)[1] for x in row) <= 30*den
    if i == 1:
        assert k == r//sp.gcd(r, 3)
        # Eulerian(r-1,2) by inclusion-exclusion.
        m = k*(3**(r-1)-r*2**(r-1)+r*(r-1)//2)
    elif i == 0 or (r, i) == (6, 5):
        n = r-1
        assert k == (2 if n % 2 == 0 else 4)
        m = (2**(n-1)*(n*n-3*n-2)+4*n)*k//4
        assert m == [148, 268, 1692][n-5]
    else:
        assert k == (3 if r == 7 else 2)
        m = 1080 if r == 7 else 7272
    assert m >= 132


def curvature_audit():
    n, x, v, b, y = sp.symbols("n x v b y")
    # Evaluate p = x/(1-x) - n*x^n/(1-x^n) using the two curvature relations.
    p = (x/(1-x)-n*x*v*v/(1-x*v*v)).subs(x, (1-n*v)/(v*v-n*v))
    assert sp.cancel(p-(n*v-1)/(v+1)) == 0
    delta = p-(b+n-1)/2+b*p/(n*v-1)
    assert sp.cancel(delta-(n+1-b)*(sp.Rational(1,2)-1/(v+1))) == 0
    X = lambda f: x*f.diff(x)
    Y = lambda f: y*f.diff(y)
    for d, prime, u, witness in [
            (2,11,2,-3*y**3+5*y**2-3*y-5),
            (3,7,3,y**6+2*y**5-3*y**4-2*y**3-y**2+3*y+2)]:
        h = sum(x**a*y**k for a in range(d+1) for k in range(a+1))
        row = [h,X(h),Y(h)]
        G = sp.cancel(sp.Matrix([row,list(map(X,row)),list(map(Y,row))]).det()/x**2/y)
        S = h.subs(y,0)
        assert sp.expand(G.subs(y,0)*x*x-(S*X(X(S))-X(S)**2)*(S-1)) == 0
        assert sp.Poly(G,y).LC() == x**(3*(d-1))
        F = sp.Poly(G.subs(x,u),y,modulus=prime)
        assert F == sp.Poly(witness,y,modulus=prime)
        assert F.degree() == sp.degree(G,y) and F.is_irreducible
    # Independent direct congruence in the univariate curvature quotient.
    for d in range(2,16):
        S = sum(x**k for k in range(d+1))
        W = sp.cancel((S*X(X(S))-X(S)**2)/x)
        # p*(1+(d+2)/T) = d+1 at nonzero curvature roots.
        assert sp.rem(X(S)*(S+d+1)-(d+1)*S*(S-1), W, x) == 0


def check(r, i):
    C = graph(r)
    j = C[i].index(-1)
    den, inv = inverses(C)
    a = sp.Rational(inv[i][i], den)
    resonance = 1/(a-1)
    assert (resonance.is_Integer and resonance >= 2) == ((r,i) in [(6,0),(6,5),(7,6)])
    radial_check(C, i, a, den)
    assert a >= sp.Rational(4, 3)
    assert a.q == sp.ilcm(*(sp.Rational(x, den).q for x in inv[i]))
    keep = sorted(set(range(r))-{i, j})
    B = shape(C, keep)
    nu = tuple(-C[j][k] for k in keep)
    P = Counter(orbit(B, nu))
    assert P == freudenthal(B, nu, lambda z: True)
    assert all(abs(x) <= 1 for v in P for x in v)
    Q = freudenthal(B, tuple(2*x for x in nu), lambda z: True)
    roots = Counter()
    for v in positive(C):
        m, n = dot(inv[i], v)//den, dot(inv[j], v)//den
        if n in (1, 2):
            roots[n, m, tuple(-v[k] for k in keep)] += 1
    R = Counter({v: p for (n, m, v), p in roots.items() if (n, m) == (2, 1)})
    assert roots == Counter([(1, m, v) for v in P for m in (0, 1)]
                            +[(2, 1, v) for v in R.elements()])

    def square(pairs):
        return Counter(tuple(x+y for x, y in zip(v, w)) for v, w in pairs)

    assert square(itertools.combinations_with_replacement(P, 2)) == Q+R
    predicted = Counter()
    for k, x in enumerate(nu):
        if x:
            wt = tuple(2*s-t for s, t in zip(nu, B[k]))
            predicted += freudenthal(B, wt, lambda z: True)
    assert square(itertools.combinations(P, 2)) == predicted
    edge_eigenvalues(r, i, B, nu, P, Q)
    if "--ambient" in sys.argv:
        for d in (2, 3):
            ambient(C, i, j, keep, P, Q, d)
    print(f"E{r} node {i+1}, diagonal {a}, dims {len(P)}, {sum(Q.values())}, {sum(R.values())}")


if __name__ == "__main__":
    curvature_audit()
    for rank in (6, 7, 8):
        for end in (0, 1, rank-1):
            check(rank, end)

