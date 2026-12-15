"""Independent exact checks for E6_PARALLEL_EDGE and E6_JOINT_BRANCH.

Run with python tools/check_e6_joint_branch.py. Requires SymPy.
Uses Freudenthal weight recursion, without projected Weyl numerators.
These are tests of proof steps. All-label assertions use the proofs.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

import sympy as S


def resonance():
    x, u, Z, L, h, k = S.symbols("x u Z L h k")
    Ds = lambda p: -x * p.diff(x)
    # Replace x**h by v. Work with the two independent homogeneous terms.
    v = S.symbols("v")
    radial = lambda p: L*p+Ds(p)-h*v*p.diff(v)
    p = Z*u**8 + v*u
    ss, su, uu = radial(radial(p)), radial(p).diff(u), p.diff(u, 2)
    # Scale out the leading angular coefficient and set v=u=1 at the balance.
    a, b, c = [p.subs({u: 1, v: 1}) for p in (ss, su, uu)]
    det = S.expand(a*c-b*b)
    assert S.expand(det.subs(Z, -S.Rational(1, 8))+(7*L-8*h)**2/8) == 0
    resultant = S.resultant(a,b,Z)
    assert S.expand(resultant - L*(L-h)*(8*h-7*L)) == 0
    assert S.expand((ss*uu-su**2).subs(v,0)+8*L**2*Z**2*u**14) == 0
    # 7*(3L-9)=9*A is impossible when 3L and A are even.
    assert (7*(2*k-9)).expand().subs(k,0) % 2 == 1
    print("Eightfold balance, determinant, resultant and parity checked.")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def basis(n):
    return [tuple(int(i==j) for j in range(n)) for i in range(n)]


C = [[2 if i==j else -int({i+1,j+1} in
        ({1,3},{3,4},{4,5},{5,6},{2,4})) for j in range(6)] for i in range(6)]
D = [row[1:5] for row in C[1:5]]


def positive(A):
    roots = set(basis(len(A)))
    fringe = list(roots)
    while fringe:
        b = fringe.pop()
        for e, row in zip(basis(len(A)), A):
            c = add(b,e)
            if dot(b,row) == -1 and c not in roots:
                roots.add(c)
                fringe.append(c)
    return sorted(roots, key=sum)


def layers(A, highest, cut):
    """Freudenthal up to the indicated total end defect, retaining actual weights."""
    n = len(A)
    ro = positive(A)
    simple = basis(n)

    @lru_cache(None)
    def label(loss):
        return sub(highest,tuple(dot(row,loss) for row in A))

    top = (0,)*n
    mult, fringe = {top:1}, {top}
    while fringe:
        candidates = {add(d,e) for d in fringe for e in simple}
        fringe = set()
        for d in candidates:
            if cut is not None and d[0]+d[-1] > cut:
                continue
            m = label(d)
            gap = dot(d,add(add(highest,m),(2,)*n))
            if gap <= 0:
                continue
            num = 0
            for beta in ro:
                t = sub(d,beta)
                while min(t)>=0:
                    if t in mult:
                        num += 2*dot(label(t),beta)*mult[t]
                    t = sub(t,beta)
            assert num>=0 and num % gap == 0
            if num:
                mult[d] = num//gap
                fringe.add(d)
    return {d: (label(d), m) for d,m in mult.items()}


def tensor(A,B):
    out = Counter()
    for u,m in A.items():
        for v,n in B.items():
            out[add(u,v)] += m*n
    return out


def evaluate(A, t):
    return {mu: m*prod(Q(x)**z for x,z in zip(t,mu)) for mu,m in A.items()}


def weight_checks():
    assert [len(positive(A)) for A in (C,D)] == [36,12]
    first = Counter(v for v,n in layers(D,(0,1,0,0),None).values() for _ in range(n))
    last = Counter(v for v,n in layers(D,(0,0,0,1),None).values() for _ in range(n))
    assert len(first)==len(last)==8 and sum(first.values())==sum(last.values())==8
    # A character with nontrivial center, a balanced nonselfdual character with
    # an eightfold edge, and two characters with coincident projected vertices.
    labels = [(2,1,1,1,1,1),(2,1,1,1,3,1),(2,2,1,1,1,2),(1,2,1,2,1,1)]
    ab = []
    for l in labels:
        a, *_, b = S.Matrix(C).inv()*S.Matrix(l)
        ab.append((a,b))
        H = Counter({v:m for v,m in layers(D,l[1:5],None).values()})
        E = layers(C,l,1)
        for i,j,expected in [(0,0,H),(1,0,tensor(H,first)),(0,1,tensor(H,last))]:
            got = Counter({v[1:5]:m for d,(v,m) in E.items() if (d[0],d[-1])==(i,j)})
            assert got == expected
        # Full six-dimensional unnormalized Hessian on the three layers.
        # Differentiate its determinant at x=y=0 by column replacement.
        # Compare with vanishing of aT+bX, including the covariance factor.
        t = (2,3,5,7)
        H0,U,V = [S.Rational(sum(evaluate(K,t).values())) for K in (H,first,last)]
        matrices = {(i,j): S.zeros(6) for i,j in [(0,0),(1,0),(0,1)]}
        # Precompute numerical torus values once per retained weight.
        vals = {}
        for d,(v,m) in E.items():
            i,j=d[0],d[-1]
            z=v[1:5]
            if z not in vals:
                vals[z]=S.Rational(prod(Q(x)**k for x,k in zip(t,z)))
            r=S.Matrix([a-i,b-j,*z])
            matrices[i,j] += m*vals[z]*(r*r.T)
        T=matrices[0,0]
        assert T.det()==0
        # The adjugate is a rank-one quadratic on (b,-a,0,0,0,0).
        adj=T.adjugate()
        dx,dy=[(adj*matrices[k]).trace() for k in [(1,0),(0,1)]]
        assert dx!=0 and dy!=0 and dx*a*a*V==dy*b*b*U
        assert T[0,0]==a*a*H0
        print("Freudenthal layers and transverse Hessian",l,"vertex",a,b,"D4 dimension",sum(H.values()))
    assert ab[0][0].q==3 and ab[1][0]==ab[1][1]
    assert ab[-1]==ab[-2] and labels[-1][1:5]!=labels[-2][1:5]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    resonance()
    weight_checks()
