"""Exact local determinant, projection, and curvature checks for F4.

Run with Python 3 and SymPy from borel. No other project code is used.
All Dynkin positions in the text and input data are one-based.
"""
from collections import Counter
from itertools import combinations, product

import sympy as s

if not __debug__:
    raise RuntimeError("Enable Python assertions to run the checks.")

p, q, y, z, u, v, a, b, c, h = s.symbols("p q y z u v a b c h")
T = u + 1/u
C = v + 1/v
K = T**2 - 1
SUPPORTS = ("12", "34", "124", "134", "13", "24", "14")


def cartan_roots():
    """Enumerate Euclidean F4 directly, with alpha1=e2-e3, alpha3=e4."""
    E = s.eye(4)
    roots = [x*E[:, i] for i in range(4) for x in (-1, 1)]
    roots += [x*E[:, i]+y*E[:, j] for i, j in combinations(range(4), 2)
              for x, y in product((-1, 1), repeat=2)]
    roots += [s.Matrix(t)/2 for t in product((-1, 1), repeat=4)]
    A = s.Matrix.hstack(E[:, 1]-E[:, 2], E[:, 2]-E[:, 3],
                        E[:, 3], s.Matrix([1, -1, -1, -1])/2)
    M = s.Matrix(4, 4, lambda i,j: 2*A[:, i].dot(A[:, j])/A[:, i].dot(A[:, i]))
    Ainv = A.inv()
    simple = [tuple(Ainv*r) for r in roots]
    assert len(set(simple)) == 48 and all(all(x.is_Integer for x in r) for r in simple)
    positive = [r for r in simple if min(r) >= 0]
    assert len(positive) == 24 and all(tuple(-x for x in r) in simple for r in simple)
    assert M == s.Matrix([[2,-1,0,0], [-1,2,-1,0], [0,-2,2,-1], [0,0,-1,2]])
    return M, positive


M, ROOTS = cartan_roots()
HEIGHTS = M.inv()
assert HEIGHTS == s.Matrix([[2,3,2,1], [3,6,4,2], [4,8,6,3], [2,4,3,2]])


def grade(chosen, r):
    return sum(r[i] for i in chosen)


def indices(support):
    return [int(j)-1 for j in support]


def power(support, r):
    """Active deficits and inactive Dynkin coordinates, centered as in the note."""
    w = -M*s.Matrix(r)
    if support in ("12", "34"):
        i,j,k,l = (0,1,2,3) if support == "12" else (3,2,1,0)
        return (r[i],r[j],w[k]+w[l],w[l])
    if support in ("13", "24"):
        i,j,k,l = (0,2,1,3) if support == "13" else (3,1,2,0)
        return (r[i],r[j],w[k],w[l])
    if support == "14":
        return (r[0],r[3],w[1]+w[2],w[1])
    i,j,k,l = (0,1,3,2) if support == "124" else (3,0,2,1)
    return (r[i],r[j],r[k],w[l])


def equal(l, r):
    assert s.cancel(l-r) == 0, (l,r)


def poly(mon, letters):
    return s.prod(x**e for x,e in zip(letters,mon))


def det3(vectors, letters, A):
    """Cauchy-Binet on all exponent triples after restriction, including repetitions."""
    out = 0
    for rows in combinations(vectors,3):
        coeff = (s.Matrix(rows)*A).det()
        if coeff:
            out += s.expand(coeff**2)*poly(tuple(map(sum,zip(*rows))),letters)
    return s.expand(out)


def angular_moment(B):
    vars_ = (u,v)
    g = s.Matrix([x*s.diff(B,x) for x in vars_])
    H = s.Matrix(2,2,lambda i,j: vars_[j]*s.diff(g[i],vars_[j]))
    R = H.det()
    L = B*R-(g.T*H.adjugate()*g)[0]
    def integral_numerator(x):
        f = s.Poly(s.cancel(x).as_numer_denom()[0],u,v)
        return f.terms_gcd()[1]
    R0, L0 = map(integral_numerator,(R,L))
    assert len(R0.terms()) > 1 and R0.gcd(L0).is_one
    return R,L


def initial_forms():
    for I in SUPPORTS:
        active = indices(I)
        W = [power(I,r) for r in ROOTS if grade(active,r)==1]
        assert len(W) == len(set(W))
        if len(active)==2:
            letters = (p,q,u,v)
            A = s.Matrix([[b,0,0],[-a,0,0],[0,1,0],[0,0,1]])
            if I == "14":
                A[0,0], A[1,0] = h, -1
        else:
            letters = (p,y,z,u)
            # Scale the two directions by a, giving determinant factor a^4.
            A = s.Matrix([[-b,-c,0],[a,0,0],[0,a,0],[0,0,1]])
        U = sum(poly(w,letters) for w in W)
        D = det3(W,letters,A)
        if I in ("12","34"):
            k = 2 if I == "12" else 1
            B = sum(u**(i-j)*v**(k-i-2*j)
                    for i in range(k+1) for j in range(k-i+1))
            equal(U, p+q*B)
            R,L = angular_moment(B)
            equal(D, q**2*(p*b**2*R+q*a**2*L))
        elif I in ("124","134"):
            B = K if I == "124" else T
            C0 = T
            equal(U,p+y*B+z*C0)
            B1,C1 = (u*s.diff(f,u) for f in (B,C0))
            B2,C2 = (u*s.diff(f,u) for f in (B1,C1))
            WB,WC = B*B2-B1**2, C0*C2-C1**2
            equal(WB,4*(T**2+2) if I=="124" else 4)
            equal(WC,4)
            H = s.Matrix([[y*B,0,y*B1],[0,z*C0,z*C1],
                          [y*B1,z*C1,y*B2+z*C2]])
            g = s.Matrix([b,c,0])
            Q = s.expand((g.T*H.adjugate()*g)[0])
            equal(Q.coeff(z,2),4*b**2)
            equal(D,a**4*y*z*(y*C0*WB+z*B*WC)+p*a**2*Q)
        elif I == "14":
            equal(U,p*(1+T*C)+q*(T+C))
            coeff = [4*(T+C),
                     (h+2)**2*T**2*C**2-8*(h+1)*(T**2+C**2)+(h**2+8)*T*C+32,
                     (T+C)*(4*(h+1)**2*(T**2+C**2)-(3*h**2+8*h)*T*C-32*h-16),
                     4*h**2*(T**2+4*T*C+C**2-4)]
            equal(D,sum(w*p**j*q**(3-j) for j,w in enumerate(coeff)))
        else:
            B = K if I == "24" else T
            equal(U,p*T+q*B*C)
            T1,B1 = (u*s.diff(f,u) for f in (T,B))
            W0 = 4*(T**2+2) if I=="24" else 4
            middle = b**2*T*(C**2*W0+4*B1**2)+8*a*b*T1*B1*B+4*a**2*T*B**2
            equal(D,4*b**2*p**2*q*B*C+p*q**2*middle+4*a**2*q**3*B*C*W0)
        print("support",I,"first layer and restricted determinant checked")


def smoothing():
    # Full grade-two layer from Euclidean roots and the two Cartan-square corrections.
    active = indices("13")
    letters = (p,q,u,v)
    one, two = [[poly(power("13",r),letters) for r in ROOTS if grade(active,r)==j]
                for j in (1,2)]
    base = sum(two) + sum(f*g for i,f in enumerate(one) for g in one[i:])
    for m,n in product((0,1),repeat=2):
        # m=1 iff d1>1, n=1 iff d3=1.
        V = base-(1-m)*p**2*K-n*q**2*K*(C**2-1)
        for root in (s.I,-s.I):
            equal(V.subs(u,root),-m*p**2+p*q*C+q**2*(1+n*(C**2-1)))
        # Reducibility of the specialized core is harmless. Prove that
        # at least one of its two distinct roots has nonzero contraction.
        R = s.symbols("R")
        E = a*R-b*p
        Q = b*b*R*p*p+(b*b*R*R-4*b*(b+2*a))*p+4*a*a*R
        L = -m*4*b*b*p*p + p*((b-a)**2*R+2*(b-a)*E+E**2*R/(R**2-4)) + 4*a**2
        L += n*(4*a*a*(R**2-1)-8*a*E*R+E**2*(4*R**2-8)/(R**2-4))
        rem = s.rem(L,Q,p,domain=s.QQ.frac_field(a,b,R))
        equal(rem.subs(p,0), 4*a*a*(4+4*m-3*n))
    print("support 13 second layer and all four kernel remainders checked")


def projected_pairs():
    # The last two entries count extra factors (1+x) for even and odd d.
    S = (1,0,0,0)
    L = (0,1,0,0)
    D = (2,0,0,0)
    Z = (0,0,0,0)
    expected = {"12":[(2,0,2,2),(0,1,1,0)], "34":[(0,1,2,2),(2,0,2,2)],
                "124":[D,(1,0,1,0),S], "134":[S,(1,0,1,1),D],
                "13":[S,(0,1,0,1)], "24":[L,S], "14":[Z,Z]}
    for I in SUPPORTS:
        active = indices(I)
        answers = []
        for i in active:
            paid = sorted(j for j in range(4) if j!=i and (j in active or M[i,j]<0))
            R = sorted(set(range(4))-set(paid)-{i})
            weights = Counter()
            for r in ROOTS:
                if grade(paid,r)==1:
                    j = next(k for k in paid if r[k])
                    W = -M*s.Matrix(r)
                    weights[j, tuple(W[k] for k in R), int(r[i])] += 1
            row = {}
            for j, ang, r0 in weights:
                assert weights[j,ang,r0]==1
                row[j,ang] = tuple(int(k==j) for k in paid)+ang
            assert all(set(t for j,u,t in weights if j==k and u==ang)
                       ==set(range(1-int(M[i,k]))) for k,ang in row)
            sure, possible = set(), set()
            for W,H in combinations(row,2):
                # The three entries of v are charged heights, then angular zeros.
                r = s.Matrix(row[W]).cross(s.Matrix(row[H]))
                vals = list(r[:len(paid)])
                if not any(vals):
                    continue
                pair = tuple(sorted((W[0],H[0])))
                possible.add(pair)
                if min(vals)>=0 or max(vals)<=0:
                    sure.add(pair)
            assert possible==sure and sure
            # Nonmonomiality after forgetting x follows from two distinct
            # pairs, except when the sole angular determinant was checked above.
            assert len(sure)>=2 or len(paid)==1
            data = []
            for pair in sure:
                upper = sum(j in active for j in pair)
                lower = 2-upper
                sign = sum(-M[i,j] - int(j not in active) for j in pair)
                data.append((upper,lower,lower+sign,upper+sign))
            upper,lower,m_even,m_odd = map(min,zip(*data))
            answers.append((upper,lower,m_even-lower,m_odd-upper))
        assert answers == expected[I], (I,answers)
    print("all 16 active edge projections and parity bounds checked")


def curvature():
    n, v, A, B = s.symbols("n v A B")
    x = (1-n*v)/(v**2-n*v)
    delta = (n*v-1+B)/(v+1)-A+(2*A-n+1-B)*x/(1+x)
    factor = -v*(v-1)/((v+1)*(v*v-2*n*v+1))
    F = (A-n)*(v+1/v)+2*A+n*n+1-(n+1)*B
    equal(delta,factor*F)
    for h,y in [(3,4),(5,7)]:
        val = (A-h)*y+2*A+h*h+1-(h+1)*B
        equal(val,s.Rational(h+1,2)*(3*A-2*B-(h-2)))
    print("curvature obstruction identities checked")


if __name__ == "__main__":
    initial_forms()
    smoothing()
    projected_pairs()
    curvature()
