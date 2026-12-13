"""Exact independent checks for RANK_TWO_VERTEX_AUDIT.md, using sage -python.

The first two tests exercise general identities and bounded rank-two families.
The third gives independent arithmetic/geometry witnesses for the full C2
case with highest weight 2 e1 + e2. It requires no project data or modules.
"""

from math import gcd

from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, vector, lcm


def angular():
    S = PolynomialRing(QQ, names="N,x")
    N, x = S.gens()
    # Coefficient of X^(N-3) after centering X -> X-4/N.
    c = 20-40*(N-2)/N+32*(N-1)*(N-2)/N**2-64*(N-1)*(N-2)/(6*N**2)
    assert c == 4*(N+4)*(N+8)/(3*N**2)
    T = PolynomialRing(QQ, names="x,y")
    x, y = T.gens()
    for d in range(1,13):
        s = sum(x**j for j in range(d+1))
        p = x*s.derivative(x)/s
        dp = x*p.derivative(x)
        assert dp == -p**2+(d+1)*p+(d-2*p)*x/(x-1)
        assert dp == x/(1-x)**2-(d+1)**2*x**(d+1)/(1-x**(d+1))**2
        if d > 1:
            f = x*s.derivative(x)-y*s
            branch = f.discriminant(x).univariate_polynomial()
            assert branch.degree()==2*d-2 and branch.gcd(branch.derivative())==1
            assert branch(0) and branch(d)
    print("Angular identities, asymmetry coefficient and branch counts passed.")


def lattice():
    # Cartan columns below are roots in fundamental weight coordinates.
    # Rebuild each polygon by simple reflections and identify the two
    # inward edges by the root basis determinant. Compute their lengths,
    # heights and normalized area by separate integer lattice tests.
    for name, off in [("A2",1),("C2",2),("G2",3)]:
        C = matrix(ZZ, [[2,-off],[-1,2]])
        checked = 0
        for i in range(6):
            for j in range(6):
                if not (i or j):
                    continue
                w = vector(ZZ,[i,j])
                seen = {tuple(w)}
                queue = [w]
                while queue:
                    t = queue.pop()
                    for k in range(2):
                        v = t-t[k]*C.column(k)
                        if tuple(v) not in seen:
                            seen.add(tuple(v))
                            queue.append(v)
                roots = [C.inverse()*vector(u) for u in seen]
                q = lcm([v.denominator() for v in C.inverse()*w])
                assert q in (1,2,3)
                area2 = 0
                edges = []
                for a in roots:
                    for b in roots:
                        det = lambda x,y: x[0]*y[1]-x[1]*y[0]
                        if a==b or not all(det(b-a,t-a)>=0 for t in roots):
                            continue
                        area2 += q*det(a,b)
                        d = gcd(*map(int,b-a))
                        alpha = (a-b)/d
                        if a==C.inverse()*w:
                            edges.append(alpha)
                        if b==C.inverse()*w:
                            edges.append(-alpha)
                smooth = abs(det(*edges))==1
                assert smooth == (name=="A2" or i>0)
                if not smooth:
                    continue
                ab = matrix(QQ,edges).transpose().inverse()*C.inverse()*w
                A,B = map(int,q*ab)
                assert min(A,B)>0 and gcd(q,A,B)==1
                assert gcd(gcd(A,B),q)==1
                for alpha,V in zip(edges,[B,A]):
                    ell = gcd(q,V)
                    # Test actual membership of alpha/ell in Q+Zw.
                    def in_lattice(v):
                        return any(all(t in ZZ for t in v-jj*C.inverse()*w)
                                   for jj in range(q))
                    assert max(d for d in range(1,q+1) if in_lattice(alpha/d))==ell
                    assert (ell==1 or (name=="C2" and q==ell==2))
                    assert len({(j%gcd(A,B),j%ell) for j in range(V)})==gcd(A,B)*ell
                # Normalized area by the orbit lengths, including angular lifts.
                if i*j:
                    # Along -alpha_1 the edge length is i, and similarly for j.
                    coeff = q*(C.inverse()*w)
                    assert area2 == len(seen)*(i*coeff[1]+j*coeff[0])/2
                else:
                    assert A==B and area2==len(seen)*(i+j)*B
                checked += 1
        print(name, "root-basis polygons checked",checked)


def eliminant(r,a,b):
    H = a*a*(r+2)**2
    K = b*b*(2*r+1)**2
    f = r**4*(H-K)**3-64*(r**2-1)*(2*r+1)**2*(r+2)**2*(r**2*H-K)**2
    return f, 4*(r**2*H-K), r**2*(H-K)


def c2():
    k = GF(1009)
    R = PolynomialRing(k,"r")
    r = R.gen()

    def good(a,b):
        f,u,v = eliminant(r,k(a),k(b))
        assert f.degree()==14 and f.gcd(u*v*(r*r-1)*(2*r+1)*(r+2))==1
        return f,u,v

    f,_,_ = good(1,5)
    assert f.gcd(f.derivative())==1
    assert sorted(g.degree() for g,e in f.factor())==[1,2,11]

    f,u,v = good(1,2)
    assert f.gcd(f.derivative())==1
    counts = []
    for g,e in f.factor():
        # The extension norm of u/v is computed by the two monic resultants.
        sign = (g.resultant(u)/g.resultant(v)).is_square()
        counts.append((g.degree(),sign))
    assert lcm([d for d,_ in counts])==12
    assert sum(d for d,square in counts if not square and (12//d)%2)==4
    print("C2 specialization (1,2), degree and square in root field",sorted(counts))

    f,_,_ = good(14,356)
    assert f.gcd(f.derivative())==r-911
    assert f.derivative().derivative()(911)
    B = PolynomialRing(k,"b")
    g = eliminant(k(911),k(14),B.gen())[0]
    assert g.derivative()(356)
    print("C2 11-cycle, four independent-of-origin Frobenius flips and simple fold verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    angular()
    lattice()
    c2()
