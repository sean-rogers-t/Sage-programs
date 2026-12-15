"""Checks for support 13 only in the provisional F4 note. Run with Sage."""
import sympy as s
from audit_wall_f4_middle import weights


def main():
    p, q, u, v, a, b = s.symbols("p q u v a b")
    T, C = u+1/u, v+1/v
    # Read the transverse characters directly from the full weight diagram.
    for d, e in [(1,1),(2,1),(1,2),(2,2)]:
        top = weights((d,0,e,0),0)
        def layer(h):
            return sum(int(m)*p**i*q**k*u**(i-2*j+k)*v**(k-2*l)
                       for (i,j,k,l),m in top.items() if i+k==h)
        assert s.cancel(layer(1)-T*(p+q*C)) == 0
        W = layer(2).subs(u,s.I)
        assert s.cancel(W+int(d>1)*p**2-p*q*C-q*q*(1+int(e==1)*(C*C-1))) == 0
        assert s.cancel(layer(2).subs(u,-s.I)-W) == 0

    def D(j,f):
        if not j:
            return b*p*s.diff(f,p)-a*q*s.diff(f,q)
        z = (None,u,v)[j]
        return z*s.diff(f,z)
    H = s.Matrix(3,3,lambda j,k:D(j,D(k,T*(p+q*C)))).subs(q,1)
    eta = (a*C-b*p)/(v-1/v)
    for root in [s.I,-s.I]:
        h = H.subs(u,root)
        assert all(s.cancel(t)==0 for t in h*s.Matrix([1,0,eta]))
        assert s.cancel(h[:2,:2].det()) != 0
        f = s.cancel(H.det()/(4*T)).subs(u,root)
        expect = b*b*C*p**2+(b*b*C*C-4*b*(b+2*a))*p+4*a*a*C
        assert s.cancel(f-expect) == 0
    # Either take the small root for e=1 or the large root for e>1.
    # The two roots have the stated odd Laurent orders by the quadratic.
    for d in [1,2]:
        for e in [1,2]:
            W = -int(d>1)*p*p+p*q*C+q*q*(1+int(e==1)*(C*C-1))
            N2 = (D(0,D(0,W))+2*eta*D(0,D(2,W))+eta**2*D(2,D(2,W))).subs(q,1)
            # Substitute arbitrary next corrections, justifying the limits.
            t = s.Symbol("t")
            value = (-4*a*a/(b*b*v)+t/v**3) if e==1 else -v+t/v
            G = s.cancel(N2.subs(p,value)/(1 if e==1 else v*v))
            assert s.simplify(s.limit(G,v,s.oo) -
                              (4*a*a if e==1 else -4*b*b*(1+int(d>1)))) == 0
    print("Support 13 smoothing controls passed")


if __name__=="__main__":
    main()
