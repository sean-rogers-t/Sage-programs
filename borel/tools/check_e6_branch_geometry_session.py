"""Exact companion checks for E6_BRANCH_GEOMETRY_SESSION.md.

Run with Python and SymPy. These checks concern the local algebra.
The proof of real specialization and unbounded-label estimates is on paper.
"""
from itertools import combinations
from math import prod
import sympy as s


def angular_checks():
    # Use twice the frequencies, i.e. sqrt(y) as the Laurent letter.
    # The fourfold bound leaves exactly the derivative-gcd factors below.
    Y = s.Symbol("Y")
    count = 0
    examples = [tuple(2*t for t in ns) for ns in combinations(range(9), 5)]
    examples += [tuple(2*t+1 for t in ns) for ns in combinations(range(8), 5)]
    examples += [(0,6,12,18,24), (3,9,15,21,27), (4,12,20,28,36)]
    for q in examples:
        nodes = [t*t for t in q]
        weights = [1/s.Integer(prod(a-b for b in nodes if b != a))
                   for a in nodes]
        assert [sum(c*t**j for c,t in zip(weights,nodes))
                for j in range(5)] == [0,0,0,0,1]
        N = s.Poly(sum(c*(Y**(q[-1]+t)+Y**(q[-1]-t))
                       for c,t in zip(weights,q)), Y, domain=s.QQ)
        # This is the numerator, so ±1 in the covering variable
        # still have order eight before Weyl denominator cancellation.
        g = s.igcd(*(q[j+1]-q[j] for j in range(4)),q[0]+q[1])
        torsion = s.Poly(Y**g-1, Y, domain=s.QQ)
        h = N
        der = N
        for _ in range(4):
            der = der.diff()
            h = h.gcd(der)
        assert h.monic() == torsion**4
        count += 1
    print(count, "D5 vector-axis numerator multiplicity checks")


def parallel_checks():
    # Compute the log Hessian and gradient of the two resonant
    # monomials independently by direct differential operators.
    x,u,L,h,C = s.symbols("x u L h C", positive=True)
    p = x**(-L)*(u**8+C*x**h*u)
    D = [lambda t:x*t.diff(x), lambda t:t.diff(u)]
    grad = [f(p) for f in D]
    Hess = s.Matrix([[f(g) for f in D] for g in grad])
    assert s.simplify(Hess.det().subs(C,0)*x**(2*L)+8*L**2*u**14)==0
    # Evaluate at x=u=1 since the resonant weights match exactly.
    g = [v.subs({x:1,u:1}) for v in grad]
    H = Hess.subs({x:1,u:1})
    assert s.factor(s.resultant(g[0],g[1],C)/(7*L-8*h)) in (1,-1)
    assert s.factor(s.resultant(H[0,0],H[0,1],C) /
                    ((L-h)*L*(7*L-8*h))) in (1,-1)
    print("parallel Hessian and gradient resonances verified")


def jets():
    # Solve inverse-gradient jets twice, including lower terms that
    # are shared but nonzero. The formula predicts the first change
    # independently of all higher terms of either baseline.
    y,t = s.symbols("y t")
    k0,k1 = s.Rational(7,3),s.Rational(3,5)
    L = k0*t*t/2 + 3*t**3 - 2*t**5 + t**7
    K = k1*t*t/2 - 4*t**3 + t**4 + 2*t**6

    def invcomp(l,n):
        # Coefficient-list reversion by multiplication tables, also
        # avoiding unnecessary polynomial expansion at high orders.
        f = s.Poly(l.diff(t),t)
        a = [s.S.Zero]*(n+1)
        def power_table():
            p = [[s.S.One]+[s.S.Zero]*n]
            for j in range(1,n+1):
                p.append([sum(a[i]*p[j-1][d-i] for i in range(1,d+1))
                          for d in range(n+1)])
            return p
        for d in range(1,n+1):
            p = power_table()
            a[d] = (int(d==1)-sum(f.nth(j)*p[j][d] for j in range(2,d+1)))/k0
        p = power_table()
        g = s.Poly(l+K,t)
        return [sum(g.nth(j)*p[j][d] for j in range(d+1))
                for d in range(n+1)]

    for n in range(3,11):
        a = invcomp(L,n)
        b = invcomp(L+5*t**n,n)
        assert a[:n]==b[:n]
        assert a[2]==(k0+k1)/(2*k0**2)
        assert b[n]-a[n] == 5*(1-n*(k0+k1)/k0)/k0**n
    # Stationary normal calculation. The two radial variables are
    # already divided by epsilon. E is 1+zeta.grad(log H).
    a,b,h,U,V,E,p,q,X,T = s.symbols("a b h U V E p q X T", nonzero=True)
    pairing = h*X**(-a)*T**(-b)*(E-p*U*X-q*V*T)
    critical = {X:a*E/((a+b-1)*p*U), T:b*E/((a+b-1)*q*V)}
    for z in (X,T):
        assert s.simplify((pairing.diff(z)/pairing).subs(critical)) == 0
    assert s.simplify((pairing.diff(E)/pairing).subs(critical)) == (1-a-b)/E
    print("Taylor inversion through order ten and symbolic normal pairing verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    angular_checks()
    parallel_checks()
    jets()
