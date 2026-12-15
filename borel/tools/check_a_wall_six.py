"""Exact polynomial controls for the five-letter sextic contact."""
from itertools import permutations, product
import sympy as S


def main():
    a,b,d,t,c,h,s = S.symbols("a b d t c h s")
    x = (a,b,d)
    X = x + (t,)
    F = S.prod(q*q-t*t for q in x)
    G = a*b+b*d+d*a+t*t
    P = a*b*d+t*t*sum(x)
    assert S.expand(F-P**2+t*t*G**2) == 0
    f = lambda u: S.prod(u-q for q in x)
    assert S.cancel((f(t)-f(-t))/(2*t)-G) == 0
    assert S.hessian(G,X).det() == 4

    V = F+c*G
    for pt, expected in [
        ((1,1,1,0,-1), {8:1, -1:2, -8:1}),
        ((0,0,0,1,3), {8:1, -1:2, -24:1}),
    ]:
        subs = dict(zip(X+(c,),pt))
        assert all(V.diff(j).subs(subs)==0 for j in X)
        assert S.hessian(V,X).subs(subs).eigenvals()==expected

    # The normal crossing left unresolved by the first displacement.
    sub = {a:1+h/(4*(s-1)),b:-1+h/(4*(s+1)),d:s,t:1,c:h}
    def coeff(expr, k):
        return S.cancel(expr.subs(sub).expand().coeff(h,k))
    assert all(coeff(V.diff(j),1)==0 for j in (a,b))
    assert coeff(V.diff(d),2) == 0
    assert coeff(sum(j*V.diff(j) for j in X),2) == -S.Rational(1,2)
    print("Sextic, exchange, critical Hessians and opposite-plane obstruction verified.")


# A third calculation of the sextic from integer elementary functions.
# Compute the coefficient of degree 6 in u, along
# (1+u*x1,1+u*x2,1+u*x3,-1-u*t,-1+u*t,rho*u^4).
def mul(f,g):
    out=[0]*7
    for i,v in enumerate(f):
        for j,w in enumerate(g[:7-i]):
            out[i+j]+=v*w
    return out
def elem(coords):
    E=[[int(i==0)]+[0]*6 for i in range(7)]
    for var in coords:
        for k in range(6,0,-1):
            E[k]=[x+y for x,y in zip(E[k], mul(E[k-1],var))]
    return E
perms=[(p,(-1)**sum(i>j for a,i in enumerate(p) for j in p[a+1:])) for p in permutations(range(4))]
def stair(coords):
    E=elem(coords)
    out=[0]*7
    for p,sign in perms:
        term=[sign]
        for i,j in enumerate(p):
            d=4-2*i+j
            if d<0 or d>6:break
            term=mul(term,E[d])
        else:out=[x+y for x,y in zip(out,term)]
    return out
def coefficient(x,y,z,t,r):
    v=stair([[1,x],[1,y],[1,z],[-1,-t],[-1,t],[0,0,0,0,r]])
    assert not any(v[:6])
    return v[6]

def check_full_character():
    # Through order six the degree in r is at most one. At order j
    # the ordinary degree in (x,y,z,t) is at most j.
    count=0
    for x,y,z,t in product(range(7),repeat=4):
        if x+y+z+t>6:
            continue
        for r in [0,1]:
            F=(x*x-t*t)*(y*y-t*t)*(z*z-t*t)
            G=x*y+x*z+y*z+t*t
            assert coefficient(x,y,z,t,r)==-16*F+2*r*G
            count+=1
    assert count==420
    print("Six-letter s4321 through order six by interpolation:",count)


if __name__ == "__main__":
    main()
    check_full_character()
