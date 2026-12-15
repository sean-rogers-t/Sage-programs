"""Exact all-label identities and independent determinant controls on 13 and 24."""
from itertools import permutations, product
from math import comb
import sympy as S
from check_f4_mixed_upper import orbit
from check_f4_mixed_upper_freudenthal import freudenthal


def cartan(k):
    h=2//k
    return S.ImmutableMatrix([[2,-1,0,0],[-1,2,-h,0],[0,-k,2,-1],[0,0,-1,2]])


def weyl(k):
    C=cartan(k)
    h=2//k
    T,elements=orbit(C)
    n,N=S.symbols("n N")
    ident=S.ImmutableMatrix(S.eye(4))
    upper={ident:(0,0,0,0),T[2]: (0,0,N,0),
           T[2]*T[3]:(0,0,N+1,1)}
    if k==1:
        upper[T[2]*T[1]]=(0,1,N+1,0)
    shift=S.Matrix([n,1,N,1])
    base={n:2,N:2}
    for retained,target in [([0,1,3],upper),
                            ([2,3],{ident:(0,0,0,0),T[1]:(0,1,0,0)})]:
        got=set()
        for w in elements:
            if any(min(w[j,:])<0 for j in retained):
                continue
            m=w*shift
            delta=(C.inv()*(shift-m)).applyfunc(S.expand)
            if w!=ident:
                cost=delta[2]-N if len(retained)==3 else delta[0]+delta[1]
                assert all(cost.coeff(u)>=0 for u in base)
                assert cost.subs(base)>=0
                if cost.subs(base)>1:
                    continue
            got.add(w)
            assert w in target
            assert tuple(delta)==target[w]
            if retained==[0,1,3]:
                A,B,E,F=delta
                assert S.expand(m[0]-n-B)==0
                assert S.expand(m[1]-1+2*B-h*E)==0
                assert S.expand(m[3]-1+2*F-E)==0
            else:
                assert S.expand(m[2]-N-k*delta[1])==0 and m[3]==1
        assert got==set(target)
    # Independently reconstruct root lists for the first layers at z and y.
    roots=positive(C)
    first={(i,j) for i,j,l,r in roots if l==1 and r==0}
    assert first=={(i,j) for j in range(h+1) for i in range(j+1)}
    first={(l-r,r) for i,j,l,r in roots if i==0 and j==1}
    assert first=={(i,j) for j in range(k+1) for i in range(k+1-j)}
    d,v=S.symbols('d v')
    x,y,z,t=C.inv()*S.Matrix([d,0,v,0])
    assert z==2*t and S.expand(3*t-k*y-v)==0
    if k==2:
        assert t==2*d+3*v and y==3*d+4*v
    print("Separated all-label Weyl tests passed, k =",k)


def positive(C):
    I=S.eye(4)
    roots={tuple(I[:,i]) for i in range(4)}
    todo=list(roots)
    while todo:
        x=S.Matrix(todo.pop())
        for i,w in enumerate(C*x):
            y=tuple(x-w*I[:,i])
            if min(y)>=0 and y not in roots:
                roots.add(y)
                todo.append(y)
    assert len(roots)==24
    return roots


def lower():
    v,z,u,w=S.symbols('v z u w')
    # z is the lower root, z^v=1. Use z(1+u) for the independent Taylor test.
    def string(j,order):
        # Taylor terms of S_{v+j}(z(1+u)), by division before specialization.
        r=0
        g=0
        for i in range(1+order):
            num=(int(i==0)-z**(j+1)*S.binomial(v+j+1,i).expand(func=True))
            r=S.cancel((z*r+num)/(1-z))
            g+=u**i*r
        return g
    def shifted(j):
        return sum(w**i*string(j-i,2-i) for i in range(3))
    f=shifted(0)
    def D(g):
        return (1+u)*g.diff(u)
    def E(g):
        return w*g.diff(w)
    def at0(g):
        return S.cancel(g.subs({u:0,w:0}))
    for k in (1,2):
        hk=sum(w**i*(z*(1+u))**j for i in range(k+1) for j in range(k+1-i))
        L=f*hk-shifted(k)
        assert at0(L)==0 and at0(L.diff(w))==0
        assert S.cancel(at0(L.diff(u))+z*v*(1+(k-1)*z)/(1-z))==0
        if k==2:
            for (i,j),want in [((2,0),-v),((1,1),0),((0,2),2)]:
                assert at0(L.diff(u,i).diff(w,j)).subs(z,-1)==want
    A=f*D(D(f))-D(f)**2
    Q=A*E(E(f))+2*D(f)*E(f)*D(E(f))-f*D(E(f))**2-D(D(f))*E(f)**2
    U=at0(Q.diff(u).diff(w))
    T=at0(Q.diff(w,2))/2
    assert U!=0
    c=S.cancel(-T/U)
    tau=S.cancel(-at0(f*D(E(f)).diff(w)-D(f)*E(f).diff(w))/at0(A))
    assert S.cancel(tau/c-v/(3*v+8))==0
    c,tau=c.subs(z,-1),tau.subs(z,-1)
    P=v**3-14*v**2-92*v-128
    assert S.cancel(1-v*c*c/2-P/(v*(v+2)**2))==0
    r=S.cancel((2-v*c*tau)/(1-v*c*c/2))
    assert P.subs(v,18)<0<P.subs(v,20)
    for b in [1,S.Rational(2,3)]:
        assert min(S.Poly(S.cancel(P*(r-b)),v).all_coeffs())>0
    print("Lower-root bordered jet and curvature limits passed over Q(v,z)")


def pole():
    """Direct alternating-sum identities as bivariate rational functions."""
    q,r,N,C,Cp,Cpp,L,a,g=S.symbols("q r N C Cp Cpp L a g")
    # q^N r^(i-j) picks the weight of Y^i Z^j at the test point (1,-1).
    F=1/((1-q*r)*(1+q/r))
    D=lambda f:r*f.diff(r)
    even=lambda f:(f+f.subs(q,-q))/2
    odd=lambda f:(f-f.subs(q,-q))/2
    def gf(poly):
        y=0
        for t in S.Poly(poly,N).all_coeffs():
            y=q*S.diff(y,q)+t/(1-q)
        return y
    assert S.cancel(even(D(D(F)).subs(r,1)-gf(N*(N+2))))==0
    assert S.cancel(odd(D(F).subs(r,1)-gf(N+1)))==0
    V=q*F.diff(q)+D(F)
    P=(N+1)*((N+1)**2-3)/2
    assert S.cancel(odd((D(D(V))/2).subs(r,1)-gf(P)))==0
    Q=2*a*L*C*N*(N+1)+a*a*Cp*(N*N-1)-a*a*Cpp*(N+1)*(N+3)
    R=8*a*a*g+4*a*L*L
    eq=(Cp-(N+3)*Cpp/(N-1))/(C*L)-4*g*((N+1)**2-3)/(L*L*(N-1))-2*(N+2)/a
    assert S.cancel(Q-P*C*R/L-a*a*C*L*(N*N-1)*eq)==0
    print("Upper-root all-index alternating sums and pole equations passed")


def determinant(k,N):
    """Use integral Freudenthal weights and a full unscaled 4x4 Hessian.
    No character or Schur formula enters the determinant construction.
    The opposite side is the predicted degree N or N+1 term of the pivot.
    """
    lam=(1,0,N-1,0)
    order=N+int(N%2)
    _,_,weights=freudenthal(k,None,None,order,lam=lam,charged=2)
    h=2//k
    C=cartan(k)
    ax,ay,az,a=C.inv()*S.Matrix(lam)
    y=S.Integer(2)
    x=-1/(1+y)  # exact point of 1+x+xy=0
    def complete(n):
        return sum(x**(i+j)*y**j for i in range(n+1) for j in range(n+1-i))
    def F(i,j):
        return (complete(i+j)*complete(j)-complete(i+j+1)*complete(j-1))/x**j
    B=-S.Integer(1)
    Xyy=-y/(1+y)**2
    c=F(1,h*N)/B
    A=0
    if N%2==0:
        R=a*a*c*N*(N+2)
    else:
        cp=F(1,h*(N+1))/B
        cpp=(k==1)*y*F(2,h*(N+1)-2)/B
        roots=positive(C)
        L=sum(x**i*y**j for i,j,l,r in roots if l==1 and r==0)
        g=sum((x**i*y**j)**(2//l)*l/2 for i,j,l,r in roots if l in (1,2) and r==0)
        A=c*(N+1)*((N+1)**2-3)/(2*L)
        R=(2*a*L*c*N*(N+1)+a*a*cp*(N*N-1)-a*a*cpp*(N+1)*(N+3)
           -A*(8*a*a*g+4*a*L*L))
    assert R
    want=-B**4*Xyy*R
    # Coordinates on the exact test arc are x*(1+A*eps^(N-1)),y,eps,-eps.
    M=[[[0]*(order+1) for _ in range(4)] for _ in range(4)]
    for (i,j,l,r),coef in weights.items():
        vec=(i-ax,j-ay,l-r-a,r-a)
        for t in range(1+min(i,(order-l)//(N-1))):
            b=coef*x**i*y**j*(-1)**r*comb(i,t)*A**t
            for u in range(4):
                for v in range(4):
                    M[u][v][l+t*(N-1)]+=b*vec[u]*vec[v]
    det=[0]*(order+1)
    for perm in permutations(range(4)):
        sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        p=[sign]+[0]*order
        for i,j in enumerate(perm):
            p=[sum(p[t]*M[i][j][s-t] for t in range(s+1)) for s in range(order+1)]
        det=[u+v for u,v in zip(det,p)]
    assert not any(det[:-1]) and det[-1]==want,(k,N,det,want)
    print("Upper-root full Freudenthal determinant matched over Q, k,N =",k,N,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k in (1,2):
        weyl(k)
    lower()
    pole()
    for k,N in product((1,2),(2,3,5)):
        determinant(k,N)
