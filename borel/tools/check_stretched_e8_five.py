"""Exact checks for the final E8 fundamental stretch, node five."""

from collections import Counter
from functools import lru_cache
from itertools import combinations,product

from sage.all import (
    CartanMatrix,CyclotomicField,PolynomialRing,QQ,RootSystem,
    jacobian,matrix,prod,vector,
)
from check_stretched_exceptional import fundamental_gram


def jets():
    G,weights,_,character = fundamental_gram(7,True,selected={4})
    G = matrix([G[j] for j in range(7)])
    R = G.base_ring()
    J = jacobian(G.row(4),R.gens())
    I = R.ideal(list(G.row(4))+[R.gen(4),J.trace(),(J**2).trace()])
    assert I.dimension()==0
    Z = I+R.ideal((J*G).list())
    assert Z.radical().vector_space_dimension()==3
    C = CartanMatrix("E7")
    M = C.inverse()
    A = RootSystem("E7").ambient_space()
    roots = [tuple(int(r.scalar(A.simple_roots()[i+1])) for i in range(7))
             for r in A.roots()]
    highest = [2,2,3,4,3,2,1]

    def charges(v):
        return tuple(sum(int(2*y)*a for y,a in zip(row,v)) for row in M)

    x = R.gens()
    e = lambda i:tuple(int(i==j) for j in range(7))
    add = lambda a,b:tuple(u+v for u,v in zip(e(a),e(b)))
    F = x[0]*x[5]-x[6]**2+x[3]+x[5]+1
    assert x[4]*x[6]-character(add(4,6))==F
    for kind in ("scalar","pair","central"):
        if kind=="scalar":
            K=CyclotomicField(4)
            phase=lambda a:K.gen()**a[1]
            point=(-7,0,-35,350,0,27,0)
            blocks=[[0,1,3,4,5,6,7]]
            center=lambda a:[]
        elif kind=="pair":
            K0=CyclotomicField(4)
            L=PolynomialRing(K0,"w")
            w=L.gen()
            K=L.quotient((w**16+4*w**8+1).factor()[0][0],"r")
            phase=lambda a:K(K0.gen()**a[1])*K.gen()**(4*a[1]-2*a[3])
            point=(-1,0,25,-10,0,-9,0)
            blocks=[[0,1,3],[5,6,7]]
            center=lambda a:[4*a[1]-2*a[3]]
        else:
            K=CyclotomicField(12)
            phase=lambda a:K.gen()**(a[3]+a[6])
            point=(2,0,1,-1,0,0,0)
            blocks=[[1,3],[2],[5,6]]
            center=lambda a:[a[3],a[6]]
        assert all(not f(*point) for f in Z.gens())
        assert F(*point)=={"scalar":189,"pair":-9,"central":0}[kind]
        stabilizing={r for r in roots if phase(charges(r))==1}
        alpha=[-sum((highest[j]*C.row(j) for j in range(7)))]+C.rows()
        assert len(stabilizing)==sum(len(B)*(len(B)+1) for B in blocks)
        for B in blocks:
            for j in range(len(B)):
                for k in range(j,len(B)):
                    assert tuple(sum(alpha[t] for t in B[j:k+1])) in stabilizing

        @lru_cache(None)
        def terms(i):
            data=[]
            for v,b in weights(i).items():
                a=charges(v)
                neg=-sum(j*t for j,t in zip(v,highest))
                data.append(((neg,*v,*center(a)),b*phase(a)))
            return data

        def moment(i,*idx):
            return sum(b*prod(v[j] for j in idx) for v,b in terms(i))

        assert tuple(moment(i) for i in range(7))==point
        for B in blocks:
            j=B[0]
            assert not moment(4,j,j)
            if len(B)>1:
                assert moment(4,j,j,B[1])
            if kind=="pair":
                assert moment(4,j,j,8)
        if kind=="pair":
            assert all(not moment(4,*([8]*j)) for j in [1,2,3])
        if kind=="central":
            i=K.gen()**3
            for p in [8,9]:
                assert not moment(4,p)
                for q in [8,9]:
                    assert not moment(4,p,q)
            for B,coeff in zip(blocks,[(576,144),(-432,-216),(0,144)]):
                j=B[0]
                if len(B)>1:
                    assert -i*moment(4,j,j,B[1])==-72
                assert tuple(-i*moment(4,j,j,b) for b in [8,9])==coeff
            assert tuple(-i*moment(4,*([8]*(3-b)+[9]*b)) for b in range(4))==(
                -63936,-19872,-6912,-3456)
            P=character(add(4,5))
            assert not P(*point) and not character(add(4,6))(*point)
            assert -character(add(4,4))(*point)==1
            for j,goal in [(8,-36),(9,-18)]:
                assert sum(P.derivative(x[t])(*point)*i*moment(t,j)
                           for t in range(7))==goal
                assert not sum(F.derivative(x[t])(*point)*moment(t,j) for t in range(7))
            for j,k,goal in [(1,1,-12),(2,2,24),(5,5,-12),(8,8,1440),
                             (8,9,576),(9,9,288)]:
                val=sum(F.derivative(x[t])(*point)*moment(t,j,k) for t in range(7))
                val+=sum(F.derivative(x[t]).derivative(x[s])(*point)
                         *moment(t,j)*moment(s,k) for t,s in product(range(7),repeat=2))
                assert -val==goal
        print(kind,"jets passed.",flush=True)


def stationary():
    # A2 block elimination in root coordinates.
    S=PolynomialRing(QQ,names=("q","a","b","k","t","N"),order="lex")
    q,a,b,k,t,N=S.gens()
    f=a*a-a*b+b*b
    g=-36*a*b*(a-b)+k*f
    pol=[]
    for P in [S.one(),(2*a-b)*(a+b),(2*a-b)*(a+b)*(2*b-a)]:
        I=S.ideal([f-N,q*P-1,g.derivative(a)*P+t*P.derivative(a),
                   g.derivative(b)*P+t*P.derivative(b)])
        pol.append(next(f for f in I.groebner_basis()
                        if not any(v in f.variables() for v in [a,b,q])))
        assert pol[-1].degree(N) in (2,6)
    R=PolynomialRing(QQ,names=("z","w","t","q"))
    z,w,t,q=R.gens()
    C0=-10656*z**3-9936*z*z*w-3456*z*w*w-576*w**3
    Q=720*z*z+576*z*w+144*w*w
    L=-36*z-18*w
    C=C0+Q+L+1
    K=[288*z+72*w-6,-216*z-108*w+12,72*w-6]
    B=matrix(QQ,[[k.derivative(v) for k in K] for v in (z,w)]+[[-6,12,-6]])
    H=jacobian([C.derivative(v) for v in (z,w)],(z,w))
    assert R.ideal(H.list()).dimension()==-1
    for i,j,k in product(range(3),range(2),range(3)):
        if i>k:
            continue  # The two A2 blocks interchange by z -> -z and w -> w+4z.
        p=[0,2,3][i]+j+[0,2,3][k]
        X,Y,Z=B.inverse()*vector([-C.derivative(z),-C.derivative(w),(3+p)*t-Q-2*L-3])
        eq=[q*t-1,2*K[1]*Y+j*t,pol[i](0,0,0,K[0],t,X),pol[k](0,0,0,K[2],t,Z)]
        assert R.ideal(eq).dimension()<=0
        print("Stationary projection finite",i,j,k,flush=True)

    # At a general projected normal, the limiting affine Hessian equation
    # fixes x if u=1, but that x is not stationary. Test a central vector.
    R=PolynomialRing(QQ,names=("a","b","h","d","e","z","w"))
    a,b,h,d,e,z,w=R.gens()
    N=lambda a,b:a*a-a*b+b*b
    top=-36*a*b*(a-b)-36*d*e*(d-e)+(288*z+72*w)*N(a,b)
    top-= (216*z+108*w)*h*h
    top+=72*w*N(d,e)+C0(z,w,0,0)
    quad=-6*N(a,b)+12*h*h-6*N(d,e)+Q(z,w,0,0)
    full=top+quad-36*z-18*w+1
    grad=lambda f:vector([f.derivative(x) for x in R.gens()])
    hess=lambda f:jacobian(grad(f),R.gens())
    v=vector(QQ,[0]*5+[1,2])
    A=matrix(QQ,hess(top).apply_map(lambda f:f(*v)))
    y=A.solve_right(-matrix(QQ,hess(quad))*v)
    assert any(f(*y) for f in grad(full))
    print("Normal contraction passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    jets()
    stationary()
