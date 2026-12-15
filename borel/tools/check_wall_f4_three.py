"""Local crossing tests at a single inactive node of F4."""
from check_wall_f4_transition import *
from itertools import combinations
from random import Random

CASES=[(2,1,3),(1,2,0),(1,0,2),(2,3,1)]  # i,j,inactive


def inverse(H):
    d=pow(det(H),-1,p)
    return [[d*(-1)**(i+j)*det([row[:i]+row[i+1:] for row in H[:j]+H[j+1:]])%p
             for j in range(len(H))] for i in range(len(H))]


def mv(H,v):
    return [dot(row,v) for row in H]


def coord(i,b):
    return i-int(i>b)


def prepare(i,j,b):
    cut=lambda v:v[:b]+v[b+1:]
    R0=[cut(v) for v in R if any(cut(v))]
    assert len(R0)==23
    I=coord(i,b)
    J=coord(j,b)
    e=[int(m==I) for m in range(3)]
    return R0,I,J,e


def values(data,y):
    R0,I,J,e=data
    W,g,H=moment(R0,y)
    U=inverse(H)
    L=[(a-v*pow(y[I],-1,p))%p for a,v in zip(g,e)]
    V=mv(U,L)
    nu=dot(V,L)
    tr=(nu*U[I][I]-V[I]**2)%p
    return W,g,H,U,L,V,nu,tr


def crossing(data):
    R0,I,J,e=data
    found={}
    rng=Random(478)
    for trial in range(13000):
        y=[1,rng.randrange(p),rng.randrange(p)]
        try:W,g,H,U,L,V,nu,tr=values(data,y)
        except ValueError:continue
        for k,u in enumerate((nu,tr)):
            if k in found or u:continue
            if k==0 and not V[I]:continue
            if k==1 and (not nu or not L[3-I-J]):continue
            # Differentiate the unnormalized rational functions in y.
            for d in range(3):
                dg=[sum(w[d]*w[j] for w in W)%p for j in range(3)]
                dh=[[(dg[a]*g[c]+g[a]*dg[c]-2*sum(w[d]*w[a]*w[c] for w in W))%p
                     for c in range(3)] for a in range(3)]
                dl=[(v+e[a]*e[d]*pow(y[I],-2,p))%p for a,v in enumerate(dg)]
                dv=mv(U,[u-v for u,v in zip(dl,mv(dh,V))])
                dn=(dot(dl,V)+dot(L,dv))%p
                dc=-dot(U[I],mv(dh,U[I]))
                dt=(dn*U[I][I]+nu*dc-2*V[I]*dv[I])%p
                if (dn,dt)[k]:
                    found[k]=(y,d)
                    break
        if len(found)==2:return found
    raise AssertionError(found)


def reduced(i,j,b):
    data=prepare(i,j,b)
    _,I,J,e=data
    c=-A[j][i]
    h=[v+c*int(q==J) for q,v in enumerate(e)]
    rng=Random(76)
    z=S.Symbol('z')
    gcd=None
    simple=third=False
    for trial in range(1200):
        y=[1,rng.randrange(p),rng.randrange(p)]
        try:W,g,H,U,_,_,_,_=values(data,y)
        except ValueError:continue
        # The non-scalar factor after canceling the square of the linear form.
        P=S.Matrix(e)-z*S.Matrix(h)
        D=(P.T*S.Matrix(y))[0]
        L=D*S.Matrix(g)-P
        f=S.Poly(2*D**2-(L.T*S.Matrix(U)*L)[0],z,modulus=p)
        gcd=f if gcd is None else gcd.gcd(f)
        if f.degree()!=2 or not f.nth(0) or not f.is_sqf:continue
        if f.eval(int(y[I])*pow(dot(h,y),-1,p))%p==0:continue
        simple=True
        for a,_ in f.factor_list()[1]:
            if a.degree()!=1:continue
            u=-int(a.monic().nth(0))%p
            v=[(l-u*r)%p for l,r in zip(e,h)]
            d=dot(v,y)
            n=mv(U,[(d*q-t)%p for q,t in zip(g,v)])
            assert any(n)
            assert (d*dot(g,n)+dot(v,n))%p==0
            if (d*cubic(W,n)+3*dot(v,n)*dot(n,mv(H,n)))%p:
                third=True
        if simple and third and gcd.degree()==0:return
    raise AssertionError((simple,third,gcd))


def jet_and_square(i,j,b):
    k=next(m for m in range(4) if m not in (i,j,b))
    I=[i,j,k]
    tau=S.Matrix(A).inv()[:,I]
    y=[2,3,5,7]
    z=S.Matrix(y)
    matrices=[]
    for w in [[],[i],[j],[k]]:
        H=moment(B(I,w),y)[2]
        T=S.Matrix.hstack(*[S.Matrix(act(list(tau[:,d]),w)) for d in range(3)])
        V=S.Matrix(inverse(H))*T
        matrices.append((V*z[0]-z*V[0,:])[1:,:])
    D=S.Matrix.vstack(*[m-matrices[0] for m in matrices[1:]])
    assert any(int(D[list(r),:].det())%p for r in combinations(range(D.rows),3))
    if b in (0,3):return
    # det(P H+g l^t+l g^t)/P^2 as a ternary quadratic.
    g,H=moment(R,y)[1:]
    L=S.Matrix(S.symbols("v:3"))
    G=S.Matrix(g)
    E=S.eye(4)[:,[b,i,k]]
    v=E*L
    t=(z.T*v)[0]
    U=S.Matrix(inverse(H))
    Q=S.expand((t+(G.T*U*v)[0])**2-(G.T*U*G)[0]*(v.T*U*v)[0])
    M=S.hessian(Q,list(L))
    assert int(M.det())%p and int(M[2,2])%p


if __name__=='__main__':
    warnings.simplefilter('ignore',category=DeprecationWarning)
    for case in CASES:
        print(case,crossing(prepare(*case)),flush=True)
        reduced(*case)
        jet_and_square(*case)

