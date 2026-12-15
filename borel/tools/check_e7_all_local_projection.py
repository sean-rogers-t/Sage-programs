"""E7 equal-height projections. Exact tests on whole labeling cones."""
import sympy as sp
from itertools import combinations
from check_e7_all_local_d_review import (
    I, sets, N, G, A, digits, mixed, comps, budget, projected, dominant,
)


def recs():
 for C in sets(I,3):
  if C==I:continue
  for S in sets(I,2):
   if not mixed(S): continue
   active=[T for T in comps(C) if T&S]
   if not active or any(max(len(N[i]&T) for i in T)>2 or len(T&S)>1 or len(N[next(iter(T&S))]&T)<2 for T in active): continue
   if not budget(S,C):continue
   assert len(active)==1 and len(I-C)>=2
   info=[]
   for i in I-C:
    if i not in S and not any(T&N[i] for T in active):continue
    factors=[T for T in comps(C) if N[i]&T]
    kl=[]
    for T in factors:
     j=next(iter(N[i]&T))
     kl.append(('a' if T&S else 'd')+str(len(T))+('i' if len(T&N[j])>1 else 'e'))
    assert (len(factors)<=2 or (digits(S),digits(C),i+1)==("16","23567",4))
    assert all("d" not in k or "e" in k for k in kl)
    if len(factors)>1 or any('i' in k for k in kl):
     info.append((i+1,'+' if i in S else '-',kl))
   yield digits(S),digits(C),info

def act(ss,cc):
 S,C=[{int(c)-1 for c in t} for t in (ss,cc)]
 C=set.union(*[T for T in comps(C) if T&S]);return ss,digits(C)


def rectangles():
    inventory=list(recs())
    assert len(inventory)==62
    direct=[(s,c,h) for s,c,h in inventory if h]
    assert len(direct)==37
    reduced=sorted(set(act(ss,cc) for ss,cc,info in direct))
    assert len(reduced)==28
    rows={pair:projected(*pair) for pair in reduced}
    survivors={(s,c) for s,c,h in direct if rows[act(s,c)]}
    assert len(survivors)==15
    final=[]
    for s,c,h in direct:
        if not rows[act(s,c)]:
            continue
        assert len(h)==1
        j,sign,attachments=h[0]
        assert sign=='-'
        if all('e' in t for t in attachments):
            assert len(attachments)==2
            continue
        for lab,scalar,mom in rows[act(s,c)]:
            S=[int(i)-1 for i in s]
            W=G[:,S]*sp.Matrix(lab)
            excess=sum(W[i] for i in I if str(i+1) not in c)-sum(W[i] for i in S)
            if excess<=0:
                assert excess==0 and s=='57' and c=='3456'
                continue
            f=lab[S.index(next(i for i in S if str(i+1) in c))]
            final.append((s,c,j,tuple(x/f for x in mom)))
    assert sorted(final)==sorted([
        ('47','234',5,(2,4,6)),('47','2346',5,(2,4,6)),
        ('467','234',5,(8,2,10)),('47','1345',2,(3,12,3,3)),
        ('36','12347',5,(2,8,4,0)),('36','12347',5,(0,4,8,0)),
        ('37','1234',5,(2,0,0,10)),('37','1234',5,(0,0,0,24)),
        ('37','12346',5,(2,0,0,10)),('37','12346',5,(0,0,0,24)),
        ('16','24567',3,(2,4,2,0,0))])
    print('Rectangle inventory',len(inventory),len(direct),len(reduced),len(survivors),len(final))


def two_labels():
    for S,C in [((4,6),(3,4,5,6)),((0,4,6),(3,4,5,6))]:
        R=[0,1,2]
        E=G.extract(R,S)
        families=[]
        x=sp.Symbol("x")
        for M in dominant(S,C):
            if sum(bool(any(row)) for row in M[3:])>2:
                continue
            B=sp.Matrix([[sum(A[i][k]*M[k][j] for k in I)
                          for j in range(len(S))] for i in R])
            if min(max(row) for row in B.tolist()+(E-B).tolist())<=0:
                continue
            if len(S)==2:
                K=sp.Matrix.vstack(*[B[i,:]*E[0,0]-B[0,:]*E[i,0] for i in (1,2)])
                Z=K.nullspace()
                if len(Z)==2:
                    families.append((B[0,0],B[0,1],M[3:]))
                elif Z and min(Z[0])>0:
                    c=(B*Z[0])[0]/(E*Z[0])[0]
                    assert not 0<c<1
            else:
                for i,j in combinations(R,2):
                    z=B[i,:].T*E[j,:]-B[j,:].T*E[i,:]
                    z+=z.T
                    if (min(z)>=0 and max(z)>0) or (max(z)<=0 and min(z)<0):
                        break
                else:
                    K=B-x*E
                    p=sp.Poly(K.det(),x)
                    assert not p.is_zero
                    for c in sp.polys.polytools.ground_roots(p):
                        if not 0<c<1:
                            continue
                        L=K.subs(x,c).nullspace()
                        assert len(L)==1 and min(L[0])<=0
        assert families==[]
    print("No nonvertex three-site moment on either two-label support")


def fold():
    def e(j):
        return sp.eye(7).col(j-1)
    C=2*G.inv()
    h=2*e(1)+e(6)
    eta=sp.Matrix([1,1,-4,2,1,0,0])
    w=sp.eye(7)
    while min(w*eta)<0:
        i=next(j for j,a in enumerate(w*eta) if a<0)
        w=(sp.eye(7)-C.col(i)*e(i+1).T)*w
    assert w*eta==h
    a=w.inv().T*e(1)
    b=w*(10*e(1)-6*e(3))
    l=G*h/2
    q=[sp.ImmutableMatrix(e(1))]
    for r in q:
        for i,t in enumerate(C*r):
            if t:
                u=sp.ImmutableMatrix(r-t*e(i+1))
                if u not in q:
                    q.append(u)
    L=[r for r in q if r[0]+r[5]==1]
    M=lambda c:sum((r*r.T*c[j] for j,r in enumerate(L)),sp.zeros(7))
    t=[l[0]**2/sum(1 for z in L if z[0]) if r[0] else
       -l[5]**2/sum(1 for z in L if z[5]) for r in L]
    J=M(t)
    Z=J.inv()*l
    assert len(q)==126 and len(L)==24 and l.dot(Z)==0 and a.dot(Z)==-sp.Rational(1,8)
    V=-J.inv()*M([c*r.dot(Z) for c,r in zip(t,L)])
    F=sp.Matrix.vstack(l.T,l.T*V,a.T*V,b.T*J)
    assert F.rank()==4
    print('Isolated arrival rank',F.rank(),list(a),list(b))


if __name__=='__main__':
    fold()
    two_labels()
    rectangles()
