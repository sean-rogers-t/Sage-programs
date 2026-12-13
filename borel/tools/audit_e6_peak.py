"""Folding, paired root lifts and rational compact-peak checks for E6."""
from itertools import product

from sage.all import QQ, RootSystem, CartanMatrix, matrix, vector

from audit_e8_peak import q,t,positive


def run():
    a,b,c,d=map(q,['2.875','13.967','81.32','765'])
    u,v,h=map(q,['1.08','1.91','.60'])
    assert 1-q('2.925')/6+q('13.20')/120-q('91.8')/5040>h
    assert a-u*u*b/6>0 and 1-u*u*q('2.925')/6>0
    positive(-(1-a*t**2/2+b*t**4/24-c*t**6/720+d*t**8/40320),u,'1.5')
    positive(h-(t-a*t**3/6+b*t**5/120-q('.87')*c*t**7/5040+d*t**9/725760),'1.5',v)
    assert v/4<h and q('1.08')<h*(v-v**3/72)
    assert q('1.60')**2<h*h*12
    # Bounds on two nontrivial normalized SU2 factors.
    assert q('1.08')+q('1.415')/3<q('1.60')
    assert 4*q('1.08')/3<q('1.60') and q('1.08')*q('1.415')<q('1.60')
    C=matrix(QQ,CartanMatrix('E6'))
    D=matrix(QQ,[[1 if i==j else 0 for j in range(6)] for i in (5,1,4,3,2,0)])
    assert D*C*D==C
    f=matrix(QQ,[[0,1,-1,0],[0,0,1,-1],[0,0,0,1],[1,-1,-1,-1]])
    f[3,:]=f[3,:]/2
    B=matrix(QQ,[f[i] for i in (3,0,2,1,2,3)])
    assert B*B.transpose()==C*(1+D)/2
    aa=C.inverse()*vector(QQ,[1,0,0,0,0,1])
    assert aa*B==vector(QQ,[2,0,0,0]) and aa*C*aa==4
    roots=[vector(QQ,r.to_vector()) for r in RootSystem('E6').root_lattice().roots()]
    groups={}
    for r in roots:
        groups.setdefault(tuple(r*B),[]).append(r)
    assert len(groups)==48
    for key,rs in groups.items():
        if sum(b*b for b in key)==2:
            assert len(rs)==1 and D*rs[0]==rs[0]
        else:
            assert len(rs)==2 and D*rs[0]==rs[1] and rs[0]*C*rs[1]==0
    assert all(tuple(QQ(s)/2 for s in (1,)+tail) in groups
               for tail in product((-1,1),repeat=3))
    print("PASS E6 folding of all 72 roots, orthogonal lifts and compact inequalities")


if __name__=="__main__":
    run()
