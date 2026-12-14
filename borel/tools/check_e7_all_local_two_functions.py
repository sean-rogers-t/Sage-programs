"""Exact nonseparation obstruction in E7_ALL_LOCAL_D.md, section 4."""
import sympy as sp
from check_e7_all_local import A, I
def simple(i):return sp.eye(7).col(i-1)
C=2*A.inv()
h=simple(2)+3*simple(7)
l=A*h/2
assert list(l)==[5,8,10,15,12,9,6]
v0={sp.ImmutableMatrix(h):sp.eye(7)}
x=list(v0)
for u in x:
    for i in I:
        if u[i-1]<=0:continue
        R=sp.eye(7)-C.col(i-1)*simple(i).T
        v=sp.ImmutableMatrix(R*u)
        if v not in v0:v0[v]=R*v0[u];x.append(v)
eta=next(z for z in x if list(z[:5])==[0,0,0,1,3] and list((A*z)[5:])==[6,4])
w=v0[eta]
a=w.T*simple(7)
b=w.inv()*(6*simple(6)-9*simple(7))
assert list(a)==[1,1,2,2,1,0,0] and list(b)==[0,-3,-3,0,0,6,0]
q=[sp.ImmutableMatrix(simple(1))]
for r in q:
    for i,t in enumerate(C*r):
        if t:
            p=sp.ImmutableMatrix(r-t*simple(i+1))
            if p not in q:q.append(p)
L=[r for r in q if r[1]+r[6]==1]
M=lambda c:sum((r*r.T*c[j] for j,r in enumerate(L)),sp.zeros(7))
t=[64/sp.Integer(20) if r[1] else -sp.Integer(36)/6 for r in L]
J=M(t)
Z=J.inv()*l
assert len(q)==126 and len(L)==26 and l.dot(Z)==0 and a.dot(Z)==sp.Rational(1,8)
V=-J.inv()*M([c*r.dot(Z) for c,r in zip(t,L)])
F=sp.Matrix.vstack(l.T,l.T*V,a.T*V,b.T*J)
assert F.rank()==4
print('Uniform reciprocal fold test',F, F.rank())
