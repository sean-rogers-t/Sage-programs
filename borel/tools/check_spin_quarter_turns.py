"""Integral fixed torus and real-character checks. Python 3 and SymPy."""

import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def check(n, typ, sign=1):
    k = n-2
    J = s.Matrix([[0,-1],[1,0]])
    swap = s.Matrix([[0,1],[1,0]])
    w = s.diag(s.eye(2), *([swap]*(k//2)))
    turns = []
    for i in range(k//2):
        u = s.eye(n)
        u[2+2*i:4+2*i,2+2*i:4+2*i] = J
        turns.append(u)
    gens = turns if typ=="B" else [u*v for u in turns for v in turns]
    # All squares together leave just the first two coordinates fixed.
    I = s.eye(n)
    assert s.Matrix.vstack(*(g**2-I for g in gens)).nullspace() == [I[:,0], I[:,1]]
    assert all(w*g*w==g.inv() for g in gens)
    if typ=="D":
        assert all(sum(1 for a in g if a<0)%2==0 for g in gens)
    # Span the effective lattice by the root lattice and one spin weight.
    root = [I[:,i]-I[:,i+1] for i in range(n-1)]
    root += [I[:,n-1] if typ=="B" else I[:,n-1]+I[:,n-2]]
    spin = s.Matrix([1]*(n-1)+[sign])/2
    A = s.Matrix.hstack(*[(g-I)*m for g in gens for m in root+[spin]])
    assert A[:2,:] == s.zeros(2,A.cols)
    assert all(a.is_integer for a in A)
    smith = smith_normal_form(A[2:,:],domain=s.ZZ)
    assert [abs(smith[i,i]) for i in range(k)] == [1]*(k-1)+[1 if typ=="B" else 2]
    if typ=="D":
        assert all(sum(A[:,j])%2==0 for j in range(A.cols))
    print(typ,n,sign,"verified")


if __name__ == "__main__":
    for n in range(4,15,2):
        check(n,"B")
        if n>=6:
            for sign in [1,-1]:
                check(n,"D",sign)
    # Strict B4 with all shifted coordinates even. The older mixed-row
    # test fails since the first unsigned and signed rows coincide.
    lam = s.Matrix([9,7,5,3])/2
    E = lam+s.Matrix([7,5,3,1])/2
    assert list(E)==[8,6,4,2]
    M = s.Matrix([[1,1,1],[(-1)**x for x in E[1:]],[(-1)**x*x**2 for x in E[1:]]])
    assert M.det()==0
