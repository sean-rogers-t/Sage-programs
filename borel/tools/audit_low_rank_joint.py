"""Independent finite tests for the joint claims in ranks 1 and 2.
Use sage -python. The uniform proofs do not rely on these samples.
"""
from sage.all import QQ, GF, PolynomialRing, WeylCharacterRing, matrix, vector, prod


def rank_one():
    R=PolynomialRing(QQ,'u')
    u=R.gen()
    S=PolynomialRing(R,'z')
    z=S.gen()
    for n in range(1,18):
        val=sum((n-2*j)*z**(2*n-2*j) for j in range(n+1))*QQ(3)/(n*(n+1)*(n+2))
        crit=z*val.derivative()-n*val
        out=R(crit.resultant(val-u*z**n))
        assert out.degree()==2*n
        # Coefficients of the squared imaginary target.
        assert all(out[j]==0 for j in range(1,2*n,2))
        f=sum(out[2*j]*(-u)**j for j in range(n+1))
        if n%2:
            g=u-(QQ(3)/(n*(n+2)))**2
            assert f%g==0
            f=f//g
            assert not f%g==0
        if n>1:
            assert any(0<x<(QQ(3)/(n*n-1))**2 for x,_ in f.roots(ring=AA))
    print("SL2 independent critical resultants through weight 17")


def rank_two(typ,labels):
    # Fundamental-weight coordinates, log directions dual to them.
    W=WeylCharacterRing(typ+'2',style='coroots')
    weights=W.fundamental_weights()
    G=GF(65521)
    R=PolynomialRing(G,names=('x','y','X','Y'))
    x,y,X,Y=R.gens()
    cor=W.space().simple_coroots()
    all_values=[]
    for a,b in labels:
        T=matrix(G,2,2)
        H=matrix(R,2,2)
        F=vector(R,[0,0])
        for mu,m in W(a*weights[1]+b*weights[2]).weight_multiplicities().items():
            i,j=[int(mu.inner_product(cor[k])) for k in (1,2)]
            term=m*prod(z**max(d,0) for z,d in zip((x,y,X,Y),(i,j,-i,-j)))
            v=vector(G,[i,j])
            T+=m*v.column()*v.row()
            H+=term*matrix(R,v.column()*v.row())
            F+=term*vector(R,v)
        # Restore the actual trace normalization before intersecting the
        # same line in the simple-coroot basis for every representation.
        f,g=matrix(R,T.inverse())*F
        I=R.ideal([x*X-1,y*Y-1,H.det(),g-13*f-7])
        basis=list(I.normal_basis())
        assert basis
        A=matrix(G,[[p.monomial_coefficient(w) for w in basis]
                    for p in (I.reduce(f*u) for u in basis)])
        p=A.charpoly().radical()
        assert p.degree()>0
        for q in all_values:
            assert p.gcd(q).degree()==0,(typ,a,b)
        all_values.append(p)
    print(typ,labels,"pairwise disjoint critical supports on test line modulo 65521",
          [p.degree() for p in all_values])


if __name__=='__main__':
    from sage.all import AA
    rank_one()
    rank_two("A",[(1,0),(0,1),(2,0),(0,2),(1,1),(2,1),(1,2)])
    rank_two("C",[(1,0),(0,1),(2,0),(1,1),(0,2),(3,0)])
    rank_two("G",[(1,0),(0,1),(2,0)])
