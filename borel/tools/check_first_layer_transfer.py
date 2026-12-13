"""Check the residual representations and critical determinant widths.

Uses only positive E roots and rational row reduction. In Cauchy-Binet
every nonzero determinant coefficient is a positive square. A single
basis and its reflection therefore certify the width lower bound.
"""

from fractions import Fraction as F
from math import factorial

from check_adjacent_active_single_fold import cartan, solve
from check_chain_single_fold import dot, positive, components


def independent(rows):
    basis = {}
    for w,x in rows:
        y=list(x)
        for i,b in sorted(basis.items()):
            c=y[i]
            y=[u-c*v for u,v in zip(y,b)]
        pivot=next((i for i,a in enumerate(y) if a),None)
        if pivot is not None:
            basis[pivot]=[u/y[pivot] for u in y]
            yield w,x


def representation(I, nbr, attach):
    branch=[i for i in I if len(nbr[i]&I)==3]
    if not branch:
        ends=[i for i in I if len(nbr[i]&I)==1]
        todo={attach}
        seen={attach}
        k=1
        while not todo.intersection(ends):
            todo=set.union(*(nbr[i] for i in todo)) & (I-seen)
            seen|=todo
            k+=1
        n=len(I)+1
        return f"A{n-1} exterior {k}",factorial(n)//(factorial(k)*factorial(n-k))
    b,=branch
    arms=list(components(I-{b},nbr))
    length=sorted(map(len,arms))
    assert len(nbr[attach]&I)==1
    if length[:2]==[1,1]:
        assert attach in nbr[b]
        return f"D{len(I)} half-spin",2**(len(I)-1)
    assert len(next(a for a in arms if attach in a))==max(length)
    return {(1,2,2):("E6 minuscule",27),(1,2,3):("E7 minuscule",56)}[tuple(length)]


def check(n):
    C=cartan('E',n)
    roots=positive(C)
    nbr=[{i for i,b in enumerate(row) if b<0} for row in C]
    for j in range(n):
        if len(nbr[j])!=1:
            continue
        attach,=nbr[j]
        I=set(range(n))-{j}
        label,size=representation(I,nbr,attach)
        layer=[b for b in roots if b[j]==1]
        assert len(layer)==size
        center=[F(sum(b[i] for b in layer),size) for i in range(n)]
        assert all(dot(C[i],center) == 0 for i in I)
        a=solve(C,[int(i==j) for i in range(n)])
        assert center==[x/a[j] for x in a]
        J=sorted([(dot(C[attach],b),tuple(x-y for x,y in zip(b,center)))
                  for b in layer],reverse=True)
        assert {w for w,_ in J}=={-1,0,1}
        witness=list(independent(J))
        assert len(witness)==n-1
        width=2*sum(w for w,_ in witness)
        assert width>2
        print(f"E{n} node {j+1}: {label} ({size}), widths 2 and {width}, "
              f"root-parallel {any([F(x,b[j]) for x in b]==center for b in roots if b[j])}")


if __name__=='__main__':
    for n in (6,7,8):
        check(n)


