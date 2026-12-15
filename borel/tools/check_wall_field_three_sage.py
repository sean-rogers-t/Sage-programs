"""Second calculation of the E three-label mirror tests.

Use Sage's Python. Prime 173, fundamental coordinates, full pencils,
direct kernel-block derivatives, and a separate rational-function solve.
Pass --discover for the search, optional rank numbers to limit the run.
"""
import sys
from collections import Counter
from itertools import combinations
from random import Random

from sage.all import (GF, QQ, AA, PolynomialRing, RootSystem, matrix, vector,
                      identity_matrix, diagonal_matrix)

p = 173
F = GF(p)
R = PolynomialRing(F, "u")
u = R.gen()
Z = PolynomialRing(QQ, "s")
K = Z.fraction_field()
s = K(Z.gen())


def setup(r):
    rs = RootSystem(["E",r])
    Q,L = rs.root_lattice(),rs.weight_lattice()
    roots = [(L(b).to_vector(),b.associated_coroot())
             for b in Q.positive_roots()]
    S = matrix(QQ,[L.simple_roots()[i].to_vector() for i in range(1,r+1)])
    return rs.cartan_type().dynkin_diagram(),L,roots,S


def orbit(L,U,word):
    V=[L.fundamental_weights()[i] for i in U]
    for j in word:
        V=[v.simple_reflection(j) for v in V]
    return V


def paths(graph,I):
    for i,j in combinations(I,2):
        q=list(graph.shortest_path(i,j))
        if set(q[1:-1])&set(I):continue
        if len(q)==2:
            for a,b in [(i,j),(j,i)]:
                for k in sorted(graph.neighbors(a)):
                    if k not in I:
                        yield (i,j),[k],[[a],[a,b],[],[b]]
        else:
            # Compute permutations carrying the original endpoints to
            # the chord and deleted corner directly by place swaps.
            n=len(q)
            words=[]
            for first,last in [(1,2),(n,n+1),(n,2)]:
                items=list(range(1,n+2))
                goal=list(range(2,n+1))
                for pos,v in sorted([(first,1),(last,n+1)]):
                    goal.insert(pos-1,v)
                word=[]
                for pos,v in enumerate(goal):
                    while items.index(v)>pos:
                        j0=items.index(v)
                        word.append(q[j0-1])
                        items[j0-1],items[j0]=items[j0],items[j0-1]
                assert items==goal
                words.append(word)
            yield (i,j),q,words


def rows(L,roots,I,word):
    V=orbit(L,I,word)
    B=matrix(QQ,[b for b,c in roots if sum(V).scalar(c)])
    T=matrix(QQ,[v.to_vector() for v in V]).transpose()
    return B,T


def data(table,I,path):
    graph,L,roots,S=table
    edge,q,words=path
    k=next(x for x in I if x not in edge)
    alpha=sum(S[i-1] for i in q)
    E=matrix(QQ,[alpha]).right_kernel_matrix().transpose()
    c=E.solve_right(S.inverse().column(k-1))
    out=[]
    for j,word in enumerate(words):
        B,T=rows(L,roots,I,word)
        B=B*E
        assert sum(not b for b in B)==int(j<2)
        T=E.transpose()*T
        out.append((matrix(QQ,[b for b in B if b]),
                    T.matrix_from_columns([I.index(i) for i in edge])))
    assert len(set(M.nrows()+int(j<2) for j,(M,t) in enumerate(out)))==1
    def lines(M):
        return Counter(tuple(b/next(v for v in b if v)) for b in M)
    multiplicities=lines(out[0][0])
    multiplicities.subtract(lines(out[1][0]))
    if 1 not in set(abs(v) for v in multiplicities.values()):return None
    T=out[0][1]-out[1][1]
    assert T.rank()==(1 if len(q)==1 else 2)
    if len(q)==1:assert T.column(0)==T.column(1)
    assert not c*T
    return out,c,E


def border(x,v):
    return vector(v.base_ring(),[x]+list(v))


def outer(a,b):
    return a.column()*b.row()


def term(B,y,pole=True):
    values=B*y
    if not all(values):return None
    U=B.__copy__()
    for i,x in enumerate(values):U.rescale_row(i,1/x)
    g=border(-int(pole),-U.transpose()*vector(y.base_ring(),[1]*U.nrows()))
    M=matrix(y.base_ring(),len(g),len(g))
    M[0,0]=int(pole)
    M[1:,1:]=U.transpose()*U
    return U,g,M+outer(g,g)


def third(U,v):
    # Coefficient of t^3 in the reciprocal product.
    a,b,c=0,0,0
    for z in U*v:
        a=a-z
        b=b-z*a
        c=c-z*b
    return 6*c


def derivative(U,g,p):
    z=U*p
    D=U.__copy__()
    for i,x in enumerate(z):D.rescale_row(i,-2*x)
    b=border(0,U.transpose()*z)
    M=outer(b,g)+outer(g,b)
    M[1:,1:]+=U.transpose()*D
    return M


def compact_rank(table,I):
    graph,L,roots,S=table
    entries=[rows(L,roots,I,w) for w in [[]]+[[i] for i in I]]
    rng=Random(1703)
    for trial in range(40):
        y=vector(F,[rng.randrange(1,p) for _ in range(len(S.rows()))])
        Q=y.row().right_kernel_matrix()
        values=[]
        for B,T in entries:
            part=term(B.change_ring(F),y)
            if part is None:break
            U,g,M=part
            g=g[1:]
            H=M[1:,1:]
            if not H.is_invertible():break
            # Differentiate the system solving for inverse times gradient.
            z=H.solve_right(g)
            def change(t):
                return Q*H.solve_right(t-(outer(g,t)+outer(t,g))*z)
            values.append(matrix(F,[change(t) for t in T.change_ring(F).columns()]))
        if len(values)==4:
            D=matrix(F,[v for W in values[1:] for v in (W-values[0]).columns()])
            if D.rank()==3:return
    raise AssertionError("shift")


def coupled(out,c,y,poles,tuned):
    (U,g,H),(V,h,L)=poles
    u=border(g[1:]*c,c)
    assert (H-L)*u==0
    N=U.nrows()+1
    e=border(1,-y/F(N))
    assert (H-L)*e==0
    D=H-L
    if D.rank()!=D.nrows()-3 or not u[0] or not u*H*u:return
    e=e-u*(e*H*u)/(u*H*u)
    if not e*H*e:return
    vectors=[v-u*(v*H*u)/(u*H*u)-e*(v*H*e)/(e*H*e)
             for v in D.right_kernel().basis()]
    w=next(z for z in vectors if z)
    if not w*H*w or w[0]:return
    if not w*(derivative(U,g,w[1:])-derivative(V,h,w[1:]))*w:return
    T=out[0][1]-out[1][1]
    cols=list(range(T.ncols())) if T.rank()==2 else [0]
    # Compute the Euler mixed coefficients from the full matrices.
    J=vector(F,len(cols))
    for sign,(_,t),G in zip([1,-1],out,[g,h]):
        for i,j in enumerate(cols):
            b=border(0,t.column(j))
            J[i]+=sign*e*(outer(G,b)+outer(b,G))*w
    if not J:return
    B=U.transpose()*U-V.transpose()*V
    n=next((z for z in B.right_kernel().basis()
            if matrix(F,[z,c]).rank()==2),None)
    if n is None or B.nullity()!=2:return
    if not n*(derivative(U,g,n)-derivative(V,h,n))[1:,1:]*n:
        # Use the log Hessian derivative, which is also the normalized
        # difference derivative on this kernel line.
        return
    if tuned:return [J]
    regular=[term(R,y,False) for R,t in out[2:]]
    if None in regular:return
    P=T.matrix_from_columns(cols)
    # At the limiting collision verify the regular off-diagonal
    # directly on the orthogonalized second kernel vector, linearly
    # clearing the remaining normalization by T(n).
    for _,j,W in regular:
        row=vector(F,len(cols))
        for k,t in enumerate(P.columns()):
            q=2*(t*y)*n-(t*n)*y
            b=border(t*n+g[1:]*q,q)
            assert not D*b
            b=b-u*(b*H*u)/(u*H*u)
            row[k]=u*W*b
        if row and n*P and y*P:return [J,n*P,y*P,row]


def witness(data,tuned,trials,isotropic=False):
    entries,c,E=data
    out=[(M.change_ring(F),T.change_ring(F)) for M,T in entries]
    c=vector(F,c)
    d=(out[0][1]-out[1][1]).rank()
    found={}
    tests=[]
    for trial in trials:
        rng=Random(9071+trial)
        y=vector(F,[rng.randrange(1,p) for _ in c])
        poles=[term(M,y) for M,T in out[:2]]
        if None in poles:continue
        (U,g,H),(V,h,L)=poles
        if not L.is_invertible():continue
        if not H.is_invertible():
            if H.rank()==H.nrows()-1 and "zero" not in found:
                w=H.right_kernel().basis()[0]
                if w*L*w and w*derivative(U,g,w[1:])*w:found["zero"]=trial
            continue
        if isotropic and len(tests)<d and (H-L).rank()==H.nrows()-2:
            a=border(g[1:]*c,c)
            e=border(1,-y/F(U.nrows()+1))
            aa=a*H*a
            if aa:
                e=e-a*(e*H*a)/aa
                if not e*H*e and a[0]:
                    dz=U*c
                    v=a[0]
                    N=U.nrows()+1
                    if N*sum(t**3 for t in dz)+v*(dz*dz):
                        rows0=[vector(F,2)]
                        for sign,(_,t),w in zip([1,-1],out,[g,h]):
                            for j in range(2):
                                b=border(0,t.column(j))
                                rows0[0][j]+=sign*e*(outer(w,b)+outer(b,w))*e
                        if rows0[0] and (not tests or matrix(F,[rows0[0],tests[0][0]]).det()):
                            tests.append(rows0)
                            found["cross"+str(len(tests))]=trial
        if not isotropic and len(tests)<d and (H-L).rank()==H.nrows()-3:
            rows0=coupled(out,c,y,poles,tuned)
            if rows0 and (not tests or all(matrix(F,[a,b]).det()
                            for a in rows0 for b in tests[0])):
                tests.append(rows0)
                found["cross"+str(len(tests))]=trial
        if all(t in found for t in ("cycle","fix","swap")):
            if len(found)==4+d:return sorted(set(found.values()))
            continue
        f=(H.change_ring(R)+u*L.change_ring(R)).det()
        f,r0=f.quo_rem((1+u)**2)
        assert not r0
        if not f(-1) or not f.is_squarefree():continue
        typ=sorted(g.degree() for g,m in f.factor())
        if typ==[f.degree()]:found.setdefault("cycle",trial)
        if [j for j in typ if j%2==0]==[2]:found.setdefault("swap",trial)
        if typ==[1,f.degree()-1]:
            x=f.roots()[0][0]
            w=(H+x*L).right_kernel().basis()[0]
            assert not w[0]
            if third(U,w[1:])+x*third(V,w[1:]):found.setdefault("fix",trial)
    return sorted(set(found.values())) if len(found)==4+d else None


def no_positive(f):
    for g in [f.numerator(),f.denominator()]:
        if not g:return False
        if any(x>0 for x,m in g.roots(ring=AA)):return False
    return True


def tune(table,I,path,data):
    _,q,words=path
    if len(q)==1:return False
    entries,c,E=data
    S=table[-1]
    w=vector(K,[(j+6)*(len(c)+3)*(s+1) for j in range(len(c)+1)])
    w[q[0]-1]=s
    w[q[-1]-1]=1
    for i,j in enumerate(q[2:-1]):w[j-1]=(3+i)*(s+1)
    w[q[1]-1]=-sum(w[j-1] for j in q if j!=q[1])
    y=E.change_ring(K).solve_right(S.change_ring(K).solve_right(w))
    (P,T),(Q,V),(A,W)=entries
    v=vector(K,[s,1])
    b=(T-V)*v
    assert not b*y
    for H in [P,Q,A]:
        if not all(no_positive(t) for t in set(H*y)):return False
    (_,g,M),(_,h,N),(_,f,L)=[term(H.change_ring(K),y,pole)
                              for H,pole in [(P,True),(Q,True),(A,False)]]
    c=vector(K,c)
    if not no_positive(g[1:]*c):return False
    # Border the unrestricted tangential log Hessian difference by
    # a dual row to the common null vector. Solve the bordered system.
    B=M[1:,1:]-N[1:,1:]-outer(g[1:],g[1:])+outer(h[1:],h[1:])
    assert not B*c
    C=B.augment(c.column()).stack(border_last(c,0).row())
    if not no_positive(C.det()):return False
    x=C.solve_right(border_last(b,0))[:-1]
    return no_positive((f[1:]-g[1:])*x-((W-T)*v)*y)


def border_last(v,a):
    return vector(v.base_ring(),list(v)+[a])


WITNESSES={
(6,2,3,5):[(2, True, [0, 2, 8, 172, 201, 542])],
(6, 1, 2, 3):[(0, False, [0, 3, 7, 158, 188]), (1, False, [0, 1, 10, 47, 57, 194])],
(6, 1, 2, 4):[(0, True, [0, 2, 8, 14, 160, 324]), (1, False, [0, 2, 6, 96, 274])],
(6, 1, 2, 5):[(1, True, [0, 1, 6, 103, 468, 881]), (2, False, [0, 3, 4, 13, 60, 124])],
(6, 1, 2, 6):[(0, False, [0, 4, 6, 59, 119, 165]), (1, True, [0, 2, 4, 55, 155, 325])],
(6, 1, 3, 6):[(0, False, [0, 5, 9, 21, 467]), (1, False, [0, 4, 10, 74, 638, 1060])],
(6, 1, 4, 6):[(0, True, [0, 1, 2, 7, 100, 144]), (1, True, [0, 7, 10, 61, 116, 125])],
(6, 1, 5, 6):[(0, False, [0, 4, 7, 146, 157, 311]), (1, False, [0, 1, 3, 4, 229])],
(6, 2, 3, 6):[(0, False, [1, 3, 6, 17, 26, 645]), (2, True, [3, 4, 14, 144, 239, 333])],
(6, 2, 4, 6):[(0, False, [0, 2, 3, 60, 475]), (2, True, [0, 3, 4, 123, 178, 512])],
(6, 2, 5, 6):[(0, False, [3, 5, 7, 797, 828, 1618]), (1, False, [1, 3, 14, 68, 345])],
(7, 1, 2, 3):[(0, False, [2, 3, 8, 125, 166]), (1, False, [0, 5, 26, 80, 109, 649])],
(7, 1, 2, 4):[(0, True, [0, 1, 3, 201, 653, 889]), (1, False, [2, 4, 5, 38, 151])],
(7, 1, 2, 5):[(1, True, [0, 2, 20, 192, 533, 871]), (2, False, [2, 3, 5, 6, 145, 214])],
(7, 1, 2, 6):[(1, True, [0, 1, 6, 194, 758, 850]), (2, False, [0, 1, 11, 16, 494, 973])],
(7, 1, 2, 7):[(0, False, [0, 1, 16, 206, 390, 421]), (1, True, [0, 5, 6, 244, 394, 939])],
(7, 1, 3, 7):[(0, False, [1, 2, 3, 120, 481]), (1, False, [1, 2, 16, 266, 385, 426])],
(7, 1, 4, 7):[(0, True, [0, 3, 17, 168, 218, 444]), (1, True, [2, 4, 9, 47, 126, 434])],
(7, 1, 5, 7):[(0, False, [0, 1, 8, 123, 136, 237]), (1, True, [0, 1, 9, 249, 272, 275])],
(7, 1, 6, 7):[(0, False, [0, 2, 4, 17, 187, 341]), (1, False, [0, 2, 9, 15, 970])],
(7, 2, 3, 7):[(0, False, [0, 1, 10, 95, 119, 236]), (2, True, [1, 10, 17, 174, 311, 358])],
(7, 2, 4, 7):[(0, False, [1, 4, 8, 51, 114]), (2, True, [0, 2, 10, 22, 49, 805])],
(7, 2, 5, 7):[(0, False, [0, 2, 5, 168, 308, 561]), (1, True, [0, 2, 6, 50, 148, 159])],
(7, 2, 6, 7):[(0, False, [0, 1, 8, 82, 276, 596]), (1, False, [0, 1, 3, 310, 776])],
(8, 1, 2, 3):[(0, False, [3, 9, 25, 409, 558]), (1, False, [1, 4, 13, 202, 240, 322])],
(8, 1, 2, 4):[(0, True, [0, 1, 3, 4, 7, 227]), (1, False, [1, 7, 8, 246, 428])],
(8, 1, 2, 5):[(1, True, [0, 5, 18, 45, 271, 929]), (2, False, [0, 7, 17, 316, 662, 706])],
(8, 1, 2, 6):[(1, True, [1, 4, 8, 31, 191, 982]), (2, False, [0, 1, 2, 17, 350, 405])],
(8, 1, 2, 7):[(1, True, [0, 5, 9, 51, 108, 1089]), (2, False, [1, 6, 13, 113, 123, 1313])],
(8, 1, 2, 8):[(0, False, [1, 5, 11, 115, 186, 265]), (1, True, [1, 4, 17, 202, 1241, 1720])],
(8, 1, 3, 8):[(0, False, [1, 4, 6, 60, 223]), (1, False, [3, 7, 10, 238, 273, 465])],
(8, 1, 4, 8):[(0, True, [1, 4, 6, 363, 650, 708]), (1, True, [4, 11, 13, 95, 126, 212])],
(8, 1, 5, 8):[(0, False, [0, 7, 23, 146, 190, 601]), (1, True, [0, 1, 7, 11, 643, 933])],
(8, 1, 6, 8):[(0, False, [0, 4, 7, 102, 290, 462]), (1, True, [1, 3, 15, 194, 206, 327])],
(8, 1, 7, 8):[(0, False, [0, 18, 25, 379, 1344, 1447]), (1, False, [0, 1, 3, 8, 38])],
(8, 2, 3, 8):[(0, False, [1, 7, 15, 423, 886, 917]), (2, True, [1, 3, 6, 15, 466, 683])],
(8, 2, 4, 8):[(0, False, [4, 5, 9, 379, 448]), (2, True, [0, 4, 7, 162, 345, 927])],
(8, 2, 5, 8):[(0, False, [0, 1, 3, 16, 73, 653]), (1, True, [0, 1, 4, 193, 346, 818])],
(8, 2, 6, 8):[(0, False, [0, 2, 11, 113, 327, 1370]), (1, True, [0, 1, 6, 10, 86, 201])],
(8, 2, 7, 8):[(0, False, [0, 1, 3, 124, 776, 1887]), (1, False, [0, 1, 10, 41, 222])],
(6, 1, 3, 4):[(0, False, [0, 2, 5, 79, 114])],
(6, 1, 3, 5):[(1, False, [0, 2, 3, 363, 576, 587])],
(6, 1, 4, 5):[(1, False, [0, 5, 9, 80, 343])],
(6, 2, 3, 4):[(1, False, [0, 2, 5, 72, 205])],
(6, 2, 4, 5):[(1, False, [0, 2, 3, 232, 380])],
(6, 3, 4, 6):[(0, False, [0, 2, 11, 95, 393])],
(6, 3, 5, 6):[(0, False, [2, 3, 7, 8, 194, 358])],
(6, 4, 5, 6):[(0, False, [2, 6, 8, 114, 158])],
(7, 1, 3, 4):[(0, False, [0, 2, 27, 46, 416])],
(7, 1, 3, 5):[(1, False, [0, 4, 6, 84, 119, 277])],
(7, 1, 3, 6):[(1, False, [1, 4, 19, 43, 687, 738])],
(7, 1, 4, 5):[(1, False, [2, 6, 8, 28, 139])],
(7, 1, 4, 6):[(1, True, [0, 2, 8, 45, 161, 357])],
(7, 1, 5, 6):[(1, False, [1, 2, 20, 327, 449])],
(7, 2, 3, 4):[(1, False, [1, 2, 4, 155, 278])],
(7, 2, 3, 5):[(2, True, [0, 1, 2, 41, 91, 273])],
(7, 2, 3, 6):[(2, True, [1, 3, 4, 5, 109, 419])],
(7, 2, 4, 5):[(1, False, [2, 3, 10, 184, 445])],
(7, 2, 4, 6):[(2, True, [0, 4, 22, 257, 259, 583])],
(7, 2, 5, 6):[(1, False, [1, 3, 4, 55, 69])],
(7, 3, 4, 7):[(0, False, [0, 1, 2, 311, 338])],
(7, 3, 5, 7):[(0, False, [2, 3, 21, 286, 552, 922])],
(7, 3, 6, 7):[(0, False, [4, 16, 21, 38, 228, 266])],
(7, 4, 5, 7):[(0, False, [0, 1, 12, 16, 224])],
(7, 4, 6, 7):[(0, True, [0, 2, 5, 82, 299, 425])],
(7, 5, 6, 7):[(0, False, [1, 2, 22, 46, 377])],
(8, 1, 3, 4):[(0, False, [1, 4, 6, 20, 63])],
(8, 1, 3, 5):[(1, False, [0, 4, 16, 53, 148, 154])],
(8, 1, 3, 6):[(1, False, [4, 7, 10, 467, 501, 723])],
(8, 1, 3, 7):[(1, False, [1, 3, 15, 62, 86, 513])],
(8, 1, 4, 5):[(1, False, [5, 9, 13, 18, 75])],
(8, 1, 4, 6):[(1, True, [4, 9, 30, 45, 161, 1058])],
(8, 1, 4, 7):[(1, True, [0, 4, 6, 165, 294, 297])],
(8, 1, 5, 6):[(1, False, [3, 4, 19, 317, 912])],
(8, 1, 5, 7):[(1, True, [0, 1, 4, 13, 265, 413])],
(8, 1, 6, 7):[(1, False, [3, 4, 64, 159, 405])],
(8, 2, 3, 4):[(1, False, [1, 18, 19, 62, 147])],
(8, 2, 3, 5):[(2, True, [3, 6, 17, 256, 473, 967])],
(8, 2, 3, 6):[(2, True, [1, 3, 4, 472, 665, 965])],
(8, 2, 3, 7):[(2, True, [3, 5, 6, 11, 279, 520])],
(8, 2, 4, 5):[(1, False, [3, 18, 24, 39, 292])],
(8, 2, 4, 6):[(2, True, [8, 13, 23, 162, 257, 964])],
(8, 2, 4, 7):[(2, True, [0, 4, 6, 75, 251, 878])],
(8, 2, 5, 6):[(1, False, [1, 4, 6, 92, 632])],
(8, 2, 5, 7):[(1, True, [0, 4, 11, 34, 129, 325])],
(8, 2, 6, 7):[(1, False, [1, 5, 15, 20, 1185])],
(8, 3, 4, 8):[(0, False, [1, 4, 5, 144, 434])],
(8, 3, 5, 8):[(0, False, [3, 6, 11, 41, 59, 116])],
(8, 3, 6, 8):[(0, False, [2, 7, 9, 53, 468, 793])],
(8, 3, 7, 8):[(0, False, [3, 4, 6, 148, 159, 189])],
(8, 4, 5, 8):[(0, False, [0, 3, 5, 316, 369])],
(8, 4, 6, 8):[(0, True, [0, 15, 18, 82, 299, 383])],
(8, 4, 7, 8):[(0, True, [0, 4, 7, 40, 431, 670])],
(8, 5, 6, 8):[(0, False, [5, 6, 30, 284, 288])],
(8, 5, 7, 8):[(0, True, [0, 1, 7, 103, 269, 591])],
(8, 6, 7, 8):[(0, False, [0, 1, 5, 13, 1705])],
}


def check(r,I,table):
    compact_rank(table,I)
    options=list(paths(table[0],I))
    trials=([(j,None,range(6000)) for j in range(len(options))]
            if "--discover" in sys.argv else WITNESSES[(r,*I)])
    ends={1,2,r}
    need=min(2,len(set(I)&ends))
    seen=set()
    hits=[]
    for j,tuned,points in trials:
        path=options[j]
        if need==1 and set(path[0])&ends:continue
        if path[0] in seen:continue
        info=data(table,I,path)
        if info is None:continue
        if tuned is None:tuned=tune(table,I,path,info)
        elif tuned:assert tune(table,I,path,info)
        z=witness(info,tuned,points,(r,*I)==(6,2,3,5))
        if z is None:continue
        hits.append((j,tuned,z))
        seen.add(path[0])
        if len(seen)==need:return hits
    raise AssertionError((r,I,hits))


if __name__=="__main__":
    for r in list(map(int,[s0 for s0 in sys.argv[1:] if not s0.startswith("--")])) or [6,7,8]:
        table=setup(r)
        for I in combinations(range(1,r+1),3):
            if len(set(I)&{1,2,r})<1:continue
            print((r,*I),":",check(r,I,table),",",sep="",flush=True)
