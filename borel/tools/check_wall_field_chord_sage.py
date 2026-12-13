"""Independent replay of the adjacent and long-path chord checks.

Run with sage -python tools/check_wall_field_chord_sage.py
Optional arguments select ranks, followed by optional --discover to replay
the full deterministic witness search instead of the short witness list.
"""
from itertools import combinations
import sys
from sage.all import GF, PolynomialRing, RootSystem, matrix, vector, set_random_seed, QQ


F = GF(173)
R = PolynomialRing(F,"u")
u = R.gen()
S = PolynomialRing(F,"t")
t = S.gen()


def tables(r):
    rs = RootSystem(["E",r])
    L = rs.weight_lattice()
    Q = rs.root_lattice()
    rows = [b for b in Q.positive_roots()]
    assert len(rows)=={6:36,7:63,8:120}[r]
    return (rs.cartan_type().dynkin_diagram(),L,
            [(b,L(b).to_vector(),b.associated_coroot()) for b in rows])


def case(tables,i,j):
    diagram,L,roots = tables
    path = list(diagram.shortest_path(i,j))
    adjacent = len(path)==2
    if adjacent:
        a,b,k=next((a,b,k) for a,b in [(i,j),(j,i)]
                   for k in sorted(diagram.neighbors(a)) if k!=b)
        alpha = L.simple_roots()[k]
        words = [[a],[a,b]]
    else:
        alpha = sum(L.simple_roots()[k] for k in path)
        words = [list(reversed(path[1:])),path[:-1]]
    # Fundamental-weight coordinates in the full Cartan. Restrict roots
    # and both shifts to the kernel of the pole root, using an echelon frame.
    r=L.dimension()
    T=matrix(QQ,[alpha.to_vector()]).right_kernel_matrix()
    out=[]
    for word in words:
        V = [L.fundamental_weights()[h] for h in [i,j]]
        for k in word:
            V = [v.simple_reflection(k) for v in V]
        row = sum(V)
        B = [vector(F,T*z) for b,z,c in roots if row.scalar(c)]
        assert B.count(vector(F,r-1))==1
        B = matrix(F,[b for b in B if b])
        tau = matrix(F,T*matrix([v.to_vector() for v in V]).transpose())
        out.append((B,tau))
    assert out[0][0].nrows()==out[1][0].nrows()
    rank=1 if adjacent else 2
    Tdiff=out[0][1]-out[1][1]
    assert Tdiff.rank()==rank
    if adjacent:
        assert Tdiff.column(0)==Tdiff.column(1)
    return rank,out


def extend(A,g):
    # Use the rank-one decomposition in all tests.
    return vector(F,[A]+g.list())


def pole(B,y):
    units=B*y
    if not all(units):
        return None
    U=B.__copy__()
    for i,v in enumerate(units):
        U.rescale_row(i,1/v)
    g=-(U.transpose()*vector(F,[1]*U.nrows()))
    v=extend(-1,g)
    D=matrix(F,U.ncols()+1,U.ncols()+1)
    D[0,0]=1
    D[1:,1:]=U.transpose()*U
    M=D+v.column()*v.row()
    return U,v,M


def derivative(U,v,n):
    # Differentiate the tangential block in direction n.
    z=U*n
    D=U.__copy__()
    for i,a in enumerate(z):
        D.rescale_row(i,-2*a)
    g=v[1:]
    h=U.transpose()*z
    return U.transpose()*D+h.column()*g.row()+g.column()*h.row()


def coupling(rows,terms,y,n):
    N=rows[0][0].nrows()+1
    e=extend(1,-y/F(N))
    p=extend(0,n)
    value=vector(F,2)
    for sgn,(_,tau),(_,v,M) in zip([1,-1],rows,terms):
        assert M*e==vector(F,[F(N+1)/F(N)]+[0]*len(y))
        for j in range(2):
            b=extend(0,tau.column(j))
            M1=v.column()*b.row()+b.column()*v.row()
            value[j]+=sgn*p.dot_product(M1*e)
    return value


def third(U,n):
    # Evaluate directly the coefficient of t^3 in the normalized reciprocal.
    f=S.one()
    for a in U*n:
        f=(f*(1-a*t+(a*t)**2-(a*t)**3)).truncate(4)
    return 6*f[3]


def eigenpoly(H,K):
    f=(H.change_ring(R)+u*K.change_ring(R)).det()
    q,rem=f.quo_rem(1+u)
    assert not rem
    return q


def find(r,i,j,rank,rows,trials):
    crossings=[]
    found={}
    for trial in trials:
        set_random_seed(10000000*r+100000*i+10000*j+trial)
        y=vector(F,[F.random_element() for _ in range(r-1)])
        terms=[pole(B,y) for B,tau in rows]
        if None in terms: continue
        (U,v,H),(V,w,K)=terms
        A,C=H[1:,1:],K[1:,1:]
        if not C.det(): continue
        if not A.det():
            if "zero" not in found and A.rank()==r-2:
                n=A.right_kernel().basis()[0]
                if n.dot_product(C*n) and n.dot_product(derivative(U,v,n)*n):
                    found["zero"]=trial
            continue
        T=A-C
        if len(crossings)<rank and T.rank()==r-2:
            n=T.right_kernel().basis()[0]
            d=derivative(U,v,n)-derivative(V,w,n)
            if n.dot_product(C*n) and n.dot_product(d*n):
                b=coupling(rows,terms,y,n)
                if matrix(F,crossings+[b]).rank()>len(crossings):
                    crossings.append(b)
                    found["cross"+str(len(crossings))]=trial
        if any(key not in found for key in ["long","fixed","swap"]):
            f=eigenpoly(H,K)
            if f.degree()!=r-1 or not f(-1) or not f.is_squarefree():
                continue
            typ=sorted(g.degree() for g,k in f.factor())
            if typ==[r-1]:
                found.setdefault("long",trial)
            if [s for s in typ if s%2==0]==[2]:
                found.setdefault("swap",trial)
            if typ==[1,r-2]:
                z=f.roots()[0][0]
                n=(A+z*C).right_kernel().basis()[0]
                if third(U,n)+z*third(V,n):
                    found.setdefault("fixed",trial)
        if len(found)==4+rank:
            return sorted(set(found.values()))
    assert len(found)==4+rank,(r,i,j,found)
    return sorted(set(found.values()))


WITNESSES={
    (6, 1, 2): [0, 3, 12, 31, 98, 186],
    (6, 1, 3): [0, 1, 5, 32, 87],
    (6, 1, 4): [1, 3, 8, 30, 49, 73],
    (6, 1, 5): [2, 3, 4, 92, 237, 435],
    (6, 1, 6): [0, 12, 13, 80, 81, 189],
    (6, 2, 3): [2, 6, 7, 79, 150, 299],
    (6, 2, 4): [0, 1, 11, 66, 439],
    (6, 2, 5): [0, 1, 7, 19, 74, 327],
    (6, 2, 6): [1, 3, 4, 259, 271, 389],
    (6, 3, 4): [0, 5, 7, 133, 214],
    (6, 3, 5): [2, 9, 10, 104, 204, 254],
    (6, 3, 6): [0, 2, 8, 12, 14, 241],
    (6, 4, 5): [0, 2, 3, 72, 279],
    (6, 4, 6): [0, 1, 7, 181, 731, 1012],
    (6, 5, 6): [1, 2, 7, 63, 69],
    (7, 1, 2): [1, 2, 8, 18, 281, 382],
    (7, 1, 3): [1, 5, 16, 146, 152],
    (7, 1, 4): [0, 3, 5, 188, 289, 345],
    (7, 1, 5): [3, 4, 9, 33, 585, 653],
    (7, 1, 6): [1, 2, 15, 192, 220, 474],
    (7, 1, 7): [0, 1, 9, 49, 81, 141],
    (7, 2, 3): [1, 2, 7, 43, 53, 672],
    (7, 2, 4): [3, 9, 10, 136, 719],
    (7, 2, 5): [0, 1, 6, 61, 121, 363],
    (7, 2, 6): [0, 1, 14, 150, 156, 358],
    (7, 2, 7): [3, 13, 15, 30, 305, 322],
    (7, 3, 4): [2, 3, 5, 376, 490],
    (7, 3, 5): [7, 9, 10, 26, 98, 387],
    (7, 3, 6): [0, 2, 6, 10, 112, 293],
    (7, 3, 7): [4, 5, 7, 22, 212, 246],
    (7, 4, 5): [0, 1, 4, 405, 517],
    (7, 4, 6): [0, 6, 11, 14, 52, 171],
    (7, 4, 7): [1, 4, 7, 78, 93, 296],
    (7, 5, 6): [1, 2, 3, 32, 101],
    (7, 5, 7): [6, 8, 9, 45, 126, 700],
    (7, 6, 7): [0, 3, 7, 312, 621],
    (8, 1, 2): [9, 16, 27, 189, 308, 328],
    (8, 1, 3): [1, 11, 13, 36, 189],
    (8, 1, 4): [0, 2, 3, 144, 547, 1017],
    (8, 1, 5): [11, 18, 26, 35, 40, 310],
    (8, 1, 6): [0, 7, 13, 144, 274, 483],
    (8, 1, 7): [4, 5, 8, 149, 165, 698],
    (8, 1, 8): [0, 5, 21, 61, 207, 633],
    (8, 2, 3): [2, 12, 19, 33, 228, 1008],
    (8, 2, 4): [1, 11, 40, 197, 535],
    (8, 2, 5): [1, 3, 12, 61, 126, 1505],
    (8, 2, 6): [3, 31, 33, 748, 774, 807],
    (8, 2, 7): [10, 12, 16, 22, 82, 244],
    (8, 2, 8): [1, 2, 17, 143, 242, 252],
    (8, 3, 4): [5, 6, 10, 148, 729],
    (8, 3, 5): [1, 3, 16, 150, 233, 535],
    (8, 3, 6): [5, 8, 17, 42, 89, 633],
    (8, 3, 7): [0, 7, 11, 243, 446, 482],
    (8, 3, 8): [1, 2, 16, 315, 410, 456],
    (8, 4, 5): [0, 3, 4, 15, 371],
    (8, 4, 6): [0, 3, 14, 19, 71, 117],
    (8, 4, 7): [0, 4, 7, 146, 295, 594],
    (8, 4, 8): [0, 16, 33, 676, 695, 1754],
    (8, 5, 6): [0, 4, 8, 301, 1194],
    (8, 5, 7): [9, 15, 25, 34, 631, 764],
    (8, 5, 8): [0, 13, 26, 193, 244, 570],
    (8, 6, 7): [0, 4, 12, 22, 91],
    (8, 6, 8): [1, 9, 14, 253, 901, 1055],
    (8, 7, 8): [1, 4, 18, 64, 313],
}


if __name__=="__main__":
    ranks=list(map(int,[x for x in sys.argv[1:] if not x.startswith("--")])) or [6,7,8]
    for r in ranks:
        T=tables(r)
        for i,j in combinations(range(1,r+1),2):
            rank,rows=case(T,i,j)
            trials=range(9000) if "--discover" in sys.argv else WITNESSES[r,i,j]
            print((r,i,j),find(r,i,j,rank,rows,trials),flush=True)

