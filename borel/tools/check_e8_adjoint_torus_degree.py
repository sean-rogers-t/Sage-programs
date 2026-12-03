"""Exact Cartan and Euclidean checks of the E8 adjoint torus degree."""

from collections import deque
from itertools import combinations, product

from sympy import Matrix


def orbit(seed, images):
    todo = deque([seed])
    seen = {seed}
    while todo:
        v = todo.popleft()
        for u in images(v):
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return seen


def cartan_model():
    edges = [(0,2),(2,3),(1,3),(3,4),(4,5),(5,6),(6,7)]
    cartan = [[2*int(i==j) for j in range(8)] for i in range(8)]
    for i,j in edges:
        cartan[i][j]=cartan[j][i]=-1
    assert Matrix(cartan).det()==1
    assert (Matrix(cartan).inv()[0,0], Matrix(cartan).inv()[1,1])==(4,8)
    basis = [tuple(int(i==j) for j in range(8)) for i in range(8)]

    def reflect_root(v):
        for i,row in enumerate(cartan):
            h = sum(x*y for x,y in zip(v,row))
            if h:
                yield tuple(x-h if j==i else x for j,x in enumerate(v))

    def reflect_labels(v):
        for i,h in enumerate(v):
            if h:
                yield tuple(x-h*y for x,y in zip(v,cartan[i]))

    roots=orbit(basis[0], reflect_root)
    assert len(roots)==240
    total=0
    facets=[]
    for i in range(8):
        top=max(v[i] for v in roots)
        face=sorted(v for v in roots if v[i]==top)
        if Matrix(face).rank()!=8:
            continue
        count=len(orbit(basis[i], reflect_labels))
        volume=cone_volume(face)
        facets.append((i+1,len(face),count,volume))
        total+=count*volume
    assert sorted((size,count,vol) for _,size,count,vol in facets)==[(8,17280,3),(14,2160,128)]
    print(f"Cartan fundamental facets (node, vertices, orbit, cone volume): {facets}")
    return total


def cone_volume(face):
    if len(face)==8:
        return abs(Matrix(face).det())
    assert len(face)==14
    # Face = c+-d_i, its opposite-vertex sum is twice its centroid.
    sums=[sum(row[j] for row in face) for j in range(8)]
    assert all(s%7==0 for s in sums)
    twice_center=tuple(s//7 for s in sums)
    vertices=set(face)
    pairs=[]
    while vertices:
        u=min(vertices)
        v=tuple(t-x for t,x in zip(twice_center,u))
        assert v!=u and v in vertices
        vertices.remove(u)
        vertices.remove(v)
        pairs.append((u,v))
    assert len(pairs)==7
    directions=[tuple(a-b for a,b in zip(u,v)) for u,v in pairs]
    assert Matrix(directions).rank()==7
    dets=[abs(Matrix([*pairs[0],*picked]).det()) for picked in product(*pairs[1:])]
    assert len(dets)==64 and all(v==dets[0]>0 for v in dets)
    return sum(dets)


def euclidean_model():
    # Work in 2 E8 coordinates; divide every 8x8 determinant by 2^8.
    roots=set()
    for i,j in combinations(range(8),2):
        for a,b in product((-2,2),repeat=2):
            row=[0]*8
            row[i],row[j]=a,b
            roots.add(tuple(row))
    roots.update(s for s in product((-1,1),repeat=8) if s.count(-1)%2==0)
    assert len(roots)==240
    answers=[]
    for normal in ((1,1,1,1,1,1,1,-1), (0,0,0,0,0,0,0,1)):
        heights={u:sum(x*y for x,y in zip(u,normal)) for u in roots}
        face=sorted(u for u,h in heights.items() if h==max(heights.values()))
        value=cone_volume(face)/2**8
        answers.append(value)
    assert answers==[3,128]
    # Recover the facet counts independently as E8 norm shells. Coordinates of normals
    # are doubled; the norm-eight shell excludes vectors twice a root.
    def shell(squared):
        found=set()
        for parity in (0,1):
            def visit(prefix,left):
                if len(prefix)==8:
                    if left==0 and sum(prefix)%4==0:
                        found.add(tuple(prefix))
                    return
                for x in range(-5,6):
                    if x%2==parity and x*x<=left:
                        visit(prefix+[x],left-x*x)
            visit([],4*squared)
        return found
    norm4=shell(4)
    norm8=shell(8)
    double={tuple(2*x for x in r) for r in roots}
    assert double<=norm8
    assert (len(norm4),len(norm8),len(norm8-double))==(2160,17520,17280)
    print(f"Euclidean facets: determinants {answers}, norm shells {len(norm4)} and {len(norm8-double)}")
    return len(norm4)*answers[1]+len(norm8-double)*answers[0]


if __name__=="__main__":
    cartan=cartan_model()
    euclidean=euclidean_model()
    # Published third check, Baake--Grimm (12).
    coordinator=sum((1,232,7228,55384,133510,107224,24508,232,1))
    assert cartan==euclidean==coordinator==328320
    print(f"Root-lattice volume and adjoint generic degree: {cartan}")

