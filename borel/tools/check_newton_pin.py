"""Independent Newton jump checks. Exact arithmetic, standard Python."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod


def regular_cones():
    # Plane polygon with three lower edges. Work on a regular fan,
    # including optional extra rays, without changing any bits by hand.
    vertices = [(11, 0), (5, 2), (2, 5), (0, 11)]
    normals = [(1, 0), (3, 1), (1, 1), (1, 3), (0, 1)]
    def face(a):
        v = [x*a[0]+y*a[1] for x,y in vertices]
        pts = [p for p,t in zip(vertices, v) if t == min(v)]
        g = gcd(*(abs(i-j) for i,j in zip(pts[0],pts[-1])))
        return min(v),g
    def det(a,b):
        return a[0]*b[1]-a[1]*b[0]
    def subdivide(a,b):
        if det(a,b)==1:
            return [a]
        for i,j in product(range(1,5), repeat=2):
            z = (i,j)
            if det(a,z)==1 and 0<det(z,b)<det(a,b):
                return subdivide(a,z)+subdivide(z,b)
        raise AssertionError
    base = sum((subdivide(a,b) for a,b in zip(normals,normals[1:])),[])+[normals[-1]]
    finer = sum(([a,(a[0]+b[0],a[1]+b[1])] for a,b in zip(base,base[1:])),[])+[base[-1]]
    n = 0
    for rays, b, h in product([base,finer],range(6),range(1,151)):
        H = Q(h,3)
        W = [face(a)[0]-H*a[0]+b*a[1] for a in rays]
        total = 0
        for i,(u,v) in enumerate(rays[1:-1],1):
            g = face((u,v))[1]
            total += u*g                  # open zero piece
            if W[i] >= 0:
                total -= u*g             # deleted residual intersections
            else:
                total -= u*g             # mixed pairs against the residual
        for i,(a,d) in enumerate(zip(rays,rays[1:])):
            assert det(a,d)==1
            if W[i]<0<=W[i+1]:
                total += W[i]*d[0]-W[i+1]*a[0]
            elif W[i+1]<0<=W[i]:
                total += W[i+1]*a[0]-W[i]*d[0]
        wanted = -b
        for u,v in zip(vertices,vertices[1:]):
            dx,dy = v[0]-u[0],v[1]-u[1]
            if H*dy <= u[0]*dy-(u[1]+b)*dx:
                wanted -= dy
        assert total == wanted, (rays,b,H,total,wanted)
        n += 1
    print(n, "three-facet computations, with equality and additional subdivisions")


def pin():
    # Take all labels and coordinate pieces, computing simplex volume
    # after forgetting T. Include exact inequalities and both exterior ranges.
    count = 0
    for m,q in product(range(3,40,6), range(1,101,2)):
        H = Q(4*q+25,3)-Q(8,m)
        delta = 0
        for e,j,k in product(range(2), repeat=3):
            b = [3*e,j,k]
            p = [3,2,2]
            for mask in range(8):
                S = [i for i in range(3) if mask >> i & 1]
                if any(t and i not in S for i,t in enumerate(b)):
                    continue
                vol = prod(p[i] for i in S)
                term = sum(b[i]*(vol//p[i]) for i in S)
                if H <= q*(1+sum(Q(b[i],p[i]) for i in S)):
                    term += vol
                value = (-1)**len(S)*term
                unit = -b[S[0]] if len(S)==1 else 0
                delta -= (m-1)**(e+j+k)*(value-unit)
        assert (delta+4*(3*q<2*H<=4*q)) % 3 == 0
        if q == 17:
            assert delta % 3 != 0
        count += 1
    print(count, "E6 projected-simplex jumps")


if __name__ == "__main__":
    regular_cones()
    pin()

