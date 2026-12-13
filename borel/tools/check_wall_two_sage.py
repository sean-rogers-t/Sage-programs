"""Independent triangle check by irreducibility and a smooth rational point.

No Galois group test is needed. Work with Sage, over a different prime.
"""
from itertools import combinations
from random import Random
from sage.all import matrix, vector, identity_matrix, zero_matrix
from check_wall_homogeneous_sage import k, R, u, roots, jets, cube


def trial(A, rr, i, j):
    r = A.nrows()
    # Path root by shortest height among positive roots containing both nodes.
    beta = min((b for b in rr if b[i] > 0 and b[j] > 0), key=sum)
    assert beta[i] == beta[j] == 1 and beta*A*beta == 2
    one = identity_matrix(k, r)

    def reflection(a):
        v = vector(k, a)
        return one-v.column()*v.row()*matrix(k, A)

    W = [one, reflection(one.column(i)), reflection(beta)]
    background = matrix(k, A.inverse().matrix_from_columns([i, j]))
    B = [vector(k, b) for b in rr if b[i] > 0 or b[j] > 0]
    L = [[w*b for b in B] for w in W]
    rng = Random(3456+100*r+10*i+j)
    z = vector(k, [rng.randrange(k.order()) for _ in range(r)])
    if any(vector(k, b)*z == 0 for b in rr):
        return False
    data = [jets(D, z) for D in L]
    H = [a[2] for a in data]
    if not all(h.det() for h in H):
        return False
    # Test first derivative of C^{-1}G on the two offset directions.
    def variation(w, item):
        f,g,h = item
        out = []
        for b in (w*background).columns():
            dg = (b*z)*g+f*b
            dh = (b*z)*h+g.column()*b.row()+b.column()*g.row()
            out.append(h.solve_right(dg-dh*h.solve_right(g)))
        return matrix(k, out).transpose()

    a,b,c = [variation(w, item) for w,item in zip(W, data)]
    zero = zero_matrix(k,r,1)
    if (b-a).augment(z.column()).augment(zero).stack(
            (c-a).augment(zero).augment(z.column())).rank() != 4:
        return False

    # In one affine chart D(1,b,c), the leading c coefficient is a
    # nonzero constant. One irreducible degree-r specialization gives
    # irreducibility over k. One smooth rational point then gives
    # absolute irreducibility. Check the cubic at that point as well.
    irreducible = smooth = False
    for _ in range(80):
        b = k(rng.randrange(1,k.order()))
        p = ((H[0]+b*H[1]).change_ring(R)+u*H[2].change_ring(R)).det()
        assert p.degree() == r
        irreducible |= p.is_irreducible()
        if not smooth:
            for c,e in p.roots():
                if not c or e != 1:
                    continue
                n, = (H[0]+b*H[1]+c*H[2]).right_kernel().basis()
                if sum(a*cube(D,z,n)[3] for a,D in zip([1,b,c],L)):
                    smooth = True
                    break
        if irreducible and smooth:
            return True
    return False


if __name__ == "__main__":
    for t in ("E6","E7","E8"):
        A, rr = roots(t)
        cases = list(combinations(range(A.nrows()),2))
        for i,j in cases:
            assert trial(A,rr,i,j) or trial(A,rr,j,i), (t,i,j)
        print(t,len(cases),"triangles independently verified",flush=True)
