"""Exact replay of E6_DISCONNECTED_FACES.md. Python 3 and SymPy."""

from itertools import combinations, product

import sympy as s


nodes = set(range(1,7))
edges = [(1,3), (3,4), (2,4), (4,5), (5,6)]
nb = {i:{j for j in nodes if (i,j) in edges or (j,i) in edges} for i in nodes}


def path(a,b,prev=0):
    if a == b:
        return [a]
    for j in nb[a] - {prev}:
        p = path(j,b,a)
        if p:
            return [a,*p]
    return []


def independent(I):
    return not any(i in I and j in I for i,j in edges)


def orbit(P, active):
    # Unrestricted simple reflection walk on shifted weights. Sparse
    # exponents encode the normalized Weyl numerator with alternating signs.
    zero = (0,)*7
    todo = [zero]
    signs = {zero:1}
    while todo:
        d = todo.pop()
        for i in active:
            r = P[i] + sum(d[j] for j in nb[i]) - d[i]
            assert r == 0 or r >= P[i]
            c = d[:i]+(r,)+d[i+1:]
            if c not in signs:
                signs[c] = -signs[d]
                todo.append(c)
            assert signs[c] == -signs[d]
    return signs


def all_subsets(I):
    for k in range(len(I)+1):
        yield from combinations(sorted(I),k)


def verify(P):
    full = orbit(P, nodes)
    assert len(full) == 51840
    trials = 0
    for I in all_subsets(nodes):
        if len(I)<2 or not independent(I):
            continue
        assert len(I)<=3
        for a,b in combinations(I,2):
            internal = set(path(a,b)[1:-1]) - set(I)
            # Compare the entire low coefficient array, keeping *all*
            # exponents on I. No string root or modulus is chosen.
            got = {d:sgn for d,sgn in full.items()
                   if all(d[j]==0 or (j in internal and d[j]==P[j])
                          for j in nodes-set(I))}
            want = {}
            for S in all_subsets(internal):
                if not independent(S):
                    continue
                for R in all_subsets(I):
                    d = [0]*7
                    for j in S:
                        d[j] = P[j]
                    for i in R:
                        d[i] = P[i]+sum(P[j] for j in nb[i] if j in S)
                    want[tuple(d)] = (-1)**(len(S)+len(R))
            assert got == want
            trials += 1
    # Independently compare both center layers with a product of arm sums.
    for m in (0,1):
        got = {d:sgn for d,sgn in full.items() if d[4] == m*P[4]}
        pp = [r + (m*P[4] if i in nb[4] else 0) for i,r in enumerate(P)]
        arms = [orbit(pp,A) for A in [{1,3},{2},{5,6}]]
        want = {}
        for group in product(*(a.items() for a in arms)):
            d = [sum(term[0][i] for term in group) for i in range(7)]
            d[4] = m*P[4]
            want[tuple(d)] = (-1)**m * s.prod(term[1] for term in group)
        assert got == want
    print("Checked both arm layers and", trials, "full path arrays at", P[1:])


def check_symbolic():
    C = 2*s.eye(6)
    for i,j in edges:
        C[i-1,j-1] = C[j-1,i-1] = -1
    B = C.inv()
    assert min(B) > 0 and min(B.diagonal())>1
    assert min(B*s.ones(6,1))>2
    I3 = [u for u in all_subsets(nodes) if len(u)==3 and independent(u)]
    middle = [(i,j,k) for u in I3 for i,k in combinations(u,2)
              for j in set(u)-{i,k} if j in path(i,k)]
    assert middle == [(1,4,6)]
    a,b,c,L,R = s.symbols("a b c L R")
    mat = s.Matrix([[1-c*a**i*b**j for j in range(2)] for i in range(2)])
    assert s.expand(mat.det()+c*(1-a)*(1-b)) == 0
    # The coprimality of the two exponents really removes a double root:
    # at c=z^3, a=z^2, b=z^4 the determinant has a double zero at -1.
    z = s.symbols("z")
    p = mat.det().subs({c:z**3,a:z**2,b:z**4})
    assert p.subs(z,-1) == p.diff(z).subs(z,-1) == 0
    assert p.diff(z,2).subs(z,-1) != 0
    # Direct quadratic critical value of a two-state transfer matrix.
    A,B,C,D = s.symbols("A B C D")
    f = A*L*R+B*L+C*R+D
    assert s.cancel(f.subs({L:-C/A,R:-B/A})-(A*D-B*C)/A) == 0
    print("Height bounds, internal bridge, critical value and failed simple-zero case checked")


if __name__=="__main__":
    check_symbolic()
    verify((0,2,3,5,7,11,13))
    verify((0,5,2,2,3,4,5))
    verify((0,1,1,1,1,1,1))
