"""Finite inputs for internal E-ray determinant arguments. Python 3 with SymPy."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

import sys

import sympy as sp

from check_wall_det_end_rays import component, dot, freudenthal, graph, inverses, orbit, positive, shape


def layers(n, i):
    C = graph(n)
    den, inv = inverses(C)
    labels = [k for k in range(n) if k != i]
    D = shape(C, labels)
    nu = tuple(-C[i][j] for j in labels)
    arms = [sorted(component(D, j)) for j, x in enumerate(nu) if x]
    scale, inverse = inverses(D)
    center = [dot(row, nu) for row in inverse]
    factors, top = [], []
    for arm in arms:
        B = shape(D, arm)
        wt = tuple(nu[j] for j in arm)
        h, W = inverses(B)

        def powers(t, v):
            a = [0]*(n-1)
            for j, row in zip(arm, W):
                b = dot(row, tuple(t*s-y for s, y in zip(wt, v)))
                assert b % h == 0 and b >= 0
                a[j] = b//h
            return tuple(a)

        factors.append(Counter(powers(1, v) for v in orbit(B, wt)))
        top.append(Counter({powers(2, v):m for v, m in
                            freudenthal(B, tuple(2*x for x in wt), lambda _: True).items()}))

    def tensor(polys):
        out = Counter()
        for choices in product(*(q.items() for q in polys)):
            powers = tuple(map(sum, zip(*(a for a, _ in choices))))
            m = 1
            for _, u in choices:
                m *= u
            out[powers] += m
        return out

    roots = [Counter(), Counter(), Counter()]
    for v in positive(C):
        a = tuple(dot(row, v)//den for row in inv)
        if a[i] in (1, 2):
            roots[a[i]][tuple(a[k] for k in labels)] += 1
    first = roots[1]
    assert first == tensor(factors) and all(x == 1 for x in first.values())
    second = Counter(tuple(x+y for x, y in zip(u, v))
                     for u, v in combinations_with_replacement(first, 2))
    second.update(roots[2])
    second.subtract(tensor(top))
    assert min(second.values()) >= 0
    return [labels, arms, center, scale, factors, +second]


def echelon(rows, p):
    a = [list(row) for row in rows]
    pivot = []
    det = 1
    for j in range(len(a[0])):
        i = len(pivot)
        k = next((k for k in range(i, len(a)) if a[k][j] % p), None)
        if k is None:
            continue
        if k != i:
            det *= -1
            a[i], a[k] = a[k], a[i]
        det = det*a[i][j] % p
        c = pow(a[i][j], -1, p)
        a[i] = [x*c % p for x in a[i]]
        for k in range(len(a)):
            if k != i and (c := a[k][j] % p):
                a[k] = [(x-c*y) % p for x, y in zip(a[k], a[i])]
        pivot.append(j)
    null = []
    for j in range(len(a[0])):
        if j not in pivot:
            v = [int(k == j) for k in range(len(a[0]))]
            for i, k in enumerate(pivot):
                v[k] = -a[i][j] % p
            null.append(v)
    return (0 if null else det), null


def mom(poly, z, p, weight, nodes):
    # weight gives the centering shift of the raw polynomial.
    r = len(nodes)
    out = [[0]*r for _ in nodes]
    for u, m in poly.items():
        for x, k in zip(z, u):
            if k:
                m = m*pow(x, k, p) % p
        v = [u[j]-weight[j] for j in nodes]
        for j, a in enumerate(v):
            for l in range(j+1):
                out[j][l] += a*v[l]*m
    return [[out[max(i,j)][min(i,j)] % p for j in range(r)] for i in range(r)]


def value(poly, z, p):
    total = 0
    for u, m in poly.items():
        for x, k in zip(z, u):
            if k:
                m = m*pow(x, k, p) % p
        total += m
    return total % p


def restriction(M, N, p):
    return [[dot(a, [dot(row, b) for row in M]) % p for b in N] for a in N]


def determinant_pencil(A, B, p):
    # Vandermonde-free interpolation by Newton forward differences at 0,...,m.
    m = len(A)
    values = []
    for h in range(m+1):
        values.append(echelon([[(h*x+y) % p for x, y in zip(a, b)]
                               for a, b in zip(A, B)], p)[0])
    out = [0]*(m+1)
    poly = [1]
    for j in range(m+1):
        for k, x in enumerate(poly):
            out[k] = (out[k]+values[0]*x) % p
        values = [(x-y)*pow(j+1, -1, p) % p for x, y in zip(values[1:], values)]
        poly = [(x-j*y) % p for x, y in zip([0]+poly, poly+[0])]
    return out


def trial(data, arm_no, z, p):
    labels, arms, center, scale, factors, second = data
    arm = arms[arm_no]
    other = [j for j in range(len(z)) if j not in arm]
    first, *rest = [factors[arm_no]]+[q for a, q in enumerate(factors) if a != arm_no]
    k = next(j for j in arm if max(u[j] for u in first) == 1)
    z = list(z)
    z[k] = 0
    a = value(first, z, p)
    z[k] = 1
    b = (value(first, z, p)-a) % p
    if not a or not b:
        return None
    z[k] = -a*pow(b, -1, p) % p
    assert value(first, z, p) == 0
    if not all(value(q, z, p) for q in rest):
        return None
    v = [x*pow(scale, -1, p) % p for x in center]
    other_poly = {tuple(map(sum, zip(*a))):1 for a in product(*rest)}
    g = []
    for j in other:
        g.append(value({u:m*(u[j]-v[j]) for u, m in other_poly.items()}, z, p))
    if not any(g):
        return None
    K = echelon([g], p)[1]
    assert len(K) == len(other)-1
    # Full rank n_arm+1 of the leading Hessian at first=0.
    ix = next(j for j, x in enumerate(g) if x)
    F = mom(first, z, p, v, arm)
    grad = [value({u:m*(u[j]-v[j]) for u,m in first.items()}, z, p) for j in arm]
    if not echelon([row+[x] for row, x in zip(F, grad)]+[grad+[0]], p)[0]:
        return None
    A = restriction(mom(other_poly, z, p, v, other), K, p)
    B = restriction(mom(second, z, p, [2*x for x in v], other), K, p)
    poly = determinant_pencil(A, B, p)
    return poly, tuple(z), ix


def derivative_test(data, arm_no, z, p):
    # A regularity witness for the zero of the restricted leading determinant.
    # det(H|ker g) is proportional, by a unit, to det([[H,g],[g^t,0]]).
    _, arms, center, scale, factors, _ = data
    other = [j for j in range(len(z)) if j not in arms[arm_no]]
    rest = [q for a, q in enumerate(factors) if a != arm_no]
    poly = {tuple(map(sum, zip(*a))):1 for a in product(*rest)}
    v = [x*pow(scale, -1, p) % p for x in center]

    def matrix(q):
        M = mom(q, z, p, v, other)
        g = [value({u:m*(u[j]-v[j]) for u,m in q.items()}, z, p) for j in other]
        return [row+[x] for row, x in zip(M, g)]+[g+[0]]

    M = matrix(poly)
    assert not echelon(M, p)[0]
    for j in other:
        N = matrix({u:x*u[j] for u, x in poly.items()})
        d = sum(echelon(M[:k]+[N[k]]+M[k+1:], p)[0] for k in range(len(M))) % p
        if d:
            return j
    return None


WITNESS = {
    (6, 2, 0): ((100, 24, 43, 68, 95), (100, 97, 34, 7, 49)),
    (6, 3, 0): ((7, 100, 10, 59, 8), (89, 100, 90, 97, 50)),
    (6, 3, 1): ((54, 67, 11, 75, 33), (37, 8, 93, 68, 3)),
    (6, 3, 2): ((55, 34, 52, 96, 80), (1, 23, 27, 98, 33)),
    (7, 2, 0): ((100, 26, 91, 38, 60, 74), (100, 76, 90, 68, 16, 8)),
    (7, 3, 0): ((51, 100, 93, 69, 44, 52), (35, 100, 99, 84, 49, 12)),
    (7, 3, 1): ((33, 39, 98, 40, 10, 68), (32, 6, 52, 23, 50, 31)),
    (7, 3, 2): ((5, 5, 36, 87, 74, 49), (87, 82, 71, 76, 22, 86)),
    (7, 4, 0): ((93, 48, 92, 95, 73, 40), (72, 100, 54, 18, 12, 33)),
    (7, 4, 1): ((87, 51, 6, 90, 18, 27), (1, 78, 92, 14, 32, 40)),
    (7, 5, 1): ((94, 2, 53, 87, 14, 100), (11, 21, 75, 82, 70, 100)),
    (8, 2, 0): ((100, 53, 12, 70, 31, 39, 69), (100, 11, 6, 44, 77, 93, 13)),
    (8, 3, 0): ((75, 100, 41, 56, 14, 32, 72), (5, 100, 15, 18, 52, 70, 86)),
    (8, 3, 1): ((84, 78, 19, 58, 86, 43, 83), (63, 36, 71, 23, 55, 67, 69)),
    (8, 3, 2): ((87, 84, 94, 13, 26, 36, 59), (80, 30, 97, 19, 8, 67, 21)),
    (8, 4, 0): ((10, 88, 59, 12, 44, 3, 9), (39, 25, 27, 45, 26, 3, 30)),
    (8, 4, 1): ((66, 29, 20, 43, 55, 48, 96), (65, 36, 45, 2, 96, 44, 10)),
    (8, 5, 0): ((52, 29, 10, 91, 36, 8, 60), (36, 50, 49, 19, 55, 22, 56)),
    (8, 5, 1): ((58, 29, 77, 85, 19, 87, 64), (42, 95, 92, 65, 40, 75, 34)),
    (8, 6, 1): ((39, 30, 60, 11, 64, 61, 100), (34, 49, 76, 34, 26, 80, 100)),
}

def symbolic_audit(data, arm_no, z, prime, expected):
    """Rebuild the restricted pencil by bordering. Check against direct elimination."""
    labels, arms, center, scale, factors, second = data
    v = [sp.Rational(x, scale) for x in center]
    other = [j for j in range(len(z)) if j not in arms[arm_no]]
    rest = [q for a, q in enumerate(factors) if a != arm_no]
    poly = {tuple(map(sum, zip(*a))):1 for a in product(*rest)}

    def moments(char, k, first=False):
        M = sp.zeros(len(other)+int(first))
        for a, m in char.items():
            b = sp.Matrix([a[j]-k*v[j] for j in other]+[1]*int(first))
            M += (m*sp.prod(x**e for x, e in zip(z, a)) % prime)*b*b.T
        return M.applyfunc(lambda x: int(x.p*pow(int(x.q), -1, prime) % prime))

    A = moments(poly, 1, True)
    B = moments(second, 2)
    t = sp.Symbol("t")
    l = len(other)
    bordered = sp.zeros(l+1)
    bordered[:l,:l] = t*A[:l,:l]+B
    bordered[:l,l] = A[:l,l]
    bordered[l,:l] = A[l,:l]
    actual = sp.Poly(bordered.det(method="berkowitz"), t, modulus=prime).monic()
    want = sp.Poly.from_list(expected[::-1], t, modulus=prime).monic()
    assert actual == want


def certify(n, i, data, arm_no):
    p = 101
    t = sp.Symbol("t")
    for ind, point in enumerate(WITNESS[n,i,arm_no]):
        f, z, _ = trial(data, arm_no, point, p)
        assert z == point
        if ind == 0:
            assert f[-1] and sp.Poly.from_list(f[::-1], t, modulus=p).is_irreducible
        else:
            assert not f[-1] and f[-2]
            assert derivative_test(data, arm_no, z, p) is not None
        symbolic_audit(data, arm_no, z, p, f)


def edge_data(n, i, j):
    """Check the second-layer Weyl identity on the subdiagram with only arm j."""
    C = graph(n)
    nodes = [a for a in range(n) if a != i]
    D = shape(C, nodes)
    arm = [nodes[a] for a in sorted(component(D, nodes.index(j)))]
    den, inv = inverses(shape(C, arm))
    b = sp.Rational(inv[arm.index(j)][arm.index(j)], den)
    rest = [a for a in arm if a != j]
    B = shape(C, rest)
    nu = tuple(-C[j][a] for a in rest)
    P = Counter(orbit(B, nu))
    Q = (freudenthal(B, tuple(2*x for x in nu), lambda _: True)
         if rest else Counter({():1}))
    k = sp.Rational(4*sum(Q.values()), len(P)**2)
    assert b*k >= 2
    who = sorted([i,j]+rest)
    C0 = shape(C, who)
    det, rows = inverses(C0)
    r1 = Counter()
    r2 = Counter()
    for v in positive(C0):
        a, u = [dot(rows[who.index(w)],v)//det for w in [i,j]]
        wt = tuple(-v[who.index(w)] for w in rest)
        if u == 1:
            assert a in (0,1)
            r1[a,wt] += 1
        if u == 2:
            assert a == 1
            r2[wt] += 1
    assert r1 == Counter((a,v) for a in (0,1) for v in P)
    assert Counter(tuple(x+y for x,y in zip(v,w))
                   for v,w in combinations_with_replacement(P,2)) == Q+r2
    wedge = Counter(tuple(x+y for x,y in zip(v,w))
                    for v,w in combinations(P,2))
    predicted = Counter()
    for u, x in enumerate(nu):
        if x:
            wt = tuple(2*s-t for s,t in zip(nu,B[u]))
            predicted += freudenthal(B, wt, lambda _: True)
    assert wedge == predicted
    # Use the larger factor of a tensor, or the sole simple residual factor.
    if not rest:
        return b, k, None
    h = max(range(len(rest)), key=lambda x:len(component(B,x)))
    def var(char):
        return sum(m*v[h]**2 for v,m in char.items())
    ell = sp.Rational(var(Q), len(P)*var(P))
    return b,k,ell


def check_degree_two(n, i, data):
    """Check all mixed grade (1,1) root multisets and center collisions."""
    C = graph(n)
    near = [j for j,x in enumerate(C[i]) if x < 0]
    remote = sorted(set(range(n))-set(near)-{i})
    den, inv = inverses(C)
    a = sp.Rational(inv[i][i], den)
    assert a > 2
    assert a.q == sp.ilcm(*(sp.Rational(x,den).q for x in inv[i]))
    singles = Counter()
    pairs = Counter()
    for v in positive(C):
        costs = [dot(row,v)//den for row in inv]
        supp = tuple(j for j in near if costs[j] == 1)
        wt = tuple(-v[j] for j in remote)
        if len(supp) == sum(costs[j] for j in near):
            if len(supp) == 1 and costs[i] == 0:
                singles[supp[0],wt] += 1
            if len(supp) == 2:
                assert costs[i] == 1
                pairs[supp,wt] += 1
    assert pairs == Counter(((j,k),tuple(a+b for a,b in zip(v,w)))
                            for (j,v) in singles.elements()
                            for (k,w) in singles.elements() if j<k)
    rows = [edge_data(n,i,j) for j in near]
    assert sum(b for b,_,_ in rows) == 2-1/a
    c,z = sp.symbols("c z")
    if len(rows) == 3:
        for j,(b,k,l) in enumerate(rows):
            if l is not None:
                assert l == k-1 and l > 1
                assert len({m for a,(_,m,_) in enumerate(rows) if a != j}) == 2
    else:
        for j, (b1,k1,l) in enumerate(rows):
            if l is None:
                continue
            b2,k2,_ = rows[1-j]
            f = k1*b2**2+k2*b1**2*z**2-c*(b2-b1*z)**2-l*(b2**2+b1**2*z)
            disc = sp.Poly(sp.discriminant(f,z), c)
            assert disc.degree() == 1
            bad = sp.solve(disc.as_expr(), c)[0]
            assert bad < sp.Rational(1,2) or bad >= 1 or not (2*bad/(1-bad)).is_integer
    print(f"E{n} node {i+1}, arm data {rows}", flush=True)


def check_width(n,i):
    # Verify strict width of B over P on every non-vector arm.
    C = graph(n)
    rem = [j for j in range(n) if j != i]
    D = shape(C, rem)
    for j in rem:
        if C[i][j] != -1:
            continue
        arm = [rem[k] for k in sorted(component(D,rem.index(j)))]
        B = shape(C, arm)
        P = orbit(B, tuple(int(x == j) for x in arm))
        if len(P) == len(arm)+1:
            continue
        assert len(P) in (10,15,21,16,27)
        m = len(arm)
        plus = [v for v in P if v[0] == 1]
        nonneg = [v for v in P if v[0] >= 0]
        assert sp.Matrix(plus).rank() >= 2 and sp.Matrix(nonneg).rank() == m


def ambient(n,i,data):
    C = graph(n)
    den, inv = inverses(C)
    lam = tuple(int(j == i) for j in range(n))
    chi = freudenthal(C, lam, lambda z:z[i] <= 2)
    actual = Counter()
    for v,m in chi.items():
        z = tuple(dot(row, tuple(x-y for x,y in zip(lam,v)))//den for row in inv)
        if z[i] == 2:
            actual[z[:i]+z[i+1:]] += m
    assert actual == data[-1]


def packet_arithmetic(n, i, data):
    C = graph(n)
    den, inv = inverses(C)
    A = sp.Rational(inv[i][i], den)
    arms, factors = data[1], data[4]
    D = shape(C, data[0])
    k, lower = [], None
    for arm, P in zip(arms, factors):
        B = shape(D, arm)
        h, rows = inverses(B)
        j = next(a for a,b in enumerate(arm) if C[i][data[0][b]] == -1)
        k.append(sp.ilcm(1,*(sp.Rational(x,h).q for x in rows[j])))
        if len(P) == len(arm)+1:
            continue
        # Degree divided by effective central order, by cited formulas.
        if len(P) in (10,15,21):
            m = len(arm)+1
            assert len(P) == m*(m-1)//2
            lower = 2**(m-1)-m
        elif len(P) == 16:
            assert k[-1] == 4
            lower = 148//4
        else:
            assert len(P) == 27 and k[-1] == 3
            lower = 1080//3
    k0 = sp.ilcm(*k)
    assert A.p == k0
    if len(arms) == 3:
        assert k0 == [6,12,30][n-6] and A.q == 1
        T = 2*(3*k0-1)
    else:
        M = k0*lower
        expected = {(6,2):110,(7,2):156,(7,4):165,(7,5):148,
                    (8,2):798,(8,4):220,(8,5):444,(8,6):2160}
        assert M == expected[n,i] and M >= 110
        T = M-1
    # Check the volume bound through a full period of the central order.
    box = sp.factorial(n)*sp.prod(2*sp.Rational(x,den) for x in inv[i])
    # E6 at a non-self-dual node needs widths from the opposite highest weight.
    # Replace by the coarse uniform box whenever the proof uses it.
    if len(arms) == 2 or n == 8:
        box = 3*sp.factorial(8)*60**8
    else:
        assert list(map(lambda x:x//den,inv[i])) == (
            [2,3,4,6,4,2] if n == 6 else [4,6,8,12,9,6,3])
    assert box*A.q**n < 7*2**(T-5)
    assert T/A.q > 8


if __name__ == '__main__':
    used = set()
    for n in (6,7,8):
        for i in range(2,n-1):
            if n == 6 and i == 4:  # diagram reflection of node 3
                continue
            data = layers(n,i)
            packet_arithmetic(n,i,data)
            check_width(n,i)
            check_degree_two(n,i,data)
            for a,arm in enumerate(data[1]):
                if n-len(arm)-2:
                    certify(n,i,data,a)
                    used.add((n,i,a))
            if "--ambient" in sys.argv:
                ambient(n,i,data)
    assert used == set(WITNESS)
    print("All",len(used),"deformation pencil certificates passed.")

