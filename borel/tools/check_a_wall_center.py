"""Independent checks of the local calculations for mixed and odd centers.

Use direct interlacing multiplicities. No Weyl alternant is used in computing
any character coefficients here. See A_WALL_CENTER_REVIEW.md.
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import comb, prod

import sympy as sp

from check_a_wall_real import data, schur_jet
from check_a_wall_signs import weights


def center_info(labels, x):
    top, groups, heights = data(labels)
    m = labels[groups[x] - 1] + 1
    sib = [j for j, h in enumerate(groups) if j != x and h == groups[x]]
    pair = [[j for j, h in enumerate(groups) if h == groups[x] + sign] for sign in (-1, 1)]
    rem = [j for j, h in enumerate(groups) if abs(h-groups[x]) > 1]
    nbs = pair[0] + pair[1]
    return m, sib, pair, rem, nbs, heights


def signed_jet(labels, x, order):
    """Coefficients of Z^l * product(direction_j^v_j), x = -1 + Z."""
    out = Counter()
    for seq, mult in schur_jet(labels, x, order).items():
        support = tuple(j for j, d in enumerate(seq) if j != x for _ in range(d))
        for l in range(min(order - len(support), seq[x]) + 1):
            out[l, support] += mult*comb(seq[x], l)*(-1)**(seq[x]-l)
    return out


def even_matrix(labels, x):
    m, sib, _, _, nbs, ht = center_info(labels, x)
    _, groups, _ = data(labels)
    a = (m-1)//2
    assert 2*a+1 == m
    active = sib+nbs

    def entry(i, j):
        if i in sib or j in sib:
            return 1 + int(i == j)
        if groups[i] != groups[j]:
            return -1
        if labels[groups[i]-1] == 1:
            return -int(i != j)
        return 2*int(i == j)

    Q = sp.Matrix([[entry(i,j) for j in active] for i in active])
    K = sp.Matrix([a if i in sib else 1 for i in active])
    return active, Q, K, a*(a+1)


def odd_terms(labels, x):
    """The predicted neighboring terms (m/2) Psi in the original character."""
    m, sib, pair, rem, nbs, ht = center_info(labels, x)
    _, groups, _ = data(labels)
    assert m % 2 == 0
    a = m//2
    out = Counter()
    for j in nbs:
        out[2, (j,)] = a
        out[1, (j,j)] = a
    for i, j in product(*pair):
        out[1, tuple(sorted((i,j)))] -= a
    for group in pair:
        if not group:
            continue
        label = labels[groups[group[0]] - 1]
        if label == 1:
            for support in combinations_with_replacement(group, 2):
                out[1,support] -= a+1
        for support in combinations_with_replacement(group, 3):
            if label == 1:
                out[0,support] = len(set(support))-1
            if label == 2:
                out[0,support] = -1
    return out


def check_centers(labels, x):
    m, sib, pair, rem, nbs, ht = center_info(labels, x)
    if m % 2:
        actual = signed_jet(labels, x, 2)
        slots, Q, K, H = even_matrix(labels, x)
        assert actual[0, ()] == 1
        for i, u in enumerate(slots):
            assert actual[0,(u,)] == 0 and actual[1,(u,)] == K[i]
            for j, v in enumerate(slots):
                assert (1 + int(i == j))*actual[0,tuple(sorted((u,v)))] == Q[i,j]
        return 1, 0
    jet = signed_jet(labels, x, 3)
    assert jet[0, ()] == 0 and jet[1, ()] == m//2
    assert all(jet[0,(i,)] == 1 for i in sib)
    assert all(jet[0,(i,)] == 0 and jet[1,(i,)] == m//2 for i in rem)
    expected = odd_terms(labels, x)
    for k, value in jet.items():
        l, seq = k
        if set(seq).intersection(nbs) and (l+len(seq)<3 or set(seq)<=set(nbs)):
            assert value == expected[k], (labels, x, k, value, expected[k])
    for k, value in expected.items():
        assert jet[k] == value, (labels, x, k)
    return 0, 1


def direct_moment(labels, x, Z, directions, scaled, L):
    """(epsilon^L, delta^len(scaled)) in the full weight-moment determinant."""
    _, groups, heights = data(labels)
    r = len(groups)
    n, K = r+1, len(scaled)
    entries = [[Counter() for _ in range(r)] for _ in range(r)]
    for v, mult in schur_jet(labels, x, L).items():
        e, d = sum(v)-v[x], sum(v[j] for j in scaled)
        if d>K:
            continue
        mult *= prod(directions[j]**v[j] for j in range(r) if j != x)
        row = tuple(a - n*p for a, p in zip(heights, v))
        for l in range(min(v[x], L-e)+1):
            c = mult * comb(v[x], l) * Z**l * (-1)**(v[x]-l)
            for i in range(r):
                for j in range(r):
                    entries[i][j][e+l, d] += row[i] * row[j] * c
    partial = {0: {(0, 0): 1}}
    for i in range(r):
        out = defaultdict(Counter)
        for mask, poly in partial.items():
            for j in range(r):
                if mask & (1 << j):
                    continue
                dest = out[mask | (1 << j)]
                sign = (-1)**(mask >> j).bit_count()
                for (a, b), value in poly.items():
                    if value:
                        for (l, d), u in entries[i][j].items():
                            if u and a+l<=L and b+d<=K:
                                dest[a+l,b+d] += sign*value*u
        partial = out
    actual = partial[(1 << r)-1]
    assert all(not v for ij,v in actual.items() if ij != (L,K)), (labels, x)
    return actual[L,K]


def compare_det(labels, x, Z, d):
    m, sib, pair, rem, nbs, ht = center_info(labels, x)
    r = len(labels)
    c = (r+1)**(2*r-2)
    if m % 2:
        slots, Q, K, H = even_matrix(labels, x)
        scaled = rem
        L = len(scaled)+2*(len(slots)-1)
        p = sp.Matrix([d[j] for j in slots])
        D = sp.diag(*list(p))
        B = sp.diag(*list(D*(K*Z+Q*p))) + D*(Q-K*K.T/H)*D
        c *= H
    else:
        slots = nbs
        scaled = sib+rem
        L = len(sib)+2*len(rem)+3*(len(nbs)-1)
        # Use the Hessian of (m/2)*Psi and the two-by-two border.
        B = sp.zeros(len(slots))
        for (l, seq), mult in odd_terms(labels, x).items():
            v = sp.Matrix([seq.count(j) for j in slots])
            B += mult * Z**l * prod(d[j] for j in seq) * v*v.T
        c *= -(m//2)**(len(rem)+2)*Z**len(rem)
    A = sp.Matrix([ht[j] for j in slots])
    bordered = B.row_join(A).col_join(A.T.row_join(sp.zeros(1)))
    expected = -c*bordered.det()*prod(d[j] for j in scaled)
    actual = direct_moment(labels, x, Z, d, scaled, L)
    assert actual == expected, (labels, x, actual, expected)
    return int(expected != 0)


def test_jets():
    # (multiplicities at endpoints; intermediate nodes all size one).
    even = odd = 0
    for b, t, count in [(2,2,2),(3,2,2),(2,3,2),(2,1,3),(1,2,3),
                        (2,2,3),(3,2,3),(1,2,4),(2,1,4)]:
        for center in range(count):
            for m in [1,2,3,4,7]:
                for near in product([1,2,3], repeat=int(center>0)+int(center+1<count)):
                    labels = [0]*(b-1)+[1]*count+[0]*(t-1)
                    x = b-1+center
                    labels[x] = m
                    if center:
                        labels[x-1] = near[0]
                    if center+1<count:
                        labels[x+1] = near[-1]
                    a, c = check_centers(tuple(labels), x)
                    even += a
                    odd += c
    print("Ordinary jet charts: even", even, "odd", odd)
    samples = [
        ((0,2,1,0),1), ((0,1,2,0),2), ((1,2,2,0),1), ((1,2,1,0),1),
        ((0,1,4,1,0),2), ((0,1,2,1),2), ((1,1,2,1,0),2),
        ((0,1,1,0),1), ((0,3,2,0),1), ((1,7,1,0),1), ((0,1,1,1),1),
        ((0,3,1,1),2), ((0,1,1,1,0),2), ((1,1,2,0),1),
        ((0,1,2,1,0),3), ((0,1,1,1,1),2),
    ]
    nonzero = 0
    for labels, x in samples:
        for z, d in [(11,(2,3,5,7,13)), (-5,(-1,2,3,-4,7))]:
            nonzero += compare_det(labels, x, z, d)
    print("Full determinants:", 2*len(samples), "nonzero initials", nonzero)


def resonance():
    """Compute the pole obstruction at a rational point without a limit."""
    x, y = sp.Rational(-1,3), sp.Integer(2)

    def value(M):
        top = (M,1,0)
        return [(M-a,c,m*x**(M-a)*y**c) for (a,b,c),m in weights(top).items()]

    block = value(8)
    f = sum(w for a,b,w in block)
    G = sum((sp.Matrix([a,b])*w for a,b,w in block), sp.zeros(2,1))/f
    H = sum((sp.Matrix([[a*a,a*b],[a*b,b*b]])*w for a,b,w in block), sp.zeros(2))/f-G*G.T
    ratio = sum(w for a,b,w in value(10))/f
    D = sp.Matrix([x+x*y,x*y])
    theta = (D.T*H.inv()*D)[0]
    assert f == sp.Rational(2816,2187)
    assert H.det() == sp.Rational(-18225,10903552)
    assert ratio == sp.Rational(1183,1152) and theta == sp.Rational(778624,6561)
    # Add two terminal letters, one of shifted cost two or higher.
    for label in (1,2,3):
        seq = (1,7,label,0)
        h = Counter()
        E = ratio if label == 1 else 0
        u, v = 1+x*x+x*x*y*y-E, -E
        assert 0 < 2*u < theta-v
        for (a,b,c,d),mult in schur_jet(seq,1,10+label).items():
            if c+d <= 2:
                h[c,d] += mult*y**a*x**b
        assert h[0,0] == f and not h[1,0] and not h[0,1]
        assert 2*h[0,2] == 2*h[2,0] == f*(u+v) and h[1,1] == f*v
    print("Slope resonance: f, det H, E, theta =", f, H.det(), ratio, theta)

def complete(d, p):
    """Value and log Hessian, directly by complete monomials."""
    n = len(p)
    c, h = 0, sp.zeros(n)
    for mon in combinations_with_replacement(range(n), d):
        v = sp.Matrix([mon.count(i) for i in range(n)])
        z = prod(p[i] for i in mon)
        c += z
        h += z*v*v.T
    return c,h


def hook(d, p):
    n = len(p)
    c, h = 0, sp.zeros(n)
    for mon in combinations_with_replacement(range(n), d+1):
        v = sp.Matrix([mon.count(i) for i in range(n)])
        z = (len(set(mon))-1)*prod(p[i] for i in mon)
        c += z
        h += z*v*v.T
    return c,h


def bordered(B, A):
    v = sp.Matrix(A)
    return B.row_join(v).col_join(v.T.row_join(sp.zeros(1))).det()


def low_high():
    a,h,x,y = sp.symbols("a h x y")
    H = a*(a+1)
    assert not sp.cancel((4/a - 1/(a+1) - 1)*(-1/H - 1/a)
                         - a/(a+1)**2 + 8/(a**2*(a+1)))
    assert not sp.cancel((1-1/H)*(5-1/H) - (1+1/H)**2 - (4-8/H))
    q = sp.Rational(1,2)
    T = sp.Matrix([[h-y-q*x,-(1+q)*y],[-(1+q)*x,h-x+(4-q)*y]])
    assert not sp.expand(T.det()-(h-x-y)*(h-q*x+7*q*y))
    assert (q*sp.Matrix([[1,-3,-3],[-3,11,-1],[-3,-1,11]])).det() == -12
    for a in (1,2,3):
        H = a*(a+1)
        size = 4*H
        p = sp.Matrix([1]*(size+1))
        Q = sp.diag(0,*([2]*size))
        for i in range(1,size+1):
            Q[0,i] = Q[i,0] = -1
        M = sp.eye(size+1) + sp.diag(*list(Q*p))+Q-p*p.T/H
        assert M[1:,1:]*sp.ones(size,1) == sp.zeros(size,1)
        assert M.det(method="domain-ge") != 0
    print("Mixed shortened matrices: symbolic two-letter tests and 8,24,48 high letters")


def leading_matrix(labels,x,Z,d):
    """Leading matrix from (14), with raw sibling directions retained."""
    m,sib,pair,rem,slots,h = center_info(labels,x)
    assert not rem and not pair[0]
    n = labels[x+1]+1
    p = [d[j] for j in slots]
    Y = sum(d[j] for j in sib)
    W, L = Z+sp.Rational(2,m)*Y, Z+Y
    B = W*sp.diag(*(q*L+4*q*q for q in p))
    if m == n == 2:
        B -= (2*Z+Y)*complete(2,p)[1]
        B += hook(2,p)[1]
    else:
        assert n>=4
    r = len(labels)
    A = [h[j] for j in slots]
    b, t = len(sib), len(slots)
    c = (r+1)**(2*r-2)*prod(d[j] for j in sib)*(m//2)**(2+t-1)
    expected = c*bordered(B,A)
    assert expected == direct_moment(labels,x,Z,d,[],b+3*(t-1))


def convolution(x,y,cap):
    out = Counter()
    for i,a in x.items():
        if a:
            for j,b in y.items():
                if i+j<=cap and b:
                    out[i+j] += a*b
    return out


def coefficients(labels,x,d,bound,ratio_siblings):
    m, sib, pair, rem, slots, heights = center_info(labels,x)
    N = len(labels)+1
    f = defaultdict(Counter)
    for v,mult in schur_jet(labels,x,bound).items():
        e, exponent = sum(v)-v[x], v[x]
        if ratio_siblings:
            exponent += sum(v[j] for j in sib)
        mult *= prod(d[j]**v[j] for j in range(N-1) if j!=x)
        mu = tuple(a-N*z for a,z in zip(heights,v))
        f[exponent,e][mu] += mult
    return f


def solve_scalar(f,cap,m,cost=None,Z=0):
    """Use interlacing weights to solve f=epsilon^cost Z for x near -1."""
    D = max(power for power,e in f)
    A = Counter({pair:sum(u.values()) for pair,u in f.items()})
    assert sum(a*(-1)**p for (p,e),a in A.items() if e==0)==0
    power = [Counter({0:(-1)**p}) for p in range(D+1)]
    for step in range(1,cap+1):
        for k in range(2,D+1):
            power[k][step] = sum(power[k-1][j]*power[1][step-j] for j in range(step+1))
        error = sum(a*power[k][step-e] for (k,e),a in A.items() if e<=step)
        new = sp.Rational((Z if cost==step else 0)-error,m//2)
        for k in range(1,D+1):
            power[k][step] += k*(-1)**(k-1)*new
    return power


def determinant_at(f,power,r,L):
    """Determinant of full weight moment matrix along the implicit scalar root."""
    rows = [[Counter() for _ in range(r)] for _ in range(r)]
    for (k,e),T in f.items():
        if e>L:
            continue
        H = [[sum(mult*mu[i]*mu[j] for mu,mult in T.items())
              for j in range(r)] for i in range(r)]
        for j,c in power[k].items():
            if c and j+e<=L:
                for a in range(r):
                    for b in range(r):
                        rows[a][b][e+j] += c*H[a][b]
    partial = {0:Counter({0:1})}
    for i in range(r):
        out = defaultdict(Counter)
        for mask,poly in partial.items():
            for j in range(r):
                if mask & (1<<j):
                    continue
                dest = out[mask | (1<<j)]
                sign = (-1)**(mask >> j).bit_count()
                for k,b in convolution(poly,rows[i][j],L).items():
                    dest[k] += sign*b
        partial = out
    result = partial[(1<<r)-1]
    assert all(not result[j] for j in range(L)), result
    return result[L]


def test_arrivals(labels, x, d, Z):
    m, sib, pair, rem, slots, heights = center_info(labels,x)
    _, groups, _ = data(labels)
    r = len(labels)
    positions = [i for i in range(x+1,r) if labels[i]]
    assert len(positions)>=2 and len(slots)==1 and sib
    n = labels[x+1]+1
    path = [[j for j in range(r) if groups[j] == i+1] for i in positions]
    c = sp.Rational(n,m) * sum(d[j] for j in sib)
    expected = (r+1)**(2*r-2)*(m//2)**2*prod(-d[j] for j in sib)
    s, prev = 1,len(sib)
    for stage,node in enumerate(positions):
        curr = path[stage]
        remain = sum(path[stage:], [])
        s += labels[node]+1
        L = prev+s*(len(remain)-1)
        f = coefficients(labels,x,d,max(L,s),True)
        d0 = tuple(q if i not in curr else 0 for i,q in enumerate(d))
        f0 = coefficients(labels,x,d0,s,True)
        a = solve_scalar(f,s,m)[1]
        b = solve_scalar(f0,s,m)[1]
        val,H = complete(labels[node]+1,[d[j] for j in curr])
        assert all(a[i]==b[i] for i in range(s))
        assert a[s]-b[s]==2*c*val/m, (labels,stage,a[s]-b[s],2*c*val/m)
        B = sp.diag(*(0 if j in slots else Z*d[j] for j in remain))
        B[:len(curr),:len(curr)] -= c*H
        power = solve_scalar(f,L,m,s-1,Z)
        actual = determinant_at(f,power,r,L)
        pred = expected*bordered(B,[heights[j] for j in remain])
        assert actual == pred and pred, (labels,node,actual,pred)
        prev += s
        expected *= -c*H[0,0]
        c *= val
    return len(positions)


def test_late(labels,x,d,Z):
    m, sib, pair, rem, slots, heights = center_info(labels,x)
    assert not rem and m==2
    n = labels[x+1]+1
    assert n>=4 and n%2==0
    Y, p = sum(d[j] for j in sib), [d[j] for j in slots]
    r = len(labels)
    L = len(sib)+(n+1)*(len(slots)-1)
    f = coefficients(labels,x,d,L,False)
    q1,H1 = complete(n,p)
    q2,H2 = hook(n,p)
    base = solve_scalar(f,n+1,m)[1]
    assert base[1] == -Y and all(base[k]==0 for k in range(2,n+1))
    assert base[n+1] == -(n//2)*Y*q1-q2
    power = solve_scalar(f,L,m,n-1,Z)
    actual = determinant_at(f,power,r,L)
    B = sp.diag(*(4*Z*q*q for q in p)) + (n//2)*Y*H1 + H2
    c = (r+1)**(2*r-2)*prod(d[j] for j in sib)
    pred = c*bordered(B,[heights[j] for j in slots])
    assert actual == pred and pred, (labels,actual,pred)


def odd_full():
    d = (2,3,5,7,11,13,17,19)
    count = 0
    for labels,x in [((0,1,1,1),1), ((0,3,1,1,0),1),
                     ((0,1,3,1,0),1), ((0,1,1,1,1),1),
                     ((0,0,1,1,1),2), ((0,1,1,1,0,0),1)]:
        count += test_arrivals(labels,x,d,23)
    print("Arrival tests: scalar root and full determinants at",count,"scales")
    for labels,x in [((0,1,1,0),1), ((0,3,3,0),1),
                     ((0,1,3,0,0),1), ((0,0,1,1,0),2),
                     ((0,1,1,0,0,0),1)]:
        leading_matrix(labels,x,23,d)
    print("Five two-tail linear pencils verified against complete determinants")
    for labels,x in [((0,1,3,0),1), ((0,1,5,0),1),
                     ((0,0,1,3,0),2), ((0,1,3,0,0),1),
                     ((0,1,3,0,0,0),1)]:
        test_late(labels,x,d,23)
    print("Five later pencils including t=2n-4 checked against full determinants")


if __name__=="__main__":
    test_jets()
    low_high()
    resonance()
    odd_full()
