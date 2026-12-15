"""Checks for E6_ALL_FREE_REVIEW.md.  Run with python -B and SymPy.

Use root orbits for the supports and ordinary generating functions for all
label-dependent moments.  No imports from the other E6 checks.
"""

from collections import Counter, defaultdict
from itertools import combinations
import sys

import sympy as s


V = set(range(1, 7))
ADJ = {i: set() for i in V}
for a, b in ((1, 3), (3, 4), (4, 5), (5, 6), (2, 4)):
    ADJ[a].add(b)
    ADJ[b].add(a)
MIRROR = (0, 6, 2, 5, 4, 3, 1)
CARTAN = s.Matrix([[2 if i == j else -int(i in ADJ[j])
                    for j in sorted(V)] for i in sorted(V)])


def orbit(i, inactive):
    """Inactive Weyl orbit of simple root i, in simple coefficients."""
    queue = [tuple(int(k == i) for k in range(7))]
    seen = set(queue)
    for x in queue:
        for j in inactive:
            y = sum(x[k] for k in ADJ[j]) - x[j]
            v = (*x[:j], y, *x[j+1:])
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return seen


def ancestors(i):
    """All paths directed outward from i in the original E6 tree."""
    paths = {i: ()}
    queue = [i]
    for v in queue:
        for u in ADJ[v] - paths.keys():
            paths[u] = (*paths[v], v)
            queue.append(u)
    return paths


def describe(S, i, F):
    name = ''.join(map(str, sorted(S)))
    return name + '.' + str(i), (
        'touch' if i not in F else
        'outer' if len(S) == 2 else
        'bridge' if ADJ[i] <= F else 'free')


def check_diagrams():
    counts, partitions = Counter(), defaultdict(set)
    final = defaultdict(dict)
    for r in range(2, 7):
        for support in combinations(sorted(V), r):
            S = set(support)
            nrays = sum(len(orbit(i, V-S)) for i in S)
            assert nrays >= 6
            if nrays == 6:
                counts['simple'] += 1
                continue
            counts['mixed'] += 1
            F = {i for i in S if ADJ[i] <= S}
            for i in S:
                name, kind = describe(S, i, F)
                counts[kind] += 1
                if name > describe({MIRROR[v] for v in S}, MIRROR[i],
                                   {MIRROR[v] for v in F})[0]:
                    continue
                partitions[kind].add(name)
                if kind != 'free':
                    continue
                j, = ADJ[i] - F
                assert ADJ[i] == ({j, 1} if i == 3 else {j})
                path = ancestors(i)
                used = set().union(*(path[v] for v in S))
                leaves = S - used
                # A last angular satellite is disjoint from every
                # inactive component attached to an earlier active.
                early = V - S
                late = {b for b in early
                        if next(v for v in reversed(path[b]) if v in S)
                        in leaves}
                if j in leaves:
                    final['j'][name] = leaves
                elif late:
                    assert late == {6} and 5 in leaves
                    final['satellite'][name] = leaves
                elif len(leaves) > 1:
                    final['scalars'][name] = leaves
    assert counts == Counter(simple=12, mixed=45, touch=100, outer=3,
                             bridge=6, free=27)
    assert partitions['outer'] == {'13.1', '24.2'}
    assert partitions['bridge'] == {'134.1', '1346.1', '12346.1'}
    assert partitions['free'] == set("""
        123.1 124.2 134.3 135.1 136.1 1235.1 1236.1 1245.2
        1246.2 1346.3 1356.1 12346.2 12346.3 12356.1
    """.split())
    assert final['j'] == {'134.3': {1, 4}}
    assert final['satellite'] == {
        '135.1': {5}, '1235.1': {2, 5}, '1245.2': {1, 5}}
    assert final['scalars'] == {
        '1236.1': {2, 6}, '1246.2': {1, 6}, '1346.3': {1, 6},
        '12346.2': {1, 6}, '12346.3': {1, 2, 6}, '12356.1': {2, 6}}
    diff = s.Matrix([[-1, 3, 1, 3, 2, 1]])
    assert diff * CARTAN == s.Matrix([[-3, 3, 0, 0, 0, 0]])
    print('Inactive orbits and final positions:', dict(counts))


n, z, y = s.symbols('n z y')


def theta(f):
    return z * s.diff(f, z)


def gf(poly, rate=1):
    """Sum P(n) (rate*z)^n for every n >= 0 in the binomial basis."""
    p = s.Poly(s.cancel(poly), n)
    d = p.degree()
    row = [p.eval(i) for i in range(d+1)]
    q = rate*z
    out = 0
    for k in range(d+1):
        out += row[0] * q**k * (1-q)**(d-k)
        row = [s.expand(b-a) for a, b in zip(row, row[1:])]
    return out/(1-q)**(d+1)


def zero(f):
    return s.expand(s.together(f).as_numer_denom()[0]) == 0


def check_angles():
    H = 1/((1-y*z)*(1-z)**2)
    for blue in (0, 1):
        if not blue:
            Q = H + theta(H)
            m1 = n*(n+1)**2*(n+2)**2/6
            m2 = n*(n+1)**2*(n+2)*(n+3)/4
            ratio = (2*n+3)/5
            a, b = 2*(n+1)**2*(n+3)*(3*n-2)/9, 4*(n+1)**2*(n+3)/9
        else:
            Q = (y+2)*(2*H+theta(H)) - 2*(H-1)/z
            m1 = n*(n+1)**2*(n+2)*(n+3)/2
            m2 = n*(n+1)*(n+2)*(3*n*n+13*n+16)/4
            ratio = (n+4)*(6*n*n+11*n-1)/(5*(3*n*n+13*n+16))
            a = (n+1)*(n+2)*(9*n*n+45*n-10)/9
            b = (n+1)*(n+2)*(6*n+10)/9
        # A1 moment from the symmetric pairs of weights.
        d = lambda k: (k+1)*(k+2)/2
        h = lambda k: k*(k+1)*(k+2)/3
        calc = (h(n-1)*d(n+1) + h(n+1)*(3*d(n)-d(n+1))
                if blue else h(n)*d(n))
        assert s.expand(calc-m1) == 0
        # Radial A2 moments. Retain b^(n+blue) from (b^2,b^-1,b^-1).
        radial = lambda f: 3*y*s.diff(f, y) - theta(f) - blue*f
        m = radial(radial(Q))
        assert zero(m.subs(y, 1) - gf(m2))
        assert zero(radial(m).subs(y, 1) - gf(m2*ratio))
        pole = -s.Rational(1, 2)
        assert zero(m.subs(y, pole) - gf(a) - gf(b, pole))
        for p in (2*m1-m2, m2*(ratio-1), a-b, b):
            assert all(c > 0 for c in s.Poly(
                s.cancel(p).subs(n, n+2+blue), n).all_coeffs())
    print('A1 and A2 moment, splitting and radial-pole identities passed')


def check_satellite():
    u, v, m, t, a, C, Cp, Cpp = s.symbols('u v m t a C Cp Cpp')
    H = 1/((1-u*z)*(1-v*z))
    line = {u: 1, v: -1}
    log = lambda x, f: x*s.diff(f, x)
    minus = lambda f: log(u, f) - log(v, f)
    second = minus(minus(H))
    # Compare all m at once. The even terms of second survive on the
    # line. The odd terms need one ordinary v-derivative there.
    target = m*(m+2)
    assert zero(second.subs(line) - gf(target.subs(m, n))*s.Rational(1, 2)
                - gf(target.subs(m, n), -1)*s.Rational(1, 2))
    odd = lambda f: (f-f.subs(z, -z))/2
    r = (n+1)*((n+1)**2-3)/2
    assert zero(odd(s.diff(second, v).subs(line)) - odd(gf(r)))
    assert zero(minus(H).subs(line) - odd(gf(n+1)))
    # First v-variation in the off diagonal of the restricted pencil.
    cross = s.diff(log(v, log(v, H)-log(u, H)), v).subs(v, 0)
    target = (gf(2-n-n*n, u) - 2)/u
    assert zero(cross - theta(theta(H.subs(v, 0)))/u - target)
    # Contract the first-order moving directions directly, dropping
    # the common power of the mass at j. A factor z corrects the index
    # shift in the two degree-(m+1) displacement terms.
    e0 = s.Matrix([a, -a])
    e1 = s.Matrix([-t*v, t*u])

    def bilinear(f, left, right):
        hess = s.Matrix([[log(i, log(j, f)) for j in (u, v)] for i in (u, v)])
        return (left.T*hess*right)[0].subs(line)

    correction = -Cp*u*v*z*H - Cpp*(H-1)/z
    num = 2*bilinear(C*H, e0, e1) + bilinear(correction, e0, e0)
    den = (2*bilinear(t*(u+v), e0, e1)
           + bilinear(t*(u*u+v*v)/2, e0, e0))
    expected = ((n-1)*Cp - (n+3)*Cpp - 2*C*((n+1)**2-3)
                - (2*t/a)*C*(n+2)*(n-1))
    diff = num - C*gf(r)*den/t - gf(a*a*(n+1)*expected)
    assert zero(odd(diff))
    print('Satellite crossing, even moments and all odd residuals passed')


def predict_raw(S, i, j, child, n0, m, zeta):
    """Original, uncentered lowering letters of check_e6_all_free_raw.py."""
    p = 1009
    letters = (0, 2, 3, 5, 7, 11, -1)
    N = n0 + int(n0 == 3)
    d = [3 if k == i else n0 if k == j else m if k == 5
         else 2 if k == child else 1 for k in sorted(V)]
    heights = CARTAN.inv()*s.Matrix([x-1 for x in d])

    def mod(f):
        a0, b0 = s.sympify(f).as_numer_denom()
        return int(a0)*pow(int(b0), -1, p) % p

    a = mod(heights[4]/2)
    beta = 3*pow(zeta-1, -1, p) % p
    b, c = s.symbols('b c')
    x = letters[3 if j == 4 else 4]
    D0 = 2*(1-zeta)*(1-x)
    angular = [b]
    alphabet = [1, b]
    if S == '135':
        angular.append(c)
        alphabet.append(b*c)
        D0 *= (1-letters[2])*(1-letters[2]*x)

    def evaluate(f):
        return int(s.sympify(f).subs({b: x, c: letters[2]})) % p

    def h(k):
        val = [1]+[0]*k
        for w in alphabet:
            for r in range(k):
                val[r+1] += w*val[r]
        return val[k]

    def corrected(k):
        return h(1)*h(k-1) - h(k)

    Q = h(n0) if n0 == 2 else corrected(N)
    B = (1+zeta if n0 == 2 else -1)*letters[j]**N

    def der(f, r):
        return angular[r-1]*s.diff(f, angular[r-1]) if r else N*f

    size = 1 + len(angular)
    Mq = s.Matrix(size, size, lambda r, l: B*evaluate(der(der(Q, r), l)))

    def bracket(k):
        return B*evaluate(Q*h(k) - int(n0 == 2)*h(n0+k))

    Mt = 4*bracket(2)*letters[child]**2 if child else 1
    if S == '1245':
        L = G = 1
        C = Cp = B*evaluate(Q)
        Cpp = 0
    else:
        L = evaluate(h(1))
        G = evaluate(sum(w*w for w in alphabet))
        C, Cp = bracket(m), bracket(m+1)
        Cpp = B*evaluate(Q*corrected(m+1) + int(n0 == 3)*corrected(N+m+1))
    R0 = C*(m+1)*((m+1)**2-3)*pow(2*L, -1, p)*letters[5]**(m-1)
    residual = ((m-1)*Cp - (m+3)*Cpp
                - 2*G*pow(L, -1, p)*C*((m+1)**2-3)
                - 2*L*pow(a, -1, p)*C*(m+2)*(m-1))
    extra = -a*a*(m+1)*residual*letters[5]**(m+1)
    if child and m == 3:
        coupling = mod(heights[child-1])*C*(m+1)*(m+2)*(m-1)
        extra += coupling**2*pow(4*Mt, -1, p)*letters[5]**(2*m)
    coeff = pow(D0, 12, p)*beta**2*int(Mq.det())*Mt*extra
    return 4*N+m+2*int(bool(child)), R0 % p, coeff % p


def check_raw(lines):
    data = {}
    for line in lines:
        S, k, m, D, R, value = line.split()
        data[S, int(k), int(m)] = (int(D), int(R), int(value))
    # Allow either primitive third root chosen by the Sage installation.
    roots = [x for x in range(2, 1009) if pow(x, 3, 1009) == 1]
    rows = [('135', 1, 3, None), ('1235', 1, 3, 2), ('1245', 2, 4, 1)]
    for zeta in roots:
        predicted = {(row[0], k, m): predict_raw(*row, k, m, zeta)
                     for row in rows for k in (2, 3) for m in (3, 5)}
        if predicted == data:
            print('12 raw determinant leading roots and next coefficients passed')
            return
    raise AssertionError('Raw determinant values disagree with the expansion')


if __name__ == '__main__':
    check_diagrams()
    check_angles()
    check_satellite()
    if '--raw' in sys.argv:
        check_raw(sys.stdin)
