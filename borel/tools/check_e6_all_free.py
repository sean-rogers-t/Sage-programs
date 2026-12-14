"""Uniform checks for the free E6 edges.

Run python -B tools/check_e6_all_free.py (SymPy), or use sage -python.
No label specialization is used in the Weyl numerator check.
"""
from collections import defaultdict
from itertools import combinations
from math import comb, prod
from fractions import Fraction as Q
import sympy as sp

V = set(range(1, 7))
NB = {i: set() for i in V}
for i, j in ((1, 3), (3, 4), (4, 5), (5, 6), (4, 2)):
    NB[i].add(j)
    NB[j].add(i)
# support and center, then nonfree neighbor, first subsequent positions,
# last position if present, final satellite if present, private components
DATA = {
    ('123', 1): (3, '2', '', '', ''),
    ('124', 2): (4, '1', '', '', '56'),
    ('134', 3): (4, '', '', '', '2 56'),
    ('135', 1): (3, '5', '', '6', ''),
    ('136', 1): (3, '6', '', '', ''),
    ('1235', 1): (3, '25', '', '6', ''),
    ('1236', 1): (3, '26', '', '', ''),
    ('1245', 2): (4, '15', '', '6', ''),
    ('1246', 2): (4, '16', '', '', ''),
    ('1346', 3): (4, '6', '', '', '2'),
    ('1356', 1): (3, '5', '6', '', ''),
    ('12346', 2): (4, '36', '1', '', ''),
    ('12346', 3): (4, '26', '', '', ''),
    ('12356', 1): (3, '25', '6', '', ''),
}


def name(s):
    return ''.join(map(str, sorted(s)))


def mirror(i):
    return (None, 6, 2, 5, 4, 3, 1)[i]


def components(s):
    rem = V-set(s)
    while rem:
        z = {min(rem)}
        while True:
            y = z | ({j for k in z for j in NB[k]} & rem)
            if z == y:
                break
            z = y
        rem -= z
        yield z


def shapes():
    seen = set()
    for m in range(3, 7):
        for s in combinations(sorted(V), m):
            S = set(s)
            comp = list(components(S))
            if (all(len([i for i in S if NB[i]&b]) == 1
                    and max(len(NB[j]&b)+int(bool(NB[j]&S))
                            for j in b) <= 2 for b in comp)
                    and all(len(NB[i]-S) <= 1 for i in S)):
                continue
            for i in s:
                if NB[i]-S:
                    continue
                adj = [j for j in NB[i] if NB[j]-S]
                if not adj:
                    continue
                if (name(S), i) > (name(map(mirror, S)), mirror(i)):
                    continue
                j, = adj
                assert NB[i] == ({1, j} if i == 3 else {j})
                bs = [b for b in comp if b&NB[j]]
                a = {k for k in S-{i, j}-NB[i]
                     if k in NB[j] or any(b&NB[k] for b in bs)}
                tail = S-{i}-NB[i]-a
                sat = (V-S)-set().union(*bs)
                private = [name(b) for b in bs if not any(NB[k]&b for k in a)]
                if sat:
                    assert sat == {6} and NB[6] == {5} and 5 in a
                if tail:
                    t, = tail
                    k, = NB[t]
                    assert k in a and not sat
                key = (name(s), i)
                assert DATA[key] == (j, name(a), name(tail), name(sat),
                                     ' '.join(sorted(private)))
                seen.add(key)
    assert seen == set(DATA)


# Index rows from 1. D_ij is the simple coefficient at i of (1-w)omega_j.
ZERO = (0,)*7
UNIT = [tuple(int(j == i) for j in range(7)) for i in range(7)]
START = (ZERO,)*7


def reflect(d, i):
    r = tuple(a-b+sum(h) for a, b, *h in
              zip(UNIT[i], d[i], *(d[j] for j in NB[i])))
    return (*d[:i], r, *d[i+1:])


def cosets():
    # Enumerate the whole group by the orbit of the fundamental frame.
    queue = [(START, 1)]
    seen = {START}
    for d, sign in queue:
        for i in range(1, 7):
            e = reflect(d, i)
            if e not in seen:
                seen.add(e)
                queue.append((e, -sign))
    assert len(queue) == 51840
    return queue


def predicted(s, i):
    S = set(map(int, s))
    # For transverse cost at most n_j+1 in each used letter j,
    # each term is an independent active subset, preceded by an
    # independent subset of attached inactive reflections.
    want = set()
    for m in range(len(S-{i})+1):
        for chosen in combinations(sorted(S-{i}), m):
            A = set(chosen)
            if any(NB[j]&A for j in A):
                continue
            linked = [b for b in V-S if NB[b]&A]
            for r in range(len(linked)+1):
                for pre in combinations(linked, r):
                    B = set(pre)
                    if any(NB[b]&B for b in B):
                        continue
                    if any(len(NB[j]&B)>1 for j in A):
                        continue
                    d = START
                    for b in (*pre, *chosen):
                        d = reflect(d, b)
                    want.add((d, (-1)**(m+r)))
    return want


def check_numerator():
    # For any nonzero transverse row the own coefficient is positive.
    # The minimum label is 2 at an active node, 1 at an inactive node.
    # Restrict to representatives with no left descent in the retained
    # Levi, using w(rho) for the sign. No representative can disappear
    # accidentally through label coincidences.
    by_desc = defaultdict(list)
    for d, sign in cosets():
        deficit = [sum(r) for r in d]
        descent = {i for i in V if 1+sum(deficit[b] for b in NB[i])
                   - 2*deficit[i] < 0}
        assert all(d[j][j] or d[j] == ZERO for j in V)
        by_desc[frozenset(descent)].append((d, sign))
    for key in DATA:
        s, i = key
        S = set(map(int, s))
        active = S-{i}
        want = predicted(s, i)
        got = {(d, sign) for desc, items in by_desc.items() if desc <= active
               for d, sign in items
               if all(sum(d[j])+sum(d[j][b] for b in S) <= 3
                      for j in active)}
        assert got == want, (s, i, len(got), len(want))
        print(s, i, 'retained cosets', len(got))


def irr3_line(a, b):
    """GL3 highest partition (a,b,0), interlacing to GL2."""
    terms = defaultdict(int)
    for r in range(b, a+1):
        for s in range(b+1):
            terms[a+b-r-s] += r-s+1
    return terms


def h2_moment(d, power):
    return sum((2*k-d)**power for k in range(d+1))


def axis_formulas():
    n, y, u, t = sp.symbols('n y u t')
    # h_n(y,1,1) with u = y**n, and derivatives at y != 1.
    h = (n+1-(n+2)*y+u*y**2)/(1-y)**2
    h_next = h.subs(n, n+1).subs(u, y*u)
    # Expand independently through order three at y = 1.
    def jet(m):
        return sum(prod(m+2-i for i in range(j+2))*t**j/sp.factorial(j+2)
                   for j in range(4))
    for blue in (False, True):
        k = n+int(blue)
        if blue:
            f = (n+2)*(2+y)*h-2*h_next
            a = (n+2)*(3+t)*jet(n)-2*jet(n+1)
            axis = (n+1)*(n+2)*(9*n**2+45*n-10+(6*n+10)*u)/9
            m1 = n*(n+1)**2*(n+2)*(n+3)/2
            m2 = n*(n+1)*(n+2)*(3*n**2+13*n+16)/4
            ratio = (n+4)*(6*n**2+11*n-1)/(5*(3*n**2+13*n+16))
        else:
            f, a = (n+1)*h, (n+1)*jet(n)
            axis = 2*(n+1)**2*(n+3)*(3*n-2+2*u)/9
            m1 = n*(n+1)**2*(n+2)**2/6
            m2 = n*(n+1)**2*(n+2)*(n+3)/4
            ratio = (2*n+3)/5
        for _ in range(2):
            f = sp.cancel(3*(y*sp.diff(f, y)+n*u*sp.diff(f, u))-k*f)
            a = sp.expand(3*(t+1)*sp.diff(a, t)-k*a)
        assert not sp.cancel(f.subs(y, -sp.Rational(1, 2))-axis)
        assert not sp.cancel(a.subs(t, 0)-m2)
        assert not sp.cancel((3*(t+1)*sp.diff(a, t)-k*a).subs(t, 0)-m2*ratio)
        for expr in (2*m1-m2, m2*(ratio-1), axis.subs(u, -1), sp.diff(axis, u)):
            assert all(c > 0 for c in sp.Poly(
                sp.cancel(expr).subs(n, n+2+int(blue)), n).all_coeffs())
        # Additional, independent evaluations by GL3 -> GL2 interlacing.
        for d in range(2+int(blue), 16):
            data = [(d-1, d+1, 0), (d+1, d, 1)] if blue else [(d, d, 0)]
            L = d+int(blue)
            def moment(p, z=1):
                return sum((e+1)*sum(v*z**j*(3*j-L)**p
                                    for j, v in irr3_line(a1, a2).items())
                           for e, a1, a2 in data)
            assert m1.subs(n, d) == sum(
                h2_moment(e, 2)*sum(irr3_line(a1, a2).values())
                for e, a1, a2 in data)
            assert m2.subs(n, d) == moment(2)
            assert (ratio*m2).subs(n, d) == moment(3)
            assert axis.subs({n: d, u: sp.Rational(-1, 2)**d}) == moment(2, Q(-1, 2))
    print('private angular moments and poles passed')


def satellites():
    # r is the shifted label at the first neighbor, m at the satellite parent.
    r, m = sp.symbols('r m')
    for t in (2, 3):
        D = lambda d: prod(d+j for j in range(1, t))/sp.factorial(t-1)
        c = D(r)*D(m)-D(r+m)
        cp = D(r)*D(m+1)-D(r+m+1)
        for p in (c, 2*c-cp, 2*D(m)-D(m+1)):
            assert all(z > 0 for z in sp.Poly(
                sp.expand(p.subs({r: r+2, m: m+3})), r, m).coeffs())
    # Compare the second eigenvalue coefficient at the last pair.
    p, q = sp.symbols('p q')
    a, L, g, e, b = sp.symbols('a L g e b')
    for d in range(3, 20, 2):
        h = lambda k: sum(p**j*q**(k-j) for j in range(k+1))
        def logder(f, z):
            return z*sp.diff(f, z)
        def hess(f):
            return sp.Matrix([[logder(logder(f, v), w) for w in (p, q)]
                              for v in (p, q)])
        v = sp.Matrix([a, -a])
        u = sp.Matrix([-L*q, L*p])
        R0 = ((v.T*hess(h(d))*v)[0]/(a**2*L*(p+q))).cancel()
        n1 = (2*v.T*hess(h(d))*u-v.T*hess(e*p*q*h(d-1)+b*h(d+1))*v)[0]
        d1 = (2*v.T*hess(L*(p+q))*u+v.T*hess(g*(p**2+q**2))*v)[0]
        spec = {p: 1, q: -1}
        assert not sp.cancel(R0.subs(spec)-(d+1)*((d+1)**2-3)/(2*L))
        assert not sp.cancel(n1.subs(spec)-2*a*L*d*(d+1)
                             -a**2*(e*(d*d-1)-b*(d+1)*(d+3)))
        assert not sp.cancel(d1.subs(spec)-8*a*a*g-4*a*L**2)
    print('last satellite sign and next coefficient passed')


def height_test():
    C = sp.Matrix([[2 if i == j else -int(i in NB[j]) for j in sorted(V)]
                   for i in sorted(V)])
    inv = C.inv()
    diff = inv[1, :]-inv[0, :]
    assert diff[0]+diff[1] > 0 and all(diff[j-1] > 0 for j in (3,4,6))
    print('competing leaf heights passed')


if __name__ == '__main__':
    shapes()
    check_numerator()
    axis_formulas()
    satellites()
    height_test()
