"""Independent checks of final E6 coefficients in E6_ALL_FREE.md §§5-6.

Use uncentered root variables, summing shifted alternants directly.
Only the two relevant active nodes survive, with independent symbolic
shifted labels n and m. This calculation does not call the global
coset enumeration, the tensor-product rules or the angular formulas.
"""
from collections import defaultdict
from itertools import product
from math import prod
import sympy as sp

n, m = sp.symbols("n m")
nodes = set(range(1, 7))
nbr = {i: set() for i in nodes}
for i, j in [(1,3),(3,4),(4,5),(5,6),(2,4)]:
    nbr[i].add(j)
    nbr[j].add(i)
X = (None, *sp.symbols("x1:7"))
ZERO = (0, 0, 0)
ONE = (1, 0, 0)
N = (0, 1, 0)
M = (0, 0, 1)


def add(*vs):
    return tuple(sum(row) for row in zip(*vs))


def sub(v, w):
    return tuple(a-b for a,b in zip(v,w))


def poly(v):
    return v[0]+n*v[1]+m*v[2]


def orbit(j, k, b):
    """Reflect the dominant shifted point on the retained subdiagram.

    Coordinates are triples for the constant, n, m coefficients of
    simple deficits. Traversing *only* length-increasing steps recovers
    the parabolic orbit. All shifted labels are positive.
    """
    labels = {j:N, k:M, **{t:ONE for t in b}}
    start = (ZERO,)*7
    todo = [(start, 1)]
    seen = {start: 1}
    for d, sign in todo:
        for i, label in labels.items():
            r = sub(add(label, *(d[t] for t in nbr[i])), d[i])
            diff = sub(r, d[i])
            assert diff != ZERO and min(diff)*max(diff) >= 0
            if min(diff) < 0:
                continue
            e = (*d[:i], r, *d[i+1:])
            if e not in seen:
                seen[e] = -sign
                todo.append((e, -sign))
            else:
                assert seen[e] == -sign
    return todo


def data(j, k, b):
    # A zero transverse row forces the corresponding reflection absent.
    # A nonzero row has own coefficient at least one.
    for d, sign in orbit(j, k, b):
        assert (d[j] == ZERO or d[j][1] > 0)
        assert (d[k] == ZERO or d[k][2] > 0)
        if d[j] not in (ZERO, N, add(N,ONE)):
            continue
        if d[k] not in (ZERO, M, add(M,ONE)):
            continue
        yield d, sign


def linearize(f, b, bound=2):
    """Keep only total inactive degree <= bound."""
    p = sp.Poly(sp.expand(f), *(X[t] for t in sorted(b)))
    return sum(v*prod(X[t]**r for t,r in zip(sorted(b), e))
               for e,v in p.terms() if sum(e)<=bound)


def first_ratio(k, b):
    # Inactive degrees <=2 of the normalized first layer in k.
    out = 0
    for ds in product(range(3), repeat=len(b)):
        if sum(ds)>2:
            continue
        w = dict(zip(sorted(b), ds))
        w[k] = 1
        norm = sum(2*z*z - sum(z*w.get(l,0) for l in nbr[t])
                   for t,z in w.items())
        if norm==2:
            out += prod(X[t]**z for t,z in w.items() if t!=k)
    return out


def two_jets(j, k, b):
    # Extract the constant, individual, and joint numerators *before*
    # division by the inactive denominator, to angular order two.
    out = defaultdict(int)
    for d, sign in data(j, k, b):
        inactive = add(*(d[t] for t in b))
        if inactive[0]+2*inactive[1]+2*inactive[2]>2:
            continue
        # A potential dependence on n or m at total degree two would
        # require a separate boundary test at label 2.
        assert inactive[1:]==(0,0)
        out[d[j], d[k]] += sign*prod(X[t]**d[t][0] for t in b)
    T = first_ratio(k,b)-1
    inv = 1-m*T+m*(m+1)*T**2/2
    for e in [N, add(N,ONE)]:
        # The shared scalar factor from the center is common. Multiply
        # by F0^2 to clear the two copies of the inactive denominator.
        C = out[e,M]*out[ZERO,ZERO]-out[e,ZERO]*out[ZERO,M]
        left = linearize(C*inv,b)
        ref = linearize(out[e,ZERO]*out[ZERO,ZERO], b)
        yield sp.expand(left), sp.expand(ref)


def nonproportional(f, g, b):
    # One two-row minor nonzero for all shifted labels m >= 2 suffices.
    xx = [X[t] for t in sorted(b)]
    A = sp.Poly(f, *xx).as_dict()
    B = sp.Poly(g, *xx).as_dict()
    for e, a in A.items():
        for t, z in B.items():
            c = sp.expand(a*z-A.get(t,0)*B.get(e,0))
            if not c:
                continue
            vals = sp.Poly(c.subs(m,m+2), m).coeffs()
            if all(v>0 for v in vals) or all(v<0 for v in vals):
                return c
    raise AssertionError((f,g))


def final_pairs():
    # 0 = a direct scalar or the free p, dropping constant multipliers.
    for key, j, k, l, b in [
        ('1236',3,2,6,{4,5}),('1246',4,1,6,{3,5}),
        ('12346',4,6,0,{5}),('1346',4,6,0,{2,5})]:
        h = list(two_jets(j,k,b))
        if l:
            h2 = list(two_jets(j,l,b))
            assert all(a[1]==c[1] for a,c in zip(h,h2))
        else:
            h2 = [(c,c) for a,c in h]
        for phase, ((f,_),(g,_)) in enumerate(zip(h,h2)):
            print(key, 'blue' if phase else 'red', 'minor',
                  nonproportional(f,g,b))


def leading_satellite(j,k,b):
    # Set all inactive angles apart from 6 to identity. For each fixed
    # exponent at 6 use leading Taylor coefficients of the alternant in
    # the other inactive simple letters x_t=exp(-s). Only A1 or A2
    # occurs. Their positive root counts are 1 and 3.
    angular = b-{6}
    assert len(angular) in (1,2)
    order = 1 if len(angular)==1 else 3
    out = defaultdict(int)
    for d, sign in data(j,k,b):
        if d[6][0]+2*(d[6][1]+d[6][2])>1:
            continue
        assert d[6][1:]==(0,0)
        h = -sum(poly(d[t]) for t in angular)
        for r in range(order+1):
            out[d[j],d[k],d[6][0],r] += sign*h**r
    assert all(not sp.expand(a) for (i,j,t,r), a in out.items() if r<order)
    def f(a,b,t):
        return sp.cancel(out[a,b,t,order] / sp.Integer(out[ZERO,ZERO,0,order]))
    for e in (N,add(N,ONE)):
        def ratio(d,t):
            return sp.factor(f(e,d,t)-f(e,ZERO,0)*f(ZERO,d,t))
        assert not ratio(M,1)
        # In satellite letters u,v the x6=v/u coefficients before
        # dividing by 1-x6 are 1,0 for h_{m+1} and 0,1 for uv h_{m-1}.
        c = ratio(M,0)
        cp = -ratio(add(M,ONE),1)
        cpp = -ratio(add(M,ONE),0)
        sign = -1 if e==N else 1
        def ok(z):
            shifted = sp.expand(z.subs({n:n+2+int(e!=N), m:m+3}))
            return all(v>0 for v in sp.Poly(shifted, n, m).coeffs())
        assert ok(sign*c) and ok(sign*cp) and ok(sign*(2*c-cp))
        assert not cpp or ok(sign*cpp)
        print('satellite', j,k,sorted(b),'blue' if e!=N else 'red',
              *[sp.factor(z) for z in (c,cp,cpp)])


if __name__ == '__main__':
    final_pairs()
    for j,k,b in [(3,5,{2,4,6}),(3,5,{4,6}),(4,5,{3,6})]:
        leading_satellite(j,k,b)
