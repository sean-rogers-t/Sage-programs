"""Finite checks for E7_ALL_BRANCH.md. Run with Python and SymPy."""
from itertools import combinations, product
from math import prod
import sympy as s

nodes = set(range(1, 8))
edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
C = 2 * s.eye(7)
for i, j in edges:
    C[i-1, j-1] = C[j-1, i-1] = -1
D = C.inv()
assert C.det() == 2


def adj(i):
    return {j for j in nodes if C[i-1, j-1] == -1}


def components(S):
    unused = nodes.difference(S)
    while unused:
        h = {min(unused)}
        while True:
            more = set().union(*map(adj, h)).intersection(unused).difference(h)
            if not more:
                break
            h.update(more)
        unused -= h
        if max(len(adj(i) & h) for i in h) == 3:
            d = {(2, 3, 4, 5): (3, 4, 2, 5),
                 (1, 2, 3, 4, 5): (1, 3, 4, 2, 5),
                 (2, 3, 4, 5, 6): (6, 5, 4, 2, 3)}[tuple(sorted(h))]
            yield d, "D", {i: d.index(min(h & adj(i))) + 1 for i in S if adj(i) & h}
            continue
        chain = [min(i for i in h if len(adj(i) & h) <= 1)]
        while set(chain) != h:
            chain.append(next(iter((adj(chain[-1]) & h) - set(chain))))
        J = {i: chain.index(next(iter(adj(i) & h))) + 1 for i in S if adj(i) & h}
        yield tuple(chain), len(chain) + 1, J


def simple(arms):
    return (all(n != 'D' and len(J) == 1 and next(iter(J.values())) in (1, n-1)
                for h, n, J in arms)
            and len({next(iter(J)) for h, n, J in arms}) == len(arms))


def defining(arms):
    return all(n != 'D' and len(set(J.values())) == 1
               and next(iter(J.values())) in (1, n-1) for h, n, J in arms)


def supports():
    for r in range(2, 8):
        for S in combinations(sorted(nodes), r):
            arms = list(components(S))
            if not simple(arms):
                yield S, arms


def lower_coeffs(S, arms):
    w = s.zeros(1, 7)
    for i in S:
        if not defining(arms):
            w[i-1] = 4
        else:
            w[i-1] = 1 + sum(i in J for h, n, J in arms) - int(any(set(J) == {i} for h, n, J in arms))
    return w*D


def roots():
    result = [tuple(s.eye(7)[:, i]) for i in range(7)]
    for r in result:
        for i in nodes:
            a = list(r)
            a[i-1] = sum(r[j-1] for j in adj(i))-r[i-1]
            if tuple(a) not in result:
                result.append(tuple(a))
    assert len(result) == 126
    return [(r, C*s.Matrix(r)) for r in result if sum(r) > 0]


def model(h, n, k):
    if n != 'D':
        return {tuple(int(i+1 in I)-int(i in I) for i in range(n-1))
                for I in combinations(range(n), k)}
    d = len(h)
    delta = s.zeros(d)
    for i in range(d-1):
        delta[i, i], delta[i, i+1] = 1, -1
    delta[d-1, d-2], delta[d-1, d-1] = 1, 1
    assert delta*delta.T == C.extract([j-1 for j in h], [j-1 for j in h])
    if k == 1:
        return {tuple(e*delta[:, i]) for i in range(d) for e in (1, -1)}
    assert k == d
    # The negative highest spin weight. D5 is switched to the other
    # chirality in our stationary formulas by inverting one coordinate.
    return {tuple(delta*s.Matrix(y)/2) for y in product((-1, 1), repeat=d)
            if prod(y) == (-1)**d}


def check_layers(S, arms, positive):
    for i in S:
        section = [w for r, w in positive if r[i-1] == 1 and sum(r[j-1] for j in S) == 1]
        data = [tuple(w[k-1] for h, n, J in arms for k in h) for w in section]
        proposed = [model(h, n, J[i]) if i in J else {(0,)*len(h)} for h, n, J in arms]
        assert set(data) == {sum(row, ()) for row in product(*proposed)}
        assert len(data) == prod(map(len, proposed))
    if len(S) == 2:
        i, j = S
        for h, n, J in arms:
            if len(J) != 2:
                continue
            if n == 'D':
                assert set(J.values()) == {1, len(h)}
                ratio = s.Rational(len(h), 4)
            else:
                ratio = s.Rational(J[i]*(n-J[i]), J[j]*(n-J[j]))
            if ratio == 1:
                diffs = [D[i-1, a-1]-D[j-1, a-1] for a in S]
                assert any(diffs) and prod(diffs) >= 0
            else:
                assert max(ratio, 1/ratio) in (
                    s.Rational(4, 3), s.Rational(3, 2), s.Rational(8, 5),
                    s.Rational(9, 5), s.Rational(5, 4))
    w = lower_coeffs(S, arms)
    for i in S:
        assert w[i-1] >= 10 and w[i-1]**2 >= 64*D[i-1, i-1]


def check_patterns():
    positive = roots()
    patterns = {}
    for S, arms in supports():
        check_layers(S, arms, positive)
        main = [row for row in arms if not defining([row])]
        if main:
            (h, n, J), = main
            if n == 'D':
                key = 'D'+str(len(h))+('vs' if len(J) == 2 else 's')
            else:
                ks = min(sorted(J.values()), sorted(n-j for j in J.values()))
                key = 'A'+str(n-1)+''.join(map(str, ks))
            patterns.setdefault(key, []).append(''.join(map(str, S)))
    assert len(list(supports())) == 103
    expected = {
        'A212': '47 147 247 347 1247 1347 2347 12347',
        'A2112': '125 236 1236 1256 1257 2367 12367 12567',
        'A312': '15 36 136 156 157 367 1367 1567',
        'A3113': '237 1237', 'A3123': '126 1267',
        'A412': '26 267', 'A413': '37 137', 'A4124': '127',
        'A42': '56 57 567', 'A512': '12', 'A513': '27', 'A52': '13',
        'D4vs': '16 167', 'D5vs': '17', 'D5s': '67',
    }
    assert patterns == {k: v.split() for k, v in expected.items()}
    assert sum(map(len, patterns.values())) == 43


def check_elementary():
    t, u = s.symbols("t u", nonzero=True)
    for n in (3, 4, 5, 6):
        for k in range(1, n):
            x = [t, u, 1/u] + [1]*(n-3)
            e = sum(prod(row) for row in combinations(x, k))
            e0 = e.subs(u, 1)
            f = n-k+k*t
            assert not s.cancel(t*s.diff(e0, t)/e0 - s.Rational(k, n)
                                - k*(n-k)*(t-1)/(n*f))
            assert not s.diff(e, u).subs(u, 1)
            perp = s.diff(e, u, 2).subs(u, 1)/(2*e0)
            assert not s.cancel(perp - k*(n-k)*(f-1-t)/((n-1)*(n-2)*f))
    for n in (5, 6):
        for k in range(2, n-1):
            r = -s.Rational(n-k-1, k-1)
            x = [1]*(n-k)+[r]*k
            G, H, V = s.zeros(n, 1), s.zeros(n), 0
            for i, j in combinations(range(n), 2):
                w = s.eye(n)[:, i]+s.eye(n)[:, j]-s.ones(n, 1)*s.Rational(2, n)
                c = x[i]*x[j]
                G += c*w
                H += c*w*w.T
                V += c
            assert not any(G) and H.rank() == n-1
            assert V == n*r/2 and abs(V)**n < s.binomial(n, 2)**n * prod(x)**2


def check_spin():
    x, a, b = s.symbols("x a b", nonzero=True)
    t = x**2
    X = t+1/t
    for n in (4, 5):
        V = [e*s.eye(n)[:, i] for i in range(n) for e in (-1, 1)]
        W = [s.Matrix(row)/2 for row in product((-1, 1), repeat=n) if prod(row) == 1]
        for weights, mu, h in [
                (V, (t-1/t)/(X+2*n-2), 2/(X+2*n-2)),
                (W, (t-1)/(2*(t+1)), s.Rational(1, 4))]:
            p = sum(x**(2*v[0]) for v in weights)
            assert not s.cancel(sum(v[0]*x**(2*v[0]) for v in weights)/p-mu)
            for j in range(1, n):
                assert not s.cancel(sum(v[j]*x**(2*v[0]) for v in weights))
                for k in range(n):
                    m = sum(v[j]*v[k]*x**(2*v[0]) for v in weights)/p
                    assert not s.cancel(m-int(j == k)*h)
        eq = a*(t-1/t)/(X+2*n-2)+b*(t-1)/(2*(t+1))
        assert not s.cancel(eq*2*(t+1)*(X+2*n-2)/(t-1)-((2*a+b)*X+4*a+(2*n-2)*b))
    # A stationary spin point in D5, directly from the weights.
    # v^2-v+1 = 0, u^2 = -v. The root t=exp(2pi i/3) satisfies
    # t^2+t+1=0. Take u=t, v=-t^2, one sign reversed, so prod(u_j)=v.
    z = s.Symbol('z')
    mod = z**2+z+1
    assert s.rem((-z**2)**2+z**2+1, mod, z) == 0
    assert s.rem(-z**5+z**2, mod, z) == 0
    # Clear the common square root and denominators. The individual
    # sign monomial becomes prod((1 + sign_j*u_j)).
    d = [-1]+[1]*4
    G, H, V = s.zeros(5, 1), s.zeros(5), 0
    for w in W:
        c = s.rem(prod(1+2*w[j]*d[j]*z for j in range(5)), mod, z)
        G += c*w
        H += c*w*w.T
        V += c
    assert not any(G)
    assert s.rem(H.det(), mod, z) != 0
    assert s.rem(V-16*(1-z**2), mod, z) == 0


def main():
    check_patterns()
    check_elementary()
    check_spin()
    assert (768*s.Rational(22, 7)**3)**2 < 2*17000**2
    assert 17000*20**7 < 7*2**14*16**7 and 21**7 < 2*20**7 and 7 < 19
    print('E7 first-layer products, covariance and branch bounds verified.')
    print('103 mixed supports, 43 nondefining. m >= 20, m >= 8||nu||.')


if __name__ == "__main__":
    main()
