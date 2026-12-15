"""Exact finite checks for E7_ALL_ANGLES.md. Uses Python's standard library."""

from fractions import Fraction as F
from itertools import combinations
from math import comb


def add(*rows):
    out = [0]*max(map(len, rows))
    for row in rows:
        for j, a in enumerate(row):
            out[j] += a
    return out


def mul(*rows):
    out = [1]
    for row in rows:
        if isinstance(row, int):
            row = [row]
        p = [0]*(len(row)+len(out)-1)
        for j, a in enumerate(row):
            for k, b in enumerate(out):
                p[j+k] += a*b
        out = p
    return out


def h(n, d):
    return [comb(n+d-j-2, d-2) for j in range(n+1)]


def radial(n, d, s, blue):
    if not blue:
        return mul(comb(n+s-1, s-1), h(n, d))
    H = comb(n+s, s-1)
    return add(mul(H, [d-1, 1], h(n, d)),
               mul(s*comb(n+s-1, s-1)-2*H, h(n+1, d)))


def mom(row, d, N, j, y=1):
    return sum(c*(d*i-N)**j*y**i for i, c in enumerate(row))


def rho(n, d, s, blue):
    return F(mom(radial(n, d, s, blue), d, n+blue, 2), s*d*(d-1))


def delta(n, d, s, blue):
    row = radial(n, d, s, blue)
    return mom(row, d, n+blue, 3)-(d-2)*mom(row, d, n+blue, 2)


def check_moments(n, blue):
    for d, s in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (4, 2)):
        assert rho(n, d, s, blue) > 0
        if d == 2:
            continue
        if not blue:
            den = {3: 10, 4: 15}[d]
            num = n-1
            for j in range(d+1):
                num *= n+j
            assert den*delta(n, d, s, blue) == comb(n+s-1, s-1)*num
        else:
            f = n*(n+1)*(n+2)*(n+3)
            u, v = {
                (3, 1): (f*(2*n-7), 10),
                (3, 2): (f*(n-2)*(3*n+7), 10),
                (3, 3): (f*(n+2)*(4*n*n+7*n-21), 20),
                (4, 2): (2*f*(n+4)*(2*n*n+n-9), 15),
            }[d, s]
            assert v*delta(n, d, s, blue) == u
        assert delta(n, d, s, blue)
    g = n*(n-1)*(n+1)*(n+2)
    for d in (3, 4):
        diff = rho(n, 2, d, blue)-rho(n, d, 2, blue)
        u, v = {
            (3, False): (g*(n+1), 144),
            (4, False): (g*(n+1)*(n+3), 360),
            (3, True): (g*(n+4), 48),
            (4, True): (g*(n+3)*(n+4), 90),
        }[d, blue]
        assert diff*v == u and diff > 0


def check_pole(n, d, blue):
    y = F(-1, d-1)
    test = mom(radial(n, d, 2, blue), d, n+blue, 2, y)
    assert mom([d-1, 1], d, 1, 2, y) == 0
    c, f, g = {
        (3, False): (F(2*(n+1)**2*(n+3), 9), 3*n-2, 2),
        (3, True): (F((n+1)*(n+2), 9), 9*n*n+45*n-10, 6*n+10),
        (4, False): (F(3*(n+1)*(n+2)*(n+4), 64), 8*n*n-4*n-3, 3),
        (4, True): (F(1, 32), 32*n**5+312*n**4+896*n**3+753*n**2-136*n-165,
                    3*(4*n**3+29*n**2+68*n+55)),
    }[d, blue]
    assert test == c*(f+y**n*g)
    assert c > 0 and f > g > 0


def single_pole(n, blue):
    y = F(-1, 2)
    test = mom(radial(n, 3, 1, blue), 3, n+blue, 2, y)
    if blue:
        assert 9*test == 3*n**3+28*n**2+27*n-10+2*(2*n+1)*(2*n+5)*y**n
    else:
        assert 9*test == 2*(n+1)*(n+3)*(3*n-2+2*y**n)
    assert test > 0


def check_diagrams():
    # Record every active neighbor carrying at least one private chain.
    nodes = set(range(1, 8))
    edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
    graph = {i: {j for j in nodes if (i, j) in edges or (j, i) in edges} for i in nodes}
    count = 0
    found = {}
    later = set()
    for l in range(2, 8):
        for S in combinations(sorted(nodes), l):
            unused = nodes-set(S)
            simple = True
            slots = {j: [] for j in S}
            while unused:
                queue = [min(unused)]
                for j in queue:
                    queue.extend(i for i in sorted(graph[j] & unused) if i not in queue)
                h = set(queue)
                unused -= h
                parents = [i for i in S if graph[i] & h]
                if len(parents) > 1:
                    simple = False
                deg = {i: len(graph[i] & h) for i in h}
                for i in parents:
                    p, = graph[i] & h
                    if max(deg.values()) > 2:
                        shape = 'D'
                    else:
                        shape = str(len(h)+1)+('e' if deg[p] > 1 else '')
                    simple &= shape.isdigit()
                    slots[i].append(shape+('p' if len(parents) == 1 else 's'))
            if simple and all(len(slots[j]) <= 1 for j in S):
                continue
            count += 1
            for i in S:
                if not graph[i].issubset(S):
                    continue
                for j in sorted(set(S)-{i}):
                    private = sorted(k for k in slots[j] if k.endswith('p'))
                    if not private:
                        continue
                    name = ''.join(map(str, S)) + f'@{i}>{j}'
                    if j in graph[i]:
                        pattern = ' '.join(sorted(slots[j]))
                        found.setdefault(pattern, []).append(name)
                    else:
                        later.add(' '.join(private))
    assert count == 103
    expected = {
        '6ep': '13@1>3', '3p 4p': '24@2>4', 'Dp': '67@7>6',
        '2s 4p': '124@2>4', '2p 4p': '134@3>4',
        '2s 3p': '246@2>4 2467@2>4', '3p 3s': '247@2>4',
        '2p 3p': '456@5>4 4567@5>4',
        '2p': '456@5>6 1456@5>6 12456@5>6 13457@3>4 23457@4>3',
        '5ep': '567@6>5',
        '2p 2s': '1346@3>4 1456@5>4 13467@3>4 14567@5>4',
        '2p 3s': '1347@3>4', '3p': '2457@2>4',
    }
    assert {k: set(v) for k, v in found.items()} == {k: set(v.split()) for k, v in expected.items()}
    assert later == {'2p', '3p', '2p 3p', '2p 4p', '5ep'}


def main():
    check_diagrams()
    for blue in (False, True):
        for n in range(2+blue, 2+blue+12):
            check_moments(n, blue)
            single_pole(n, blue)
            for d in (3, 4):
                check_pole(n, d, blue)
    print('103 mixed E7 supports checked for private attachments.')
    print('T2, T3, T4 angular moment, spectral gap and pole identities certified.')


if __name__ == "__main__":
    main()
