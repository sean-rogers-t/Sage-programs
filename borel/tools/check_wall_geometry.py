"""Exact fan exclusions for exceptional critical determinants."""
from collections import deque
from itertools import combinations, product



def diagram(t):
    r = int(t[1])
    A = [[2 * int(i == j) for j in range(r)] for i in range(r)]
    edges = ([(1, 3), (2, 4)] + [(i, i+1) for i in range(3, r)]
             if t[0] == "E" else [(1, 2), (2, 3), (3, 4)])
    for i, j in edges:
        A[i-1][j-1] = A[j-1][i-1] = -1
    if t == "F4":
        A[2][1] = -2
    return A


def refl(u, A, i):
    v = list(u)
    v[i] -= sum(x*y for x, y in zip(A[i], u))
    return tuple(v)


def dominant(u, A):
    while True:
        for i in range(len(A)):
            v = refl(u, A, i)
            if v[i] > u[i]:
                u = v
                break
        else:
            return u


def paths(A):
    r = len(A)
    out = {}
    for i in range(r):
        stack = [(i,)]
        while stack:
            p = stack.pop()
            out[i, p[-1]] = tuple(int(k in p) for k in range(r))
            for j in range(r):
                if j not in p and A[p[-1]][j]:
                    stack.append(p + (j,))
    return out


def mixed(u):
    return min(u) < 0 < max(u)


def candidates(A):
    pp = set(paths(A).values())
    M = {tuple(x-y for x,y in zip(a,b)) for a,b in product(pp, repeat=2)}
    M = {u for u in M if mixed(u)}
    reps = {dominant(u, A) for u in M}
    survives = []
    for v in reps:
        seen = {v}
        q = deque([v])
        while q:
            u = q.popleft()
            if mixed(u) and u not in M:
                break
            for i in range(len(A)):
                w = refl(u, A, i)
                if w not in seen:
                    seen.add(w)
                    q.append(w)
        else:
            survives.append(v)
    return len(reps), sorted(survives)


def orbit(u, A):
    todo = [u]
    seen = set(todo)
    while todo:
        v = todo.pop()
        yield v
        for i in range(len(A)):
            w = refl(v, A, i)
            if w not in seen:
                todo.append(w)
                seen.add(w)


def supports(r):
    return [J for l in range(1, r+1) for J in combinations(range(r), l)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def nonroot(A):
    pp = paths(A)
    r = len(A)
    count, possible = candidates(A)
    for v in possible:
        left = set(supports(r))
        for u in orbit(v, A):
            if not mixed(u) or sum(abs(x) for x in u) != 2:
                continue
            for high in range(r):
                c = [1 if a else 2**(1+(r if i == high else i))
                     for i, a in enumerate(u)]
                assert min(c) > 0 and dot(c, u) == 0
                cost = {p: dot(c, w) for p, w in pp.items()}
                for J in list(left):
                    d = [sorted(cost[i,j] for i in J) for j in range(r)]
                    if any(len(z) > 1 and z[0] == z[1] for z in d):
                        continue
                    vals = [z[0] for z in d]
                    if vals.count(max(vals)) == 1:
                        left.remove(J)
                if not left:
                    break
            if not left:
                break
        assert not left, (v, left)
    print("Mixed orbits", count, "needing a cost test", possible)


def inactive(A, nodes):
    pp = paths(A)
    r = len(A)
    tests = []
    for i in nodes:
        for high, low in product(range(r), repeat=2):
            # Distinct powers off i. The 1 represents epsilon on the
            # chosen side. Equal wall costs then differ only at i.
            c = [2**(r+2 if j == high else 1 if j == low else j+2)
                 for j in range(r)]
            c[i] = 1
            assert len(set(c)) == r
            cost = {p: dot(c, w) for p, w in pp.items()}
            row = {p: dot(A[i], w) for p, w in pp.items()}
            tests.append((i, cost, row))
    left = []
    for J in supports(r):
        for i, cost, row in tests:
            if i in J:
                continue
            data = [min((cost[a,j], row[a,j]) for a in J) for j in range(r)]
            if max(data)[1] == sum(z[1] for z in data):
                break
        else:
            left.append("".join(str(j+1) for j in J))
    return set(left)


if __name__ == "__main__":
    for t in ("F4", "E6", "E7", "E8"):
        print(t)
        A = diagram(t)
        nonroot(A)
        if t == "F4":
            for nodes in ([0, 1], [2, 3]):
                print("Remaining F4 supports", sorted(inactive(A, nodes)))
        else:
            r = len(A)
            left = inactive(A, range(r))
            print("Remaining E supports", sorted(left))
            full = "12345678"[:r]
            assert left == {full, full.replace("4", "")}
