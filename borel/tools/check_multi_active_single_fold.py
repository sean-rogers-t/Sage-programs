"""Exact checks of the multi-active uniform-slice calculations.

Each support is tested using individual roots, without constructing centered
characters or using a table of inactive representations. This tests moment
and derivative formulas and supplies stabilizer witnesses at sample labels.
It does not prove asymptotic exclusion of a second critical inverse.
"""
from fractions import Fraction as F
from check_adjacent_active_single_fold import cartan, positive, solve, dot, det


def witness(r, J, a, groups, k):
    # Select masses satisfying the uniform criterion by construction.
    # Retry rational choices if an accidental vanishing occurs.
    I = sorted(set(range(r))-set(J))
    U = {j: a[j]*(k+1)**i for i,j in enumerate(J[:-1])}
    U[J[-1]] = -a[J[-1]]**2/sum(a[j]**2/U[j] for j in J[:-1])
    w = {b: U[j]/len(groups[j]) for j in J for b in groups[j]}
    M = [[F(0) for _ in range(r)] for _ in range(r)]
    for b, c in w.items():
        for i,x in enumerate(b):
            if x:
                for l,y in enumerate(b):
                    M[i][l] += c*x*y
    if not det(M):
        return False
    v = solve(M,a)
    assert dot(v,a)==0 and all(v[i]==0 for i in I)
    assert all(v[j]==a[j]/U[j] for j in J)
    assert sum(c*dot(v,b)**3 for b,c in w.items())==sum(
        a[j]**3/U[j]**2 for j in J)>0
    # Move each inactive coordinate, compensating in active letters to
    # hold the centered active powers fixed. Test first and second
    # log derivatives of a^t M^{-1} a using individual root sums.
    jac = []
    for i in I:
        shift = {j:F(sum(b[i] for b in G),len(G))
                 for j,G in groups.items()}
        var = {j:sum((b[i]-shift[j])**2 for b in G)/len(G)
               for j,G in groups.items()}
        dMv = [F(0)]*r
        vv2 = F(0)
        for j,G in groups.items():
            for b in G:
                dx = b[i]-shift[j]
                h = dot(v,b)
                p = w[b]*h*dx
                vv2 += p*h*dx
                for l,t in enumerate(b):
                    dMv[l] += p*t
        assert not dot(v,dMv)
        mid = solve(M,dMv)
        jac.append([mid[l] for l in I])
        observed = 2*dot(mid,dMv)-vv2
        den = sum(U[j]*var[j] for j in J)
        pred = (2*sum(a[j]*var[j] for j in J)**2/den
                -sum(a[j]**2*var[j]/U[j] for j in J))
        assert observed==pred
        if not observed:
            return False
    assert det(jac)
    return True


def run(kind, r):
    C = cartan(kind,r)
    roots = positive(C)
    count = 0
    for mask in range(1,2**r):
        J = [i for i in range(r) if mask & (1<<i)]
        if len(J)<3:
            continue
        a = solve(C,[1+i if i in J else 0 for i in range(r)])
        groups = {j:[] for j in J}
        for b in roots:
            if sum(b[j] for j in J)==1:
                groups[next(j for j in J if b[j])].append(b)
        assert any(witness(r,J,a,groups,k) for k in range(7))
        count += 1
    print(f'{kind}{r}: {count} supports checked', flush=True)


if __name__=='__main__':
    for kind in 'ABCD':
        run(kind,5)
    run('F',4)
    for r in (6,7,8):
        run('E',r)

