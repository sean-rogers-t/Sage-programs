"""Independent satellite stress test using the full Weyl alternant.

Run with sage -python. This is a finite modular control of the
characteristic-zero proof, not an all-label inference.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from sage.all import GF, PolynomialRing, CartanType, QQ, matrix, vector

p = 1009
F = GF(p)
T = PolynomialRing(F, 'e')
e = T.gen()
zeta = F.multiplicative_generator()**((p-1)//3)
assert zeta**3 == 1 and zeta != 1
C = CartanType(['E', 6]).cartan_matrix().dense_matrix()
N = range(6)
NB = [[k for k in N if C[j,k] == -1] for j in N]
jets = [(), *((i,) for i in N), *combinations_with_replacement(N, 2)]


@lru_cache(maxsize=None)
def alternant(labels, active, center, precision):
    """Group the full alternant and its derivatives by cost and x-power.
    Work on the simple roots. The angle test differentiates the sixth
    lowering letter while all mass directions are held fixed.
    """
    eligible = set(active)-{center}
    init = (0,)*6
    seen = {init}
    queue = [(init, 1)]
    units = [2, 3, 5, 7, 11, -1]
    units[center] = 1
    terms = defaultdict(lambda: [0]*(2*len(jets)))
    for d, sign in queue:
        for j in N:
            q = labels[j]+sum(d[k] for k in NB[j])-d[j]
            if q <= d[j]:
                continue
            w = (*d[:j], q, *d[j+1:])
            if w not in seen:
                seen.add(w)
                queue.append((w, -sign))
        total = sum(d[i] for i in eligible)
        if total >= precision:
            continue
        coeff = sign
        for b, a in zip(units, d):
            coeff = coeff*pow(b, a, p)%p
        target = terms[total, d[center]]
        for h, idx in enumerate(jets):
            v = coeff
            for j in idx:
                v *= d[j]
            target[2*h] += v
            target[2*h+1] += v*d[5]
    assert len(seen) == 51840
    return [(a,b,tuple(F(c) for c in values))
            for (a,b),values in terms.items() if any(c%p for c in values)]


def det(A, prec):
    # Polynomial determinant by subsets, dropping powers e**prec and higher.
    out = {0:T.one()}
    for i in N:
        nxt = defaultdict(T.zero)
        for mask, f in out.items():
            for j in N:
                if mask & (1<<j):
                    continue
                z = f*A[i,j]
                if bin(mask>>(j+1)).count("1")%2:
                    z = -z
                nxt[mask|(1<<j)] += z.truncate(prec)
        out = nxt
    return out[63]


def control(s, center, j, n, m):
    center -= 1
    j -= 1
    active = tuple(int(a)-1 for a in s)
    labels = tuple(3 if i == center else n if i == j
                   else m if i == 4 else 2 if i in active else 1 for i in N)
    heights = list(map(F, C.inverse()*vector(QQ,[a-1 for a in labels])))
    N0 = n+int(n%3==0)
    final = N0+m
    D = 4*N0+m+2*int(len(active)==4)
    prec = D+2
    modulus = e**prec
    num = alternant(labels, active, center, prec)
    den = alternant((1,)*6, active, center, prec)

    def compute(w, dual):
        # Solve A=wB, where A,B are the shifted and rho alternants,
        # by Newton iteration in the edge variable x near zeta.
        def values(terms, powers, all_jets=False):
            if not all_jets:
                a, b = T.zero(), T.zero()
                for k,h,c in terms:
                    if c[0]:
                        t = powers[h].shift(k).truncate(prec)*c[0]
                        a += t
                        b += t*h
                return a,b
            sums = [[T.zero(),T.zero(),T.zero()] for _ in jets]
            for k,h,c in terms:
                v = powers[h].shift(k).truncate(prec)
                for i, idx in enumerate(jets):
                    b = v*c[2*i]
                    sums[i][0] += b
                    if dual:
                        sums[i][1] += v*c[2*i+1]
                        sums[i][2] += b*h
            return dict(zip(jets,sums))

        def powers(x):
            out = [T.one()]
            for _ in range(max(t[1] for t in num+den)):
                out.append((out[-1]*x).truncate(prec))
            return out

        x = T(zeta)
        for _ in range(7):
            xp = powers(x)
            a,ax = values(num,xp)
            b,bx = values(den,xp)
            assert b[0] and ax[0]
            r = (a-w*b).truncate(prec)
            if not r:
                break
            x = (x-x*r*(ax-w*bx).inverse_mod(modulus)).truncate(prec)
        else:
            raise RuntimeError('formal Newton solve failed')
        A,B = values(num,xp,True), values(den,xp,True)
        assert A[()][0] == a and A[center,][0] == ax
        dx = -((A[5,][0]-w*B[5,][0])*(ax-w*bx).inverse_mod(modulus)).truncate(prec)

        def parts(M):
            U = {k:t[0] for k,t in M.items()}
            V = {k:(t[1]+dx*t[2]).truncate(prec) for k,t in M.items()}
            return U,V

        def raw(A0,B0):
            # D^2 times the normalized Hessian of t^lambda (A/D),
            # with w=A/D at this point. Derivatives use independent
            # original root coordinates, not the deformed variables.
            R = {k:(A0[k]-w*B0[k]).truncate(prec) for k in A0}
            H = matrix(T, 6)
            for i,j in combinations_with_replacement(N,2):
                zi,zj=heights[i],heights[j]
                value = (B0[()]*R[i,j]-R[i,]*B0[j,]-R[j,]*B0[i,]
                         -B0[()]*(zi*R[j,]+zj*R[i,])
                         +w*B0[()]**2*zi*zj)
                H[i,j] = H[j,i] = value.truncate(prec)
            return H

        A0,A1=parts(A)
        B0,B1=parts(B)
        H=raw(A0,B0)
        G=det(H,prec)
        assert not G.truncate(D)
        if not dual:
            return G
        # The preceding raw operation is a quadratic form on the
        # alternant jets at fixed w. Polarize to obtain its derivative.
        dH=raw({k:A0[k]+A1[k] for k in A0},{k:B0[k]+B1[k] for k in B0})
        dH-=H+raw(A1,B1)
        dG=T.zero()
        for i in N:
            J=matrix(T,H)
            J.set_row(i,dH.row(i))
            dG+=det(J,prec)
        assert not dG.truncate(D)
        return G,dG

    a,da=compute(T.zero(),True)
    b,db=compute(e**(final-1),True)
    assert not a[D] and not b[D] and da[D] != db[D]
    leading_root = da[D]/(da[D]-db[D])
    c = compute(e**(final-1)*leading_root,False)
    d = compute(e**(final-1)*(leading_root+e),False)
    assert c[D+1] and c==d and not c[D]
    result = ' '.join(map(str,(s,n,m,D,leading_root,c[D+1])))
    print(result,flush=True)
    return result


if __name__ == '__main__':
    import contextlib, io
    from check_e6_all_free_review import check_raw
    rows=[]
    for s,i,j in [('135',1,3),('1235',1,3),('1245',2,4)]:
        for n,m in product((2,3),(3,5)):
            rows.append(control(s,i,j,n,m))
    # Compare all 12 raw numbers with the independent formula.
    # Preserve stdout for callers piping just the numbers.
    with contextlib.redirect_stdout(io.StringIO()):
        check_raw(rows)
