"""Direct characteristic-zero checks for BC_MAIN_CHAIN_UNRESTRICTED.

Evaluate the full type C Weyl numerator and denominator, and differentiate
their quotient in the original logarithmic frame. No shears or face
truncations in the determinant check. Run in Sage Python.
"""
from itertools import permutations, product
from sage.all import CyclotomicField, PowerSeriesRing, QQ, matrix, vector, prod

K = CyclotomicField(3)
u = K.gen()
R = PowerSeriesRing(K, "s", default_prec=28)
s = R.gen().add_bigoh(28)


def orbit(shifted):
    n = len(shifted)
    v = [sum(shifted[i:]) for i in range(n)]
    for p in permutations(range(n)):
        a = (-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        for signs in product([-1, 1], repeat=n):
            diff = [v[i]-signs[i]*v[p[i]] for i in range(n)]
            yield a*prod(signs), tuple([sum(diff[:i+1]) for i in range(n-1)]
                                      + [sum(diff)//2])


def jet(terms, x, second):
    n = len(x)
    f = R.zero()
    g = vector(R, n)
    h = matrix(R, n)
    for sign, e in terms:
        if sum(y.valuation()*k for y,k in zip(x,e) if k) >= 28:
            continue
        t = sign*prod(y**k for y,k in zip(x,e))
        f += t
        for i in range(n):
            if e[i]:
                g[i] += t*e[i]
                if second:
                    for j in range(n):
                        if e[j]:
                            h[i,j] += t*(e[i]*e[j])
    return f, g, h


def outer(v,w):
    return v.column()*w.row()


def check(P):
    n = len(P)
    i = n-2
    g, rem = divmod(P[-1], 3)
    assert not rem and P[i] % 3 == 0
    num, den = list(orbit(P)), list(orbit([1]*n))
    entries = [sum(a-1 for a in P[j:]) for j in range(n)]
    a = vector(K, entries[:-1]+[QQ(sum(entries))/2])
    Y = [K(j+2) for j in range(n)]
    x = [y*s**3 for y in Y[:-2]]+[R(u), Y[-1]*s]
    B = (u**P[i]*(-P[i]))/(1-u)

    def calc(second):
        p, dp, hp = jet(num,x,second)
        q, dq, hq = jet(den,x,second)
        f = p/q
        df = (dp-f*dq)/q
        if not second:
            return f, df[i]
        hf = (hp-f*hq-outer(df,dq)-outer(dq,df))/q
        H = hf-outer(df,a)-outer(a,df)+f*outer(a,a)
        # Permutation formula avoids approximate pivots in power series.
        det = sum((-1)**sum(p[j]>p[k] for j in range(n) for k in range(j+1,n))
                  *prod(H[j,p[j]] for j in range(n))
                  for p in permutations(range(n)))
        return det

    def at(w):
        x[i] = R(u)
        for _ in range(4):
            f, d = calc(False)
            x[i] *= 1+(w-f)/d
        assert (calc(False)[0]-w).valuation() >= 26
        return calc(True)

    x[i] = R(2)
    assert calc(True).valuation() == 3*(n-3)+1
    c = K(1) if g>1 else K(-6)/P[i]
    D = Y[:-2]+[K(0), 9*c*Y[-1]**3]
    D[i-1] *= 1+u
    pole = sum(a[j]**2/D[j] for j in range(i))
    extra = -B*(D[-1]+a[-1]**2/pole)/(Y[-1]*u*(1+2*u))
    early = 5*(n-2)
    assert at(s**2*extra).valuation() > early
    assert at(s**2*(extra+1)).valuation() == early
    # First ordinary cost and in rank four the last pair. Use the predicted
    # zeros, then shift each by one to check the order is genuinely attained.
    h, t = P[i-1], P[-1]
    b = (u**h-1)/P[i]
    Mk = B*h*h*b*Y[i-1]**h
    total = pole + a[-1]**2/D[-1]
    first = Mk/D[i-1] * (total-a[i-1]**2/D[i-1])/total
    k = 3*h*(n-2)
    assert at(s**(3*(h-1))*first).valuation() > k
    assert at(s**(3*(h-1))*(first+1)).valuation() == k
    if n == 4:
        last = min(g,P[0])
        M1 = B*P[0]**2*b*Y[1]**h*Y[0]**P[0] if last == P[0] else 0
        Mz = B*t*t*(K(2*t)/P[i])*b*Y[1]**h*Y[-1]**t if last == g else 0
        root = (a[-1]**2*M1+a[0]**2*Mz)/(a[-1]**2*D[0]+a[0]**2*D[-1])
        k = 3*(2*h+last)
        assert at(s**(3*(h+last-1))*root).valuation() > k
        assert at(s**(3*(h+last-1))*(root+1)).valuation() == k
    print("full determinant", P, "passed", flush=True)


if __name__ == "__main__":
    for labels in ([2,2,3,3], [2,2,3,6], [3,2,6,9], [3,2,2,3,6]):
        check(labels)

