"""Exact Weyl and pencil controls for F4_MIXED_UPPER.md. Python + SymPy."""
import sympy as S


def orbit(C):
    I = S.ImmutableMatrix(S.eye(4))
    simple = [I - C[:, i] * I[i, :] for i in range(4)]
    seen = {I}
    todo = [I]
    while todo:
        A = todo.pop()
        for w in simple:
            u = w * A
            if u not in seen:
                seen.add(u)
                todo.append(u)
    assert len(seen) == 1152
    return simple, seen


def weyl(k):
    m = 2//k
    C = S.ImmutableMatrix([[2,-1,0,0],[-1,2,-m,0],[0,-k,2,-1],[0,0,-1,2]])
    simple, elements = orbit(C)
    n, N, l = S.symbols("n N l")
    for last in (False, True):
        R = [0,2] if last else [0,2,3]
        shifted = S.Matrix([n,N,1,l if last else 1])
        # Extra variables are the nonnegative increments of each shifted label.
        floor = {n:3,N:2,l:2}
        found = set()
        expected = {simple[1], simple[1]*simple[2]}
        for w in elements:
            if any(min(w[j,:])<0 for j in R):
                continue
            H = w*shifted
            delta = (C.inv()*(shifted-H)).applyfunc(S.expand)
            assert all(S.expand(h).subs(floor)>=0 for h in delta)
            if not delta[1]:
                continue
            assert delta[0]==0 and H[0] == n+delta[1] or w not in expected
            excess = (delta[1]+int(last)*delta[3]-N).expand()
            assert all(excess.coeff(j)>=0 for j in floor)
            assert excess.subs(floor)>=0
            if delta[1]==N and excess.subs(floor)>0:
                # These terms disappear at an upper root satisfying zeta^N=1.
                assert S.expand(H[0] - n-delta[1]) == 0
                continue
            if excess.subs(floor)>m:
                continue
            found.add(w)
            assert w in expected
            delayed = int(w != simple[1])
            assert excess==delayed*m
            assert delta[1]==N+delayed*m
            assert delta[3]==0
            assert S.expand(H[2]-1-k*N)==0
            if not last:
                assert H[3]-1==delayed
        assert found==expected
        print('Upper Weyl cosets verified, k =',k,'other end active =',last)


def generating_functions():
    T, q, K, R = S.symbols("T q K R")
    D = lambda f:T*f.diff(T)-3*q*f.diff(q)
    F = 1/((1-T)**2*(1-q*T))
    # A polynomial P(K) corresponds to P(T d/dT) applied to 1/(1-T).
    def gf(P):
        ans = 0
        for a in S.Poly(P,K).all_coeffs():
            ans = T*S.diff(ans,T)+a/(1-T)
        return ans
    for schur in [False, True]:
        f = F*((2+q)*T-1) if schur else F
        t2 = D(D(f))
        t3 = D(t2)
        A = K*(K+1)*(K+2)*(K+3)/4
        R3 = -(2*K+3)/5
        if schur:
            A = K**2*(K-1)*(K+1)/2
            R3 = -2*(K**2-9)/(5*K)
        assert S.cancel(t2.subs(q,1)-gf(A))==0
        assert S.cancel(t3.subs(q,1)-gf((A*R3).cancel()))==0
        if schur:
            P = (3*K**3+19*K**2-20*K-12)/9
            Q = -4*(2*K-1)*(2*K+3)/9
        else:
            P = 2*(K+1)*(K+3)*(3*K-2)/9
            Q = 4*(K+1)*(K+3)/9
        assert S.cancel(t2.subs(q,-S.Rational(1,2))-gf(P)-gf(Q).subs(T,-T/2))==0
        # Direct anti-diagonal derivative in R gives both alternating sums.
        ff = 1/((1-T*R)*(1-T/R)*(1-T*q))
        ff *= ((R+1/R+q)*T-1) if schur else 1
        d2 = (R*S.diff(R*S.diff(ff,R),R)).subs(R,1)
        C = K*(K+1)*(K+2)/3
        if schur:
            assert S.cancel(d2-gf(C-2*K**2)-q*T/(1-q*T)*gf(2*C-2*K**2))==0
        else:
            assert S.cancel(d2-gf(C)/(1-q*T))==0
    print("Angular moment and trace identities verified as rational generating functions")


def slopes():
    k, r, N, s = S.symbols("k r N s")
    v = lambda t:S.Matrix([1,t,t*t])
    det = S.Matrix.hstack(v(k-2/N)-v(k-2),v(k),v(-1/r)).det()
    expected = -2*(1-1/N)*(k+1/r)*(k+1/r-2-2/N)
    assert S.cancel(det-expected)==0
    print("Three-active angular determinant coefficient verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k in (1,2):
        weyl(k)
    generating_functions()
    slopes()
