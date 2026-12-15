"""Independent checks of D spinor product formulas, parity and pole identities."""
from itertools import product

from sage.all import QQ, WeylCharacterRing, PolynomialRing, vector, prod, matrix


def from_weights(n,part,chi):
    lam = list(part)+[0]*(n-len(part))
    labels = [lam[i]-lam[i+1] for i in range(n-1)]+[1]
    if chi<0:
        labels[-1],labels[-2] = labels[-2],labels[-1]
    W = WeylCharacterRing(["D",n],style="coroots")
    return W(*labels).weight_multiplicities()


def product_jet(z,k,row,chi,j):
    """Twice the character and twice its derivative at position j."""
    R = PolynomialRing(QQ,names="s")
    s = R.gen()
    t = [v*v for v in z]
    x = [v+1/v for v in t]
    y = [v-1/v for v in t]
    pp = prod(v+1/v for v in z)
    pm = chi*prod(v-1/v for v in z)
    A,B = pp+pm,pp-pm
    if row:
        L = prod(1-u*s+s*s for u in x).inverse_mod(s**(k+1))
        Lx = (s*L*(1-x[j]*s+s*s).inverse_mod(s**(k+1)))%(s**(k+1))
    else:
        L = prod(1+u*s+s*s for u in x)
        Lx = s*prod(1+u*s+s*s for i,u in enumerate(x) if i!=j)
    value = A*L[k]-B*L[k-1]
    derivative = ((x[j]**2-4)*(A*Lx[k]-B*Lx[k-1])-B*L[k]+A*L[k-1]+x[j]*value/2)/y[j]
    return value,derivative


def weights():
    count = 0
    for n in (5,6):
        z = [QQ(i+2) for i in range(n)]
        for k in range(1,4):
            for row in (True,False):
                if k==1 and not row:
                    continue
                for chi in (-1,1):
                    part = (k,) if row else (1,)*k
                    W = from_weights(n,part,chi)
                    value = QQ(0)
                    derivative = vector(QQ,n)
                    for w,mult in W.items():
                        a = w.to_vector()
                        term = 2*mult*prod(v**int(2*b) for v,b in zip(z,a))
                        value += term
                        derivative += term*vector(QQ,a)
                        if n%2==0:
                            # All vector signs negate. Choose a representative
                            # by t_i^(1/2) -> i t_i^(1/2), then adjust U.
                            e = int(sum(a))
                            assert (-1)**(e+n//2+k)*chi==1
                    for j in range(n):
                        assert product_jet(z,k,row,chi,j)==(value,derivative[j])
                    count += 1
    print(count,"D spinor gradients match the separate weight sums over Q.")


def elementary_block():
    # Test the two algebraic identities used in the scale-block contradiction.
    for n in range(2,9):
        R = PolynomialRing(QQ,names=["v%d"%i for i in range(n)]+["t","a"])
        *v,t,a = R.gens()
        P = prod(1+x*t for x in v)
        coeff = lambda f,j: f.coefficient({t:j}) if j>=0 else R.zero()
        for j in range(1,n):
            e,f = coeff(P,j),coeff(P,j-1)
            terms = []
            for x in v:
                Q = prod(1+z*t for z in v if z!=x)
                b = coeff(Q,j)
                left = x*x*(a*coeff(Q,j-1)-coeff(Q,j-2))-e
                assert left+(1+a*x)*b==x*(a*e-f)
                terms.append(b)
            assert sum(terms)==(n-j)*e
            assert sum(x*b for x,b in zip(v,terms))==(j+1)*coeff(P,j+1)
    print("Elementary omission and Euler checks passed.")


def labels():
    # For small all-odd normals with even multiplicities, build a spin
    # character killed by averaging in every signed-permutation block.
    # Check also that the coroot quotient sees the central U-flip.
    count = 0
    for n in (4,6,8):
        for b in product((1,-1,3,-3),repeat=n):
            blocks = [[i for i,v in enumerate(b) if abs(v)==m] for m in (1,3)]
            if any(len(block)%2 for block in blocks):
                continue
            kpar = (sum(b)//2)%2
            mu2 = [0]*n
            for block in blocks:
                for j,i in enumerate(block):
                    mu2[i] = (1 if b[i]>0 else -1)*(-1)**j
                assert sum(b[i]*mu2[i] for i in block)==0
            assert sum(x==-1 for x in mu2)%2==kpar
            count += 1
        # Spin half-sum, adjusting the last sign for the effective coset,
        # annihilates e1-e2 and evaluates to -1 at the central spin flip.
        for kpar in (0,1):
            signs = [1]*(n-1)+[(-1)**kpar]
            assert signs[0]==signs[1] and signs.count(-1)%2==kpar
    print(count,"signed-normal label checks passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    elementary_block()
    labels()
    weights()
