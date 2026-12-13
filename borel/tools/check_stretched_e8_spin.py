"""Full weight checks for STRETCHED_E8_SPIN_FACES."""

from collections import Counter
from sage.all import CartanMatrix, WeylGroup


def run(k):
    A = CartanMatrix("E8")
    M = A.inverse()
    roots = [tuple(map(int,r)) for r in A]
    u = list(map(int,M[0]))
    s = list(map(int,M[7]))
    d = {tuple(int(i==k-1) for i in range(8)):1}
    for i in WeylGroup("E8").long_element().reduced_word():
        j = int(i)-1
        c = Counter()
        for w,b in d.items():
            for p in range(min(0,w[j]+1), max(0,w[j]+1)):
                z = tuple(a-p*h for a,h in zip(w,roots[j]))
                c[z] += b if w[j]>=0 else -b
        d = {w:b for w,b in c.items() if b}
    assert min(d.values()) > 0
    assert len(d) == {2:26401,3:186481}[k]
    # Coordinates are twice standard vector coordinates. Fix the first
    # three D6 positions at -1 with square roots i. Keep the extra D7
    # position independent and evaluate in Z[i] by collecting both parts.
    constant = Counter()
    hessian = Counter()
    inward = Counter()
    for w,b in d.items():
        i = u[k-1]-sum(a*t for a,t in zip(w,u))
        j = s[k-1]-sum(a*t for a,t in zip(w,s))
        assert i>=0 and j>=0
        a = w[1]+w[2]
        vec = [a+2*sum(w[3:r]) for r in [7,6,5,4,3]]+[w[1]-w[2]]
        extra = vec[0]+2*w[7]
        phase = sum(vec[:3])%4
        sign = 1 if phase<2 else -1
        part = phase%2
        constant[i,j,part] += sign*b
        hessian[i,j,part] += sign*b*vec[0]**2
        if i==1:
            inward[extra,part] += sign*b
    clean = lambda c:{a:b for a,b in c.items() if b}
    if k==2:
        assert clean(inward)=={(0,0):5}
        assert all(i and j for i,j,_ in clean(constant))
        assert constant[1,1,0]==5
        assert hessian[1,0,0]==16
    else:
        assert clean(inward)=={(2,0):10,(-2,0):10}
        assert constant[1,0,0]==10
    print("E8 node",k,"D7 and D6 inward checks passed.",flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run(2)
    run(3)
