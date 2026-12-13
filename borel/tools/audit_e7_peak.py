"""Uniform E7 compact-circle inequalities and commuting root frames."""
from itertools import product
from math import factorial, prod

from audit_e8_peak import q,t,positive


def run():
    a,b,c,d = map(q,['2.925','14.38','90.51','839'])
    u,v,h = map(q,['1.06','1.94','.60'])
    assert 1-q('2.956')/6+q('13.92')/120-q('97.09')/5040 > h
    assert a-u*u*b/6 > 0 and 1-u*u*q('2.956')/6 > 0
    positive(-(1-a*t**2/2+b*t**4/24-c*t**6/720+d*t**8/40320),u,'1.5')
    # Upper polynomial on y>=0. Compare to Taylor degree 25 on [0,7].
    # After 7 even 1 suffices, by the translated coefficients.
    p=t-t**3/6+t**5/120-q('.87')*t**7/5040+t**9/725760
    upper=sum((-1)**j*t**(2*j+1)/factorial(2*j+1) for j in range(13))
    diff,rem=(p-upper).quo_rem(t**7)
    assert rem==0
    positive(diff,0,7)
    assert all(x>0 for x in (p(t+7)-1).list())
    g=t-a*t**3/6+b*t**5/120-q('.87')*c*t**7/5040+d*t**9/725760
    positive(h-g,'1.5',v)
    assert v/4<h
    # Use lower sine bound through the seventh degree at theta=v/3.
    x=v/3
    assert q('1.08')<3*h*(x-x**3/6+x**5/120-x**7/5040)
    assert all(q('1.08')**2*k*k < h*h*9*2**k for k in range(1,5))
    # Four half roots with each prescribed pattern at the last pair.
    for eps in product((-1,1),repeat=6):
        if prod(eps)!=-1:
            continue
        frame=[tuple(e*b for e,b in zip(eps,(i,i,j,j,i*j,i*j)))+(1,-1)
               for i,j in product((-1,1),repeat=2)]
        assert [sum(col) for col in zip(*frame)]==[0]*6+[4,-4]
        assert all(sum(a*b for a,b in zip(v,w))==0 for v in frame for w in frame if v!=w)
        assert all(v[4]*v[5]==eps[4]*eps[5] for v in frame)
    print("PASS E7 peak bounds and four-root frames")


if __name__=="__main__":
    run()
