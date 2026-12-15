"""Normal cubic test on the D4 triple intersection, in one finite field."""
from itertools import product
from check_delta27_specialization import orbit

p = 101
W = orbit()


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))%p


def check(y):
    # y1=0, y2=t, t=sum y/3. The three zero forms are indexed below.
    assert y[0]==0 and (3*y[1]-sum(y))%p==0
    f=[dot(row,y) for row in W]
    if sum(t*t for t in f)%p or f.count(0)!=3:
        return
    def diff(d):
        return [sum(d*a*pow(t,d-1,p) for a,t in zip(col,f))%p
                for col in zip(*W)]
    u,v=diff(5),diff(9)
    if not (u[0]*v[1]-u[1]*v[0])%p:
        return
    slopes=[]
    for t,row in zip(f,W):
        if not t:
            a,b=row[:2]
            assert a or b
            U=(b*u[0]-a*u[1])%p
            V=(b*v[0]-a*v[1])%p
            if not U:
                return
            slopes.append(V*pow(U,-1,p)%p)
    assert len(set(slopes))==3
    x,y,z=slopes
    c=(3*(x*y+x*z+y*z)-(x+y+z)**2)%p
    if c:
        return u[:2],v[:2],slopes,c


if __name__=="__main__":
    for tail in product(range(1,12),repeat=4):
        y=(0,sum(tail)*pow(2,-1,p)%p)+tail
        if check(y):
            print(y,check(y))
            break
    else:
        raise AssertionError("missing witness")

