"""Audit E8's full-rank SL5 pair, Weyl coverage and block-restriction formulas."""

from collections import Counter, deque
from itertools import combinations

from sympy import Matrix, Poly, diff, expand, factor, hessian, symbols

from audit_a2_product_exceptional import inner, opposition
from audit_affine_branching_certificates import cartan
from audit_single_a_branching import roots_in_simple_coordinates


def full_rank_weights():
    matrix=cartan('E8')
    roots=roots_in_simple_coordinates(matrix)
    highest=max(roots,key=sum)
    first=tuple(tuple(int(j==i-1) for j in range(8)) for i in (1,3,4,2))
    second=tuple(tuple(int(j==i-1) for j in range(8)) for i in (6,7,8))+(
           tuple(-e for e in highest),)
    axes=first+second
    actual=Counter(tuple(inner(matrix,r,s) for s in axes) for r in roots)
    zero=(0,)*8
    actual[zero]+=8
    std=[tuple(int(i==j)-int(i==j+1) for j in range(4)) for i in range(5)]
    def parts(d):
        return [tuple(map(sum,zip(*subset))) for subset in combinations(std,d)]
    def predicted(sign):
        result=Counter()
        for w in std:
            for v in std:
                diffw=tuple(a-b for a,b in zip(w,v))
                result[diffw+(0,)*4]+=1
                result[(0,)*4+diffw]+=1
        result[zero]-=2
        for i,j in ((1,2),(4,3),(2,4),(3,1)):
            for w in parts(i):
                for v in parts(j):
                    result[w+tuple(sign*e for e in v)]+=1
        return result
    assert any(predicted(sign)==actual for sign in (1,-1))
    # Order-five element diag(1,xi,xi^2,xi^3,xi^4) in both factors.
    # Values on the fundamental weights have exponents 0,1,3,6.
    prime, xi = 11,3
    assert pow(xi,5,prime)==1 and xi!=1
    exponents=(0,1,3,6,0,1,3,6)
    weight_phases=[(w,k,pow(xi,sum(a*b for a,b in zip(w,exponents))%5,prime))
                   for w,k in actual.items()]
    root_hessian=Matrix(8,8,lambda i,j:sum(
        w[i]*w[j]*c*v for w,c,v in weight_phases)%prime)
    assert root_hessian.det()%prime
    return root_hessian.det()%prime


def component_pattern(matrix,subset):
    left=set(subset)
    found=[]
    while left:
        start=left.pop()
        path=[start]
        component={start}
        while path:
            i=path.pop()
            adjacent={j for j in left if matrix[i][j]==-1}
            component.update(adjacent)
            left.difference_update(adjacent)
            path.extend(adjacent)
        if any(sum(matrix[i][j]==-1 for j in component)>2 for i in component):
            return ()
        found.append(len(component))
    return tuple(sorted(found,reverse=True))


def check_coverage():
    matrix=cartan('E8')
    seeds={(3,0):'134',(4,0):'1234',(3,1):'1346',(3,2):'13467',
           (3,3):'134678',(4,1):'12346',(4,2):'123467',(4,3):'1234678'}
    sizes={}
    for (p,q),s in seeds.items():
        wanted=(p,q) if q else (p,)
        subsets={frozenset(I) for I in combinations(range(8),p+q)
                 if component_pattern(matrix,I)==wanted}
        start=frozenset(int(i)-1 for i in s)
        paths={start}; queue=deque([start])
        while queue:
            I=queue.popleft()
            for j in set(range(8))-I:
                op=opposition(matrix,I|{j})
                new=frozenset(op[k] for k in I)
                if new not in paths:
                    paths.add(new); queue.append(new)
        assert paths==subsets
        sizes[p,q]=len(paths)
    return sizes


def E4(x,y):
    return x[0]*x[3]+y[0]*y[3]-2+x[0]*y[1]+x[3]*y[2]+x[1]*y[3]+x[2]*y[0]


def check_elimination():
    a,b,u,v,m,n,Y=symbols('a b u v m n Y',nonzero=True)
    y1,y2,y3,y4=symbols('y1:5')
    x1,x2,x3,x4=symbols('x1:5')
    xs=(x1,x2,x3,x4); ys=(y1,y2,y3,y4)
    f=E4(xs,ys)
    assert hessian(f,xs+ys).det()!=0
    original=f.subs({x1:-y3,x4:-y2})
    assert expand(original-(y1*y4-y2*y3+x2*y4+x3*y1-2))==0
    x=(u,m+a*u-a**2,a*m+v/a-a**-2,v)
    f=E4(x,ys)
    fixed={v:-y2-a*y4,u:-y3-y1/a}
    eliminated=f.subs(fixed,simultaneous=True)
    W=y4+a*y1
    Q=y1*y4-a**2*y4-y1/a**2-(y2+a*y4)*(y3+y1/a)-2
    assert expand(eliminated-m*W-Q)==0
    Q=Q.subs({y1:Y,y4:-a*Y})
    assert expand(Q+a*Y**2-(a**3-a**-2)*Y+(y2-a**2*Y)*(y3+a**-1*Y)+2)==0
    quad=Q.subs({y2:n+b*Y-b**2,y3:b*n-a*Y/b-b**-2})
    assert factor(diff(quad,n,2)+2*b)==0
    assert expand(quad.subs({a:1,b:1})+Y**2+(n-1)**2+2)==0
    specialized=Q.subs({a:1,y2:Y-5,y3:-Y-5})
    assert expand(specialized+Y**2+27)==0
    # Verify both SL4 restriction formulas by expanding the actual exterior
    # polynomial with singleton z^-4 and a size-four scaled SL4 block.
    z,T,c1,c2,c3=symbols('z T c1 c2 c3',nonzero=True)
    defining=Poly((1+z*c1*T+z**2*c2*T**2+z**3*c3*T**3+z**4*T**4)
                  *(1+z**-4*T),T)
    data=[defining.nth(i) for i in range(1,5)]
    found={a:z**-4,u:data[0],m:z**2*c2,v:data[3]}
    assert all(expand(eq.subs(found)-value)==0 for eq,value in zip(x,data))
    # Verify the two-singleton specialization in the actual SL3 polynomial.
    defining=Poly((1+(Y-2)*T+(-Y-2)*T**2+T**3)*(1+T)**2,T)
    assert tuple(defining.nth(i) for i in range(1,5))==(Y,Y-5,-Y-5,-Y)


if __name__=='__main__':
    print('All 248 root weights agree with (1); order-five Hessian determinant mod 11:',full_rank_weights())
    print('Parabolic opposition covers:',check_coverage())
    check_elimination()
    print('All exterior restrictions, elimination identities and leading coefficients verified.')

