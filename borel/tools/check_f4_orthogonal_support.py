"""Symbolic tests for the orthogonal coefficient and its degree lower bounds."""

from itertools import product
import sympy as s


def zero(expr):
    assert s.cancel(expr) == 0, expr


def coefficient():
    beta,P,dP,A,db,S,ds=s.symbols("beta P D A db S ds")
    # Differentiate in an arbitrary curve parameter, holding w fixed.
    # z denotes beta**(-A), and r=beta*z*dP is constant.
    z=s.Symbol("z")
    dz=-A*z*db/beta
    beta_z_dot=beta*dz+db*z
    Tdot=-(A-1)*(db*P+beta*dP*ds)/A
    Bdot=(beta_z_dot*P+beta*z*dP*ds)/A-beta*z*dP*ds
    zero(Bdot-z*Tdot)
    # First-shift check: delta=(a-1)/(A-1), d log c=...
    a=s.Symbol("a")
    delta=(a-1)/(A-1)
    zero((1-delta)*A/(A-a)-A/(A-1))
    print("Coefficient derivative and first-shift exponents passed")


def attachments():
    t,z,h,y,a,b=s.symbols("t z h y a b")
    x=s.Symbol("x")
    # The intermediate inactive root on 13 and 24.
    for j,P in enumerate((t+1/t, t*t+1+1/(t*t)), start=1):
        for sign in (1,-1):
            B=((sign*y-1)*P-x*t*P.diff(t))*t**j
            x0=(1-sign*y)/j
            zero(B.subs(x,x0).expand().coeff(t,0))
            c=B.subs(x,x0).expand().coeff(t,2)
            assert c!=0
            L=a+j*b
            F=-L+b*c*z/(1+c*z)
            sol=L/(c*(b-L))
            zero(F.subs(z,sol))
            assert s.cancel(F.diff(z).subs(z,sol))!=0
    # 14. Test the diagonal and axial leading charts after removing poles.
    v,w=s.symbols("v w")
    C=v+1/v
    T=w+1/w
    V=v-1/v
    W=w-1/w
    zero(W*C+T*V-2*(v*w-1/(v*w)))
    zero(W+V-(v*w-1)*(1/v+1/w))
    U=z-1/z
    # (sqrt(z)-1/sqrt(z))^2=(z-1)^2/z.
    F=a*s.diff(U,z)/U+s.Rational(1,2)*b*(2/(z-1)-1/z)
    zero(F*z*2*(z*z-1)-(2*a*(z*z+1)+b*(z+1)**2))
    zero(s.discriminant(2*a*(z*z+1)+b*(z+1)**2,z)+16*a*(a+b))
    # Singular parameter x=1. Compute both limits from the full attachments.
    q1=h*(1+T*C)+x*W*C+y*T*V
    q2=-(T+C)+x*W+y*V
    sub={w:z/t,x:1+t}
    zero(s.cancel(t*q1.subs(sub)).subs(t,0)-z*((h+1)*C+y*V))
    zero(s.cancel(q2.subs(sub)).subs(t,0)-(z-C+y*V))
    H=a/z+b/(z-C)
    zero(H.subs(z,a*C/(a+b)))
    assert s.cancel(H.diff(z).subs(z,a*C/(a+b)))!=0
    print("Intermediate 13/24 pole charts and both B2 directions passed")


def orders():
    C=s.Matrix([[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])
    inv=C.inv()
    supports={}
    for d in product(range(2),repeat=4):
        S=''.join(str(i+1) for i,x in enumerate(d) if x)
        if not 2<=len(S)<=3:
            continue
        a,b,c,f=inv*s.Matrix(d)
        # Affine bounds in the positive labels of the support.
        bounds={
            '12':[2*(b-1)],
            '13':[c-1,4+2*a],
            '14':[2*(a+f-1),2*a+f],
            '23':[2*a-1,2*f-1],
            '24':[3*(b-1),4+2*(b+f)],
            '34':[2*c/3-1],
            '123':[2*f-1],
            '124':[2*(b+f-1)],
            '134':[a+c-1],
            '234':[2*a-1],
        }
        assert S in bounds and min(bounds[S])>8 or S=='34'
        L=s.Matrix([int(str(i+1) in S) for i in range(4)])
        for angle in range(4):
            if L[angle]:
                continue
            omitted=0 if angle<2 else 3
            if S!='14':
                diff=L.T*inv-2*inv.row(omitted)
                vals=[diff[j] for j in range(4) if L[j]]
                assert min(vals)>=0, (S,vals)
            if (omitted,S) in ((3,'123'),(0,'234'),(0,'134'),(0,'34')):
                diff=L.T*inv-4*inv.row(omitted)
                assert min(diff[j] for j in range(4) if L[j])>=0
        supports[S]=list(map(int,bounds[S]))
    assert len(supports)==10
    assert inv.row(2)*2/3==s.Matrix([[s.Rational(8,3),s.Rational(16,3),4,2]])
    assert [(i,j) for i in range(1,4) for j in range(1,5)
            if 4*i+2*j-1<=8]==[(1,1),(1,2)]
    print("Orthogonal lower bounds at the positive label minima:",supports)


if __name__ == "__main__":
    coefficient()
    attachments()
    orders()
