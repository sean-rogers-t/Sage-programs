# Exact residual determinant on the F4 supports 123 and 234

## Statement and notation

Work with the logarithmic Hessian determinant \(J\) of a fixed
irreducible character on the original F4 torus. We prove the
following strengthening of [the one-end argument](WALL_F4_ONE_END.md)
for exactly one missing end, with every other label positive.
After the forced squares
\[
 B_*=\prod_{\alpha>0\ {\rm short}}(1+t^{-\alpha})^2
         \quad\text{when both ordinary short labels are odd}
\]
are removed, \(J\) is reduced irreducible. In other cases here
\(B_*=1\). The product is taken up to Laurent units. This is
a project deduction. The fixed-map inputs are
[Kostant–Michor](https://arxiv.org/abs/math/0109066) and
[Rogers](https://arxiv.org/abs/1701.01538). We also use Weyl's
character formula and the GL3 alternant theorem cited in §6.

Use the notation of the one-end argument. From the missing end
the three positive positions are \(P,B,C\), with ordinary labels
\(u,v,w\), shifted labels \(N,n,M\). Use paired variables \(p,q\)
at \(P\), simple letters \(x,y\) at \(B,C\), and heights
\(a,a,b,c\). Put \(m=-C_{BP}\), using Cartan coroot rows.
Then
\[
 \begin{array}{c|c|c|c|c}
 m& (P,B,C)&a& b& c\\ \hline
 1&(3,2,1)&3u+4v+2w&4u+6v+3w&2u+3v+2w\\
 2&(2,3,4)&3u+2v+w &8u+6v+3w&4u+3v+2w
 \end{array}
\]
In particular \(1/3<c/(2a)<1/2\) for \(m=1\), and
\(0<c/(2a)<1\) for \(m=2\). Both shifted short labels being
even corresponds to \(m=2,\ n,M\) even.

The simple prime \(K\) carrying the first determinant layer
and stability of the complementary product are from §1 of
the one-end argument. Use [§1 of the middle refinement](F4_MIDDLE_EXACT.md)
for the vanishing label of the complement at the paired
position. Write \(A=J/(KB_*)\) with the usual monomial
normalization and constant one. Its centered orbit hull thus
has only possible labels at \(B,C\). It suffices to show
\(A_0=A|_{p=q=0}=1\). All multiplicities are retained.
Set
\[
  f=f_{v,w}=\frac{1-x^n-y^M(1-x^{n+M})+x^n y^{n+M}(1-x^M)}
                  {(1-x)(1-y)(1-xy)},\qquad
  L=h_m(1,x,xy),\qquad G=\frac{f^3}{xy}\det D^2\log f .
\]
Here \(h_s\) is complete homogeneous, and \(D\) denotes
log derivatives. The actual normalized character \(g\) begins
with \(f(1+(p+q)L)\) up to terms of degree two in \(p,q\).
By [face extraction](F4_MIXED_EDGES.md), equation (6),
\[
              A_0\, B_*|_{p=q=0}\ \bigm|\ G f L,                \tag{1}
\]
where the nontrivial normalized forced restriction is
\(((1+x)(1+y)(1+xy))^2\). The face is Weyl symmetric after
centering. We exclude first the curvature roots, then the
exact binomials, the attachment \(L\), and the moving germs
of \(G\). The last step excludes the nonbinomial part of \(f\).

## 1. Curvature roots of the simple strings

At either edge of shifted label \(s\) put
\(S=1+\cdots+x^{s-1},\ W=S D_x^2 S-(D_x S)^2\), interchanging
letters when necessary. All nonzero roots of \(W\) are simple
and off the unit circle by [the geometric series argument](F4_MIXED_VERTEX.md),
§5. They cannot occur at \(C\), or at \(B\) for \(m=1\), by the
ordinary curvature calculation in [§3](WALL_EFFECTIVE.md).
We strengthen the remaining test in §4 of the one-end argument.

At \(B,\ m=2\), take \(s=n,\ x=\xi\) such a root and set
\(v_0=S(\xi)/n,\ Y=v_0+1/v_0\). The curvature equation there is
\[
        \frac{n+1}{Y+2}=
        \frac{4a(Y-2n)}{Y^2-3nY+3n^2-1}+\frac{c}{Y-2n}.         \tag{2}
\]
This is a necessary condition from the first-order Hessian
Schur complement, using \(2b=4a+c+n-1\). Its denominators
are nonzero by the same argument. Here \(n\ge3\), as \(n=2\)
has no such root. The quadratic denominator is positive on
the real line. Since \(c>n+1\), a real solution of (2) would
have to be less than \(-2\), by signs between the poles and
comparison of the last term above \(2n\). This would make
\(v_0\) negative real, and
\(\xi=(1-nv_0)/(v_0^2-nv_0)>0\), impossible by positivity
of \(W/\xi\). The same holds for every conjugate.

The cleared equation is a nonzero cubic over the rationals,
so \(Y\) has degree two, since an irreducible cubic has a real
conjugate. Inversion of \(v_0\) inverts \(\xi\), so
\(t=\xi+\xi^{-1}\) belongs to \(\mathbb Q(Y)\). It is nonreal:
a real \(t\) with \(|\xi|\ne1\) would force \(\xi\) real.
It is integral because \(W/x\) is monic with constant one.
Thus \(|\operatorname{Im}t|\ge\sqrt3/2\) by the discriminant
of its integral quadratic. Invert if necessary to have
\(r=|\xi|>1\). Then \(r-1/r\ge\sqrt3/2\), so \(r>3/2\).
The geometric sum gives
\[
       \frac{r^n-1}{(r+1) r^{(n-1)/2}}\le n .
\]
The left side increases with \(r>1\) (write \(r=e^{2z}\)
and use \(\sinh(nz)/\cosh z\)). At \(r=3/2,n=20\) it already
exceeds 20, and increasing \(n\) multiplies it by more than
\(\sqrt{3/2}\). Therefore \(n\le19\).

For reproducibility put \(P_0=2,P_1=t,P_{i+1}=tP_i-P_{i-1}\).
The curvature equation for \(t\) is
\((P_n-2-n^2(t-2))/(t-2)^2=0\). The complete list of irreducible
quadratic factors for \(3\le n\le19\), and the required heights
from (2), is
\[
 \begin{array}{c|c|c}
 n&\text{factor}&(a,c)\\ \hline
 4&t^2+4t+8&(-5/8,0)\\
 5&t^2+t+4&(-6/5,12/5)\\
 7&t^2+3t+4&(-1,0)
 \end{array}
\]
For each factor \(Q\), substitute \(v_0=S(x)/n\) in (2) modulo
\(x^2 Q(x+x^{-1})\). The latter quartic is the minimal polynomial:
otherwise \(x=\xi\) would itself be nonreal quadratic, an
algebraic unit of modulus one. Equating coefficients of the
cleared remainder gives the table. All three violate positivity.
This completes the curvature exclusion.

## 2. No extra exact binomial on the face

Suppose \(\zeta\ne1,\ \zeta^n=\zeta^M=1\). Then \(f,G\)
both have the exact factor \(x-\zeta\). Indeed the A2 numerator
pairs to zero under reflection, and the log Hessian has at most
a double pole along that single binomial. The \(f\) factor is
simple by its edge. For \(G\), the edge coefficient is
\(W S(1+x)/x\), simple there except possibly at \(-1\).
At \(-1\) the exact factor is still simple: by the odd-label
formula (4) of [the triangle proof](F4_MIXED_TRIANGLE.md),
the two slopes for \(x+1\) in \(y\) are zero and
\(-4\) for \(M>2\), or zero and \(8/n\) for \(M=2\).
Thus a forced sign is exhausted in (1). The A2 symmetry
transports any one of the three root directions to the others.
If \(\zeta\ne-1\) and \(S_m(\zeta)\ne0\), the two-arrival
pencil of [the one-end proof](WALL_F4_ONE_END.md), §3, already
excludes the exact binomial in \(A_0\). It remains to treat
\[
                           S_m(\zeta)=0 .                         \tag{3}
\]

The key is to keep **the other ordinary letter \(y\) free**.
At general \(y\) near zero write \(t=g,\ \log(x/\zeta)=X(t,y,p,q)\).
At \(t=p=q=0\) the root is stationary in \(y\). Write
\[
 b_0=D_x f(\zeta,y)
    =-\frac{n-(n+M)y^M+M y^{n+M}}{(1-\zeta)(1-y)(1-\zeta y)} ,
 \qquad \kappa=D_y^2\log b_0 .
\]
In particular \(b_0(0)\ne0\), \(\kappa(0)=0\), and
\(\kappa\) is not identically zero since \(b_0\) is a nonconstant
polynomial with nonzero constant. As in the shifted reflection
calculation for (4) in §3 of the one-end proof,
\[
 X(0,y,p,q)=C_0(y)H(p,q)+O_{\ge s+1},\qquad
 \begin{array}{c|c|c}
 &H&s\\ \hline
 \zeta^{mN}\ne1 & h_N(p,q)&N\\
 \zeta^{mN}=1   & pq h_{N-1}(p,q)&N+1 .
 \end{array}                                                     \tag{4}
\]
Here \(h_j(p,q)=\sum_{i=0}^j p^i q^{j-i}\). In the second
case the first term from the shifted reflection vanishes
identically at \(\zeta\) for every \(y\), and the next one
is nonzero since \(\zeta^m\ne1\). More precisely \(C_0\)
is up to sign \(f_{v+ms,w}(\zeta,y)/b_0\); in particular
\(C_0(0)\ne0\). This follows by summing the two opposite
shifted numerator cosets over the retained A2 and the
inactive A1. Through degree \(N+1\) they give
\(-f_{v+mN,w}h_N(p,q)+f_{v+m(N+1),w}pq h_{N-1}(p,q)\).
An earlier active \(B\) step increases the cost by at least
two. The inverse-denominator unit does not move the zero.
Also \(D_x g|_{t=0}=b_0(1+(p+q)L(\zeta,y)+O_{\ge2})\).

We give the local determinant calculation for both possible
branches. Scale \(p,q\) by \(\epsilon\) and retain the letters
for the directions. Put
\[
 V=D_p-D_q,\quad
 W_0=D_y-r(D_p+D_q),\quad r=(c-D_y\log b_0)/(2a),\quad
 \alpha=D_y\log C_0-sr .
\]
These are the limiting tangents annihilating the mixed normal
row of the Hessian, as in (9) of the [face proof](F4_MIXED_EDGES.md).
All contractions hold the displayed vector coefficients fixed.
The two roots, over the field of general \(y,p,q\), have the
following leading terms, writing \(L_*=L(\zeta,y)\).
\[
 \begin{aligned}
 t_1&\sim\epsilon^{s-1}\frac{b_0 C_0\,V^2 H}{L_*(p+q)},\\
 t_2&\sim\epsilon^s\frac{b_0 C_0}{\kappa}
 \left((D_y^2\log C_0)H+
             \alpha^2\left(H-\frac{(V H)^2}{V^2 H}\right)\right).
 \end{aligned}                                                    \tag{5}
\]

For verification take \(D_x\) and the three log directions at
fixed \(t\). Use \(D_x\) and a common transverse direction as
pivot. This is invertible at zero since the latter couples
to the normal by \(-2ab_0\) and has zero diagonal. Adjust
\(V,W_0\) by \(O(\epsilon+t)\) times that direction to kill
their mixed normal terms exactly. With primes denoting tangent
derivatives, the block before the last pivot is
\(-D_xg\, X''+t\,\nu\nu^t\), where
\(\nu=(c,a,a)+b X'\). On these adjusted vectors the mixed
equation gives \(\nu=(D_xg)'/(D_xg-bt)\). Expand
\(X=X|_{t=0}+t/(D_xg|_{t=0})+O(t^2)\).
The first derivative squares cancel, leaving to first order
in \(t\) the log curvature of \(D_xg|_{t=0}\) in addition
to the displacement Hessian. The error in a contraction
involving a \(p,q\)-only direction is \(O(t^2\epsilon)\)
rather than just \(O(t^2)\), since such a derivative kills
the constant term in \(p,q\). The couplings to the common
transverse pivot direction are \(O(\epsilon^s+t\epsilon)\)
when both tangent contractions are taken perpendicular to
the normal row, except that for \(W_0\) the unadjusted
\(t\nu\nu^t\) can give order \(t\). In the latter case its
square or product with the other coupling is still higher
order. In particular at \(t=O(\epsilon^{s-1})\) the \(VV\)
entry starts with
\[
              -b_0 C_0\epsilon^s V^2H+t\epsilon L_*(p+q),
\]
the \(VW_0\) entry is \(O(\epsilon^s)\) and the \(W_0W_0\)
entry is \(\kappa t+O(\epsilon^s+t^2)\).
Here the \(VV\) estimate uses \(\nu(V)=O(\epsilon)\) and no
\(y\)-component of the adjustment to \(V\). At the second
scale \(t=O(\epsilon^s)\) the whole block to order \(s\) is
\(-b_0\epsilon^s D^2(C_0 H)\) on \(V,W_0\), plus
\(\kappa t\) in the last entry. Eliminating the first
entry gives the second line of (5). This also covers \(s=2\).
Both roots are simple at their respective scales. They exhaust
the two local zeros after removing the initial transverse
power: the coefficient at order one is proportional to
\(G f L_*(p+q)\), with \(L\) evaluated on the face before
taking the root, and has order two at \(x=\zeta\) for general
\(y\). Here the common omitted height is nonzero.

If \(A_0\) contains \(x-\zeta\), it must select at least one
of these roots. More precisely the multiplicity at the edge
in \(x\) may exceed the exact binomial multiplicity. For the
argument about regularity at \(y=0\) we first remove this
possible complication. Sections 3–4 below exclude \(L\)
and every other moving germ of \(G\) passing through this edge
point, independently of (5). No other germ of \(f\) is possible
since its edge is simple. Thus after removing its exact
\((x-\zeta)^j\) the face of \(A\) is a unit at \((\zeta,0)\).

In particular the monic Weierstrass polynomial in \(t\)
for this factor has coefficients regular also at \(y=0\).
If \(t_1\) is among the selected roots, the leading term of
their sum in degree \(s-1\) has a pole at \(y=0\) by (3), as
\(b_0 C_0\) is a unit and \(V^2H\ne0\). Otherwise the selected
root \(t_2\) itself has a pole in its leading coefficient,
since \(\alpha(0)=-sc/(2a)\ne0,\ D_y^2\log C_0(0)=0\)
and \(H-(V H)^2/V^2 H\) is nonzero. For the last claim take
positive \(p,q\) and use strict Cauchy–Schwarz on the distinct
difference weights in (4). Both alternatives contradict
regularity. This excludes (3), subject to the two local
exclusions now proved.

## 3. The attachment polynomial

The irreducible \(L=h_m(1,x,xy)\) is a linear form or smooth
conic in \(1,x,xy\). At general points of \(L=0\), \(f\)
and \(G\) are units, as verified in the computations below.
Thus if selected, \(L\) occurs simply in (1). Precisely as
in [§2 of the paired calculation](F4_MIDDLE_EXACT.md),
the direction \(p=-q\) forces
\[
 (DL)^t (D^2\log f)^{-1}DL=
   \begin{cases}
   L^2 &m=1,\\ h_2(1,x^2,x^2 y^2)&m=2
   \end{cases}
            -2[N=2] f_{v+2m,w}/f .                              \tag{6}
\]
Indeed the retained triangle in that calculation may be
replaced by this ordinary A2. Only the first denominator
and the log coefficient in pure transverse degree two enter.
The denominator is still given by (5) there, now at
\({\bf r}=(1,x,xy)\), and the first opposite reflection
increases the ordinary label at \(B\) by \(mN\).
The calculations use derivatives before restricting to \(L=0\).

### \(m=1\)

Use \(x=-1/(1+y)\), so \(x=-1+y+O(y^2)\).
For even \(v\), set \(E=v(v+2)/4\) and
\(d_0=1+4[M>2]\). The log Hessian has leading entries
\(E,-y,d_0 y^2\), and \(DL\) has leading entries \(-1,-y\).
Therefore \(f,G\ne0\) generically and the limit of the left
side is \((E+2+d_0)/(E d_0-1)>0\). The right side is
nonpositive in the limit.

For odd \(v\), set \(C_1=(v+1)/2\).
By [the sign expansion](F4_MIXED_TRIANGLE.md), (4),
\(f\sim C_1 y\). The Hessian entries have first terms
\(-1/y^2,\ O(y),\ b_* y^2\), where
\[
 b_*=5-9[M=3]/C_1\ \ (M>2),\qquad b_*=1-4/C_1\ \ (M=2).
\]
Thus the left side has limit \(1/b_*\) when \(b_*\ne0\),
whereas the right tends to \(-2[N=2]\, (C_1+1)/C_1\).
They differ. For negative \(b_*\) the only cases to check
are \(M=3,C_1=1\) or \(M=2,C_1=1,2,3\).
For \(b_*=0\) the Hessian determinant tends to zero but
is not identically zero on the curve by the evaluation
\((x,y)=(2,-3/2)\) for \((v,w)=(7,1)\) in the triangle
argument. The numerator of the left side, computed with the
adjugate, tends to \(-1\), so a pole is impossible as well.

### \(m=2\)

Take a primitive cube root \(\zeta\). On \(L=0\),
\(x=\zeta\exp(-(1-\zeta)y/3+O(y^2))\).
In particular the coefficient of \(y\) in \(L\) at fixed
\(x=\zeta\) is \(-1\). If \(3\nmid n\), \(f\) is a unit,
\(G\) is nonzero at the edge and the first curvature entry
is nonzero. The left side has nonzero limit
\((D_x S_2)^2/(D_x^2\log S_{n-1})\) there, since the mixed
entry is \(O(y)\) and the second pivot has order one.
The right side tends to zero unless \(N=2,\ n\equiv1\pmod3\).
In that case the two limits are \(-9/(v(v+2)\zeta)\)
and \(2/\zeta\), again distinct.

For \(3\mid n\), \(f\) has order one because its own implicit
zero has zero linear slope. The \(xx\) entry of the log
Hessian has order \(-2\), the mixed entry is \(O(1)\) and
the \(yy\) entry is generically nonzero. In this case one
must keep a possible correction at \(M=2\), addressed below.

More precisely \(f=(n/3)y+O(y^2)\). At fixed \(x\), its
\(y^2\) coefficient includes \(-[M=2]S_{n+1}\) from the
reflected numerator. Hence the \(yy\) log entry is
\[
        (1+\zeta)\big(1-[M=2]12/n\big)y+O(y^2).
\]
If the parenthesis is nonzero, the left side of (6) starts
with \(y\) divided by this coefficient of \(y\), by \(D_y L\sim-y\)
and the orders above. At \(N=2\) the right side has a pole.
Otherwise it starts with \(2y/(1+\zeta)\), so the only
cases still to check are \(M=2,\ n=12,24\).

For these two cases take \(x=1,\ y^2+2y+3=0\) on \(L=0\).
One can check the required inequalities by reduction modulo
43 at \(y=15\). Put \(U=fD^2 f-Df(Df)^t,\ J_U=\det U\) and
\(P=h_2(1,x^2,x^2 y^2)\). The following table gives the
residues of \(f,J_U\) and of
\(f^3(DL)^t\operatorname{adj}(U)DL-J_U(P f-2i f_{v+4,w})\)
for \(i=0,1\).
\[
 \begin{array}{c|rrrr}
 n& f&J_U&i=0&i=1\\ \hline
 12&31&17&1&21\\
 24&22&18&19&3
 \end{array}
\]
This is an integral polynomial test, so the nonzero residues
exclude the identities in characteristic zero. It also proves
that \(G\) is generically nonzero there. Thus \(L\) cannot
occur in (1) on the left.

## 4. The other germs of \(G\)

We check all edge zeros of \(G\) other than the curvature
zeros and the exact binomial germs. We may start at either
edge. In this section write \(x\) for the starting letter and
\(y\) for the other, with shifted labels \(n,M\) **in that
order**. The height of the other letter is \(c'\), so \(c'=c\)
when starting at \(B\). The attachment is \(L=h_m(1,x,xy)\)
at \(B\), or \(h_m(1,y,xy)\) at \(C\).

At any simple moving germ of \(G\) on which \(f,L\) are
generically nonzero, a divisor in the face must satisfy
\[
                V\log f-b'(V)+2a V\log L=0,                    \tag{7}
\]
by the two-variable curvature test, with \(b'\) the face
height covector. Here \(V\) spans the log Hessian kernel
of \(f\). Recall \(G(x,0)=W S(1+x)/x\).

### Nonreal string roots

At a nonreal root \(\zeta^n=1\) with \(\zeta^M=1\) the exact
germ already accounts for the simple zero. If \(\zeta^M\ne1\)
the moving calculation of §2 in the one-end proof gives
\[
 \log(x/\zeta)=\frac{M^2(\zeta^M-1)}{n(1+\zeta)}
                  y^{M-1}+O(y^M),\qquad
 V=D_y+O(y^M)D_x,\qquad V\log f=O(y).
\]
The germ is distinct from that of \(f\) and simple. When
\(L\) is a unit at the edge, (7) tends to \(-c'=0\),
impossible. The remaining case is the start at \(B\),
\(m=2\) and \(\zeta\) a primitive cube root. If \(M>2\)
then \(V\log L\to1\), excluded by \(c/(2a)<1\). For \(M=2\)
we have
\(L=(12/n-1)y+O(y^2),\ VL=-y+O(y^2)\).
The quotient has a pole or tends to \(n/(n-12)\), again
impossible. The two germs cannot coincide identically by §3.

### The sign

For even ordinary starting label \(v=n-1\), \(f=1\) at the
sign, and \(G\) has a simple root. If the first ratios are
units there, the edge bound from omitting the ordinary
neighbor already excludes this zero, since that bound is
\(W S^2 L(x,0)^2\) up to monomials. Otherwise start at \(B\)
with \(m=1\). Use \(E,d_0\) from §3. By (4) of the triangle
proof the \(G\) germ has
\[
 x=-1+Z y+O(y^2),\qquad Z=1/E-4[M>2].
\]
The null vector is \(V=D_y+(y/E+O(y^2))D_x\), so
\(V\log L\to(E+1)/(d_0 E-1)\). This exceeds one for \(M=2\)
and is at most \(1/3\) otherwise, incompatible with (7).

For odd ordinary starting label let \(C_1=n/2\).
The same expansion shows that the two slopes \(Z\) of \(G\)
at this edge are distinct, solving
\[
 \begin{cases}
    Z(Z+4)=9[M=3]/C_1,&M>2,\\
    Z(C_1 Z-4)=0,&M=2 .
 \end{cases}                                                      \tag{8}
\]
The expansions initially computed for nonzero \(Z\) determine
the entire initial quadratic by polynomial identity. Thus both
germs are simple. For even \(M\), zero slope corresponds to the
exact binomial, so set that germ aside. For odd \(M\) the
implicit zero of \(f\) is curved, with nonzero first displacement
of order \(M\), so it is distinct from either \(G\) germ.
Indeed the bordered moment is nonzero at a general smooth
point of such a moving zero by the nonzero log curvature.

On every remaining germ \(V=D_y+O(y^2)D_x,\ V\log f=O(y)\).
For nonzero slope this follows from the log entries used in
§3. To include zero slope, put \(t=f\) and solve
\(\log(-x)=X(t,y)\) as in the moving calculation.
The mixed entry in the fixed-\(t\) frame is
\((D_y D_x f|_{\text{outer derivative at fixed }t})/t\)
and the normal pivot is \(-(D_x f)^2/t^2+O(1/t)\).
Here the numerator of the mixed entry is \(O(y)\), and
\(D_y X=O(y^M+ty)\) since the original zero starts moving
at order \(M\). This proves both estimates even when \(t=o(y)\).

If \(L\) is a unit at the edge, (7) is impossible. Otherwise
\(m=1\) at \(B\), and \(V\log L\to1/(1-Z)\) for \(Z\ne1\),
with a pole for \(Z=1\) by §3. In (8) every slope is nonnegative
or at most \(-4\), hence none gives a value strictly between
\(1/3\) and \(1/2\). This completes the exclusion and also
justifies the regularity assertion used at the end of §2.

## 5. The nonbinomial part of \(f\) has no end degree

Every irreducible factor selected in \(A_0\) must now divide
\(f\), up to units. Here is a precise way to see exhaustion.
A positive-dimensional Minkowski summand of an orbit polygon
has a nontrivial edge exposed by a normal also exposing an edge
of the polygon. Every such normal is a Weyl translate of a
simple edge normal. This applies also to a segment summand.
Take the common factors with \(G\) and \(L\) in (1).
By face symmetry all their possible edge zeros have been
tested in §§1–4, including exact binomials and possible
intersections of germs. Neither \(G\) nor \(f\) can have a
hidden common moving factor: an edge of such a factor would
give such a common germ. Thus no positive-dimensional
contribution remains from \(G\) or \(L\).

For the last part we recall exactly the paired moving-zero
identity from §§2–3 of [the one-end argument](WALL_F4_ONE_END.md).
At a general curved simple zero of \(f\) selected by \(A_0\),
take \(F_j=f_{v+mj,w}\) on that curve. If \(F_N\) is generically
nonzero, the paired displacement, compared through degrees
\(N,N+1\), requires odd \(N\) and
\[
     \frac{F_{N+1}}{F_N L}=
       \frac{4g_2}{L^2}\frac{(N+1)^2-3}{N-1}
                         +\frac{2(N+2)}{a},                     \tag{9}
\]
where \(2g_2=L^2\) for \(m=1\) or \(h_2(1,x^2,x^2y^2)\)
for \(m=2\). This is the same identity as (5) of
[the middle proof](WALL_F4_MIDDLE.md). Its hypotheses concern
general points of the moving curve. In particular the log
curvature must be nonzero there and the other factors in (1)
must be units there. These claims do not require every ratio
to remain a unit at an edge used to specialize the identity.

Start at the \(C\) edge with \(y=\zeta,\ \zeta^M=1\) and
\(\zeta^n\ne1\), allowing \(\zeta=-1\).
The implicit zero of \(f\) moves in \(\log(y/\zeta)\) with
first term \((\zeta^n-1)x^n/M\). It therefore has nonzero
log curvature generically. On this moving curve the two
shifted functions \(F_N,F_{N+1}\) have identical nonzero
leading terms of order \(n\) since their own motions begin
later. Also \(L\to1,\ 2g_2\to1\). Thus (9) has limit one on
the left but strictly greater than one on the right. Every
common root of the two shifted edges has already been dealt
with by §2, so \(A_0\) has zero degree at \(C\).

## 6. The last triangle

For clarity we use a published absolute irreducibility theorem,
[Rajan, Theorem 2, also attributed there to Dvornicich and
Zannier](https://www.ams.org/tran/2014-366-12/S0002-9947-2014-06080-7/S0002-9947-2014-06080-7.pdf#page=3).
For a strictly decreasing GL3 exponent sequence
\((n+M,M,0)\), the alternating determinant divided by that for
\((2d,d,0)\), \(d=\gcd(n,M)\), is absolutely irreducible unless
the two sequences coincide, in which case the quotient is one.
Thus \(f\), up to Laurent units, is the product of the obvious
\(d\)-th-root binomials and this one quotient evaluated at
\((1,x,xy)\). Indeed the quotient of the two Vandermonde
determinants is the product over the three pairs of letters.
Absolute irreducibility passes to the dehomogenization since
the polynomial is homogeneous and has no coordinate factor,
and to the torus by localization and the unimodular monomial
change. Its two edge degrees are \(n-d,M-d\) by subtracting
the binomial widths. Therefore a remaining factor with zero
\(C\)-degree requires
\[
                  M=d,\qquad n>M,\qquad M\mid n .
\]
It is then \(h_{n/M-1}(1,x^M,(xy)^M)\) up to units.

At a primitive \(n\)-th root \(\zeta=e^{2\pi i/n}\) on the
\(B\) edge we have \(n\ge4,\ \zeta^M\ne1\), with \(L\)
nonzero. The simple zero of \(f\) has first log displacement
\((\zeta^M-1)y^M/n\). Thus \(F_N\) is generically nonzero:
if \(\zeta^{mN}=1\) its own displacement has distinct
denominator \(n+mN\), and otherwise its edge value is nonzero.
The former case is impossible in (9), after clearing the
denominator, since \(F_{N+1}\) does not vanish at that edge.
For the other case the magnitude of the left limit is at most
\((m+1)/|S_m(\zeta)|\). Indeed
\[
  \frac{F_{N+1}}{F_N}\longrightarrow
       \frac{1-\zeta^{m(N+1)}}{1-\zeta^{mN}},
\]
and the shortest nonzero chord and triangle inequality give
the bound. For \(m=1\) this is at most two after division by
\(|L|\), and \(4g_2/L^2=2\). For \(m=2,\ n\ge8\) it is at
most \(3/(1+\sqrt2)\), and
\[
          \frac{4g_2}{L^2}\longrightarrow
             \frac{2(1+2\cos(4\pi/n))}{(1+2\cos(2\pi/n))^2}
                    \ \ge\ 2/9 .
\]
As \(((N+1)^2-3)/(N-1)\ge13/2\) for odd \(N\ge3\), these
bounds contradict (9).

It remains to check \(m=2\) and \((n,M)=(4,2),(6,2),(6,3)\).
At \(n=4\), the left limit is zero since \(N\) is odd.
The right is strictly negative: the first multiplier is
\(-2\), and \(a=3u+2v+w\ge 3(N-1)\).
At \(n=6\), the first multiplier vanishes. We already know
\(3\nmid N\). If \(N\equiv2\pmod3\) the left side tends to
zero, impossible. Suppose \(N\equiv1\pmod3\).

* For \(M=2\) the entire proposed curve is \(h_2(1,x^2,(xy)^2)=0\).
  Thus \(g_2\) vanishes on it. The ratio \(F_{N+1}/F_N\) is
  invariant under changing \(x\) to \(-x\) with \(xy\) fixed,
  as seen from the two alternating numerators with only even
  exponents. The curve is preserved by this change, whereas
  \(L=h_2(1,x,xy)\) changes by a nonzero multiple of \(x(1+xy)\)
  on it. This contradicts (9), whose constant second term is
  nonzero.
* For \(M=3\) use a second point of the same irreducible curve,
  at \(x=-1,y=0\). The zero of \(f\) has log displacement
  \(-2y^3/n+O(y^4)\). For \(F_j\) the corresponding denominator
  is \(n+2j\) and its log derivative at that edge is
  \(-(n+2j)/2\). Hence \(F_{N+1}/F_N\to(N+1)/N\).
  Here \(L\to1,\ 4g_2\to6\). This too contradicts (9).

Therefore \(A_0=1\). All labels of \(A\) vanish and the orbit
hull is a point, giving the claimed determinant formula.

## Verification

[The arithmetic check](tools/check_f4_one_end_exact.py) reconstructs
the curvature equation from the log slopes and checks the small
quadratics using \(Y=(2+\sum_{j=1}^{n-1}P_j(t))/n\) in the
quadratic field. The two conic exclusions use interlacing of the
GL3 rows in place of the alternating formula. It also verifies the
two leading polynomial equations in (5) from symbolic contracted
moments. The geometric derivation and the all-label exclusions
are needed in addition to these tests.

~~~sh
python tools/check_f4_one_end_exact.py
~~~

For a separate audit see [the independent review](F4_INDEPENDENT_REVIEW.md).
