# An alternative sign argument for F4 supports 12 and 34

**Claim.** After removing the forced short-root squares, the
complement of the distinguished Jacobian component has degree zero
on both active edges. Here is an alternative to §5 of
[the angular proof](F4_MIXED_UPPER.md) and the two-active part
of [the triangle proof](F4_MIXED_TRIANGLE.md). This project
deduction uses a transverse second derivative on a two-dimensional
face. It includes one exact low-degree check, with verification
instructions at the end. The determinant result strengthens the
width bound used for monodromy.

## 1. A test at a simple zero of the first layer

Use the order \(p,i,q,r\) and labels \(u,v,0,0\) of
[the edge proof](F4_MIXED_EDGES.md), with \(u,v>0\). Thus
\(h=-C_{iq}=1\) on 12 and \(h=2\) on 34. Let \(a_j\) be the
simple heights. Use letters \(x=x_i,\ y=x_p,\ Y=x_q,\ Z=x_q x_r\).
Reflection at \(r\) swaps the last pair, whose heights are
\(a_r,a_r\), since \(a_q=2a_r\). This swap and the original
polynomiality imply polynomiality in the paired letters.

By [the vertex proof](F4_MIXED_VERTEX.md), the upper-string proof
§§1–3 and the lower-string proof in the edge note, the normalized
complement \(A\) after dividing out the forced product has
centered orbit hull with labels \(j\) at \(i\) and \(l\) at
\(p\), all others zero. Its edge polynomials are \( (1+x)^j \)
and \( (1+y)^l \). Before forced subtraction the bounds are
\[
     j\le\begin{cases}h+1&v\text{ even},\\
                     2(h-1)&v\text{ odd},\end{cases}
     \qquad l\le2+2[u\text{ odd}] .
\]
Subtract two from both bounds when \(h=2,\ u,v\) both odd.
The centered product is Weyl invariant, with rational normalized
coefficients. The inputs here precede any sign-specific exclusion.

On the retained face let \(f=f_{v,u}\) be the A2 normalized
character, write \(S_b(w)=1+\cdots+w^b\), and set
\[
 n=v+1,\quad N=u+1,\quad P=h_h(1,x,xy),\qquad
 T=fP-f_{v+h,u},\qquad M=T/f,\qquad F=D^2\log f ,
\]
where \(h_h\) denotes a complete symmetric polynomial. The
alternant gives
\[
 (1-x)(1-xy)f
  = S_u(y)-x^n S_{u+n}(y)+x^{n+N}y^N S_{n-1}(y).                \tag{1}
\]
The other version swaps \(x,y\) and \(v,u\). Denote the
two-variable face of \(A\) by \(A_0\). By extracting the first
transverse layer,
\[
       A_0\mid G T/x,\qquad G=f^3\det F/(xy).                    \tag{2}
\]
This is the bordered determinant calculation in the edge note.
Powers of \(x,y\) do not affect divisibility since \(A_0(0,0)=1\).

Two tests will be used at general points of simple germs with
\(f\ne0\) in (2). If the germ belongs to \(A_0\), it lifts
analytically to \(A=0\) with the two transverse variables free.

* At a simple \(G=0\) with \(T\ne0\), for a log Hessian null
  vector \(V\), the curvature test (7) in the edge note gives
  \[
          V\log f-a_i V_x-a_p V_y+a_q V\log M=0.                \tag{3}
  \]
  Indeed the two transverse first-layer ratios are both \(M\).
* At a simple \(T=0\) with \(G\ne0\), a different test gives
  \[
       (D M)^t F^{-1} D M=
       \begin{cases}
             0&h=1,\\
             h_2(1,x^2,x^2y^2)-P^2&h=2 .
       \end{cases}                                              \tag{4}
  \]

For (4), write the full normalized character divided by \(f\) as
\(1+M(Y+Z)+R(Y^2+Z^2)+R'YZ+\cdots\).
On \(T=0\), the right side of (4) is \(2R\). Indeed for pure
\(Y\) one can set \(x_r=0\). The first inverse denominator
layer is \(P\), and the second is
\(\operatorname{Sym}^2 P+[h=1]\,x(1+y+xy)\).
The grade-two roots on the three-node diagram are precisely
\(2\alpha_q+\alpha_i,\ 2\alpha_q+\alpha_i+\alpha_p,\
2\alpha_q+2\alpha_i+\alpha_p\) when \(h=1\), and none when
\(h=2\). The numerator through grade two is
\(f-Y f_{v+h,u}\). An earlier \(i\) reflection would raise the
first \(q\) cost by at least two, and a repeat through \(i\)
costs at least three more. Thus on \(T=0\) subtract \(P^2\)
from the second denominator layer to get \(R\). For \(h=1\)
the three extra weights give exactly \(\bigwedge^2 P\).

Evaluate the Hessian divided by the full character, using its
log Hessian plus gradient square, along the proposed lift at
\(Y=\epsilon,\ Z=-\epsilon\). Use the face logs and \(D_Z\) as
pivot. At order zero the face block of the inverse pivot is
\(F^{-1}\), by the nonzero \(Z\) height and the rank-one
gradient square. In the remaining direction \(D_Y-D_Z\) the
diagonal starts with \(8R\epsilon^2\). The linear layer drops
out because \(Y+Z=0\), the mixed quadratic is killed, and the
gradient square here has order at least four since \(M=O(\epsilon)\).
The couplings to the pivot start with \((2\epsilon DM,0)\).
Thus the Schur complement forces (4), including when the lift
of the face variables has a nonzero linear part.

## 2. The sign at the inner node

First suppose \(v\) even. Write \(p_0=1+x,\ E=v(v+2)/4,\ d=[u>1]\).
Near \(x=-1,y=0\) we have \(f=1+O(p_0,y)\). On arcs
\(p_0=Z_0 y+O(y^2)\) the following leading matrix and first-layer
terms follow from (1) and its swapped version:
\[
 \begin{aligned}
 F_{xx}&=E+O(y),&
 F_{xy}&=-y+O(y^2),&
 F_{yy}&=(Z_0+4d)y^2+O(y^3),\\
 h=1:\quad M&=-\tfrac v2p_0-y+O_{\ge2},\\
 h=2:\quad M&=-\tfrac v2p_0^2-p_0 y+y^2+O_{\ge3}.
 \end{aligned}                                                   \tag{5}
\]
Here subscripts on \(F\) indicate log coordinates. For example
\([y]f=S_v(x)(1+x)\) and
\([y^2]f=S_v(x)S_2(x)-[N=2]S_{v+2}(x)\). In \(T\) the pure
edge term is \((S_v-1)S_{h-1}\), giving the stated first jets.

The \(G\) germ through this point is simple, with
\[
      Z_0=1/E-4d,\qquad V=D_y+(y/E+O(y^2))D_x .
\]
Indeed the edge of \(G\) is proportional to
\(W S_v(x)(1+x)\) near the sign, with
\(W=S_v D_x^2 S_v-(D_x S_v)^2\) nonzero there.
The leading coefficients of \(M\) in (5) are nonzero at this
\(Z_0\). Since \(V\log f\to0\), equation (3) would require
\[
 \lim V\log M=
 \begin{cases}
 \displaystyle\frac{-1+v/(2E)}{-1-v Z_0/2}, & h=1,\\[4pt]
 \displaystyle\frac{2-Z_0+(v Z_0+1)/E}{1-Z_0-vZ_0^2/2}, & h=2
 \end{cases}
 \quad=\quad\frac{a_p}{a_q}
        =\frac{2u+3v}{(2/h)(2u+4v)}.                            \tag{6}
\]
For \(d=1\) both limits are negative. In the second fraction
use \(Z_0\le-7/2\) and \(v/E\le1\).
For \(d=0,h=2\) the denominator is positive and less than
one, and the numerator exceeds two. For \(d=0,h=1\) the
limit is \(v/(v+4)\), whose equality in (6) gives
\(5v^2-10v-8=0\). This has no integer root.

All other possible germs arise from \(T=0\), and have slopes
distinct from that of \(G\) by (5). For \(h=2\) the quadratic
in \(Z_0\) has two distinct roots, giving two simple germs.
On either, \(D_x M=O(y)\), \(D_y M=O(y^2)\). The matrix
\(F\) scaled by \(1,1/y\) on both sides tends to an invertible
matrix by (5). The left side of (4) tends to zero, while the
right tends to two. For \(h=1\) the simple \(T\) germ has
\(Z_0=-2/v\) and the scaled gradient tends to \((v/2,-1)\).
The numerator in (4), after the same scaling of \(F\), tends
to
\[
                   v^2(d+1/4)-v.
\]
This excludes every case except \(v=4,\ u=1\). In that case
(1) and \(T=0\) give
\[
        x=-1-y/2-y^2/4-11y^3/16+O(y^4).
\]
Substitution gives
\[
  (D T)^t\operatorname{adj}
        \big(f D^2 f-(Df)(Df)^t\big) D T
                   =-101y^4/2+O(y^5).
\]
For instance these coefficients can be obtained using
\(f=(S_1(y)-x^5 S_6(y)+x^7 y^2 S_4(y))/((1-x)(1-xy))\)
and the same formula with \(5\) raised to \(6\) for \(f_{5,1}\).
No fourth-order displacement is needed since the displayed
expression vanishes on the whole \(y=0\) edge. This contradicts
(4) on the \(T\) germ.

### Odd inner label

For odd \(v\) a positive \(j\) is possible only when
\(h=2,\ u\) even, so \(N\ge3\) odd. Put \(C=(v+1)/2\).
Then
\[
 \begin{aligned}
 f&=\frac{S_v(x)-y^N S_{v+N}(x)+y^{N+n}x^n S_{N-1}(x)}
                {(1-y)(1-xy)},\qquad S_v(x)=C p_0+O(p_0^2),\\
 T(-1,y)&=-y^{N+2}(1-y^{n-2})/(1-y^2),\qquad
                   T=-p_0+O_{\ge2}.
 \end{aligned}
\]
The \(T\) germ has \(p_0=O(y^{N+2})\). There \(f\sim-y^N\).
Scaling \(F\) on both sides by \(y^N,1\), and applying the
same scaling once to \(D M\), gives the limits
\[
            \begin{pmatrix}-C^2&-CN\\-CN&0\end{pmatrix},
                \qquad \binom{-1}{0}.
\]
Indeed \(D_x f\to-C,\ D_y f/f\to N,\ D_y^2 f/f\to N^2\),
\(D_xD_y f=o(1)\), and on the germ \(DM=DT/f\).
Thus \(G\) is nonzero generically there and (4) again requires
zero to equal two in the limit.

It remains to check the two \(G\) germs. The edge of \(G\)
has order exactly two at the sign. On \(p_0=Z_0 y\), \(Z_0\ne0\),
the coefficient of \(y^3\) in \(xyG\) is
\[
                 -C^2\{C Z_0(Z_0+4)-9[N=3]\}.
\]
This follows from the bordered determinant as in
[the triangle calculation](F4_MIXED_TRIANGLE.md), (4). For
\(N=3\) there are two distinct nonzero slopes. For \(N>3\)
one is \(-4\) and the other is zero. On the latter put
\(p_0=W_0 y^{N-2}\), with \(W_0\ne0\). From the displayed
formula for \(f\),
\[
 F_{xx}\sim-1/p_0^2,\quad F_{xy}=O(y^{4-N}),\quad
 F_{yy}=\left(4-\frac{N^2}{C W_0}\right)y^2+O(y^3).
\]
Indeed in \(\log f\) the first numerator correction to
\(\log S_v\) starts at \(-y^N S_{v+N}/S_v\), of order two on
the arc. The two denominator terms give \(4y^2\) in the last
entry. The squared mixed term after division by \(F_{xx}\)
has order four. Thus the second germ has leading coefficient
\(W_0=N^2/(4C)\). These simple roots after scaling lift by
implicit solution and account for both edge orders.

On each such germ \(p_0\) has order \(s=1\) or \(N-2\).
We have \(f\sim C p_0,\ T\sim-p_0\) and
\(V=D_y+O(y^{s+2})D_x\). For nonzero slopes use
\(F_{xx}\sim-1/p_0^2,\ F_{xy}=O(y)\) from the same expansion.
Both \(V\log f\) and \(V\log T\) tend to zero. In fact the
\(D_y\) terms tend to zero since the leading terms depend only
on \(p_0\), with all higher terms of strictly higher arc order.
The \(D_x\) terms have at most a pole of order \(s\).
Equation (3) would give \(-a_p=0\). This completes \(j=0\).

## 3. The remaining triangle at the end

Since \(j=0\), the retained face of \(A\) has the triangle
of the single fundamental weight at \(p\) scaled by \(l\le4\).
After normalization its coefficients are those of a symmetric
homogeneous polynomial in \(1,y,xy\). Its boundary is fixed by
the edge \((1+y)^l\). Thus with \(K'=1+y+xy\),
\[
 A_0=(K')^l\quad(l\le2),\qquad
 A_0=(K')^{l-3}\big((K')^3+cxy^2\big)\quad(l=3,4).
\]
The possible interior terms follow by listing triples of strictly
positive exponents of sum \(l\). If \(c\ne0\), the cubic factor
has a simple germ in \(x\) at \(x=0,y=-1\), meeting the edge
with order three. This germ must divide one factor of (2).
But the two factors \(G,T/x\) there have edge orders at most
two each. Indeed the edges are \(W S_u(y)(1+y)/y\) and
\(S_u(y)(1+y)\), respectively, with nonvanishing curvature
numerator \(W=S_u D_y^2 S_u-(D_y S_u)^2\) at the sign.
Thus \(c=0\). A positive \(l\) requires \(K'\) itself.

Neither \(G\) nor \(f\) vanishes identically on \(K'=0\), by
(4) in the [triangle note](F4_MIXED_TRIANGLE.md) with the
labels swapped. This uses just the local expansion there and
the stated direct evaluation for \(u=7,\ v=1\), independent
of the sign theorem. Hence \(K'\) must divide \(T\).

For the \(T\) calculation put \(y=-1+Z_0 x\). When \(u\)
is even, equation (1) gives
\[
             T=x^2\big(Z_0+[h=2]-[v=1]\big)+O(x^3).
\]
When \(u\) is odd set \(D_0=(u+1)/2\). Then
\[
 \frac{T}{x^3}=D_0 Z_0(Z_0+[h=2])
         -[v=1]\,(D_0+1)Z_0-[v=2]+[v=1,h=1]+O(x).
\]
Indeed \(T=(P-1)f-(f_{v+h,u}-f)\), and the shifted numerator
terms that can matter start with
\(x^n S_{u+n}-x^{n+h} S_{u+n+h}\) in the difference.
The \(K'\) slope has \(Z_0=1\).

For \(h=2\) these tests eliminate all cases except \(u=v=1\).
There \(f=(1+x)(1+y)(1+xy)\) and \(M=xK'\). The \(T\)
germ along \(K'\) is simple. At \(x=1,\ y=-1/2\) the two
sides of (4) are \(-1/4\) and \(-3/2\). In fact
\[
               F=\begin{pmatrix}-7/4&-2\\-2&-4\end{pmatrix},
                    \qquad DM=\binom{-1/2}{-1}.
\]
This contradicts (4), which is a rational identity on the germ.

For \(h=1\) a zero of either displayed leading polynomial at
\(Z_0=1\) is simple except when \(u=v=1\). Thus apart from
this one case \(K'\) can occur at most once in \(T\). Its
generic gradient in \(M\) is then a nonzero scalar times
\(DK'\). The necessary vanishing of the left side of (4) is
impossible, since along \(y=-1/(1+x)\)
\[
  (D K')^t\operatorname{adj}(F)D K'=
  \begin{cases}
    \big(u(u+2)/4+3+4[v>1]\big)x^2+O(x^3),&u\text{ even},\\
    -1+O(x),&u\text{ odd}.
  \end{cases}
\]
For even \(u\) substitute (5) with interchanged variables
and slope one. For odd \(u\) use
\(F_{yy}\sim-1/x^2,\ F_{xy}=O(x),\ F_{xx}=O(x^2)\)
and \(DK'=(xy,-1)\). This proves the asserted vanishing of
the remaining end degree except at the single weight below.

## 4. The double-layer exception on 12

At \(h=1,\ u=v=1\) one has \(T=x(K')^2\).
Consequently \(0<l\le2\) if anything remains. The simple-layer
test is insufficient here. We use an exact four-variable
calculation for just this weight, with no search over
representations.

Let \(J_0\) be the original log Hessian determinant after
stripping the fourth power of the highest monomial, and
specialize in simple lowering variables to
\[
         x_p=-(1+s w),\qquad x_i=s,\qquad
                    x_q=2,\quad x_r=1/4 .
\]
Differentiation is performed before this substitution.
The leading coefficient after removing \(s^6\) is
\[
 -\frac{27}{512}
   \big(25088w^4+1013504w^3+12848976w^2+58856952w+87415983\big).
                                                                    \tag{7}
\]
One exact recipe for (7) is as follows. For every simple deficit
\(\delta=(b,c,d,e)\) of multiplicity \(m_\delta\) with
\(c\le6\) take \(V=\delta-(5,9,12,6)\), the signed weight.
Add to the matrix modulo \(s^7\)
\[
            m_\delta V V^t (-1)^b 2^{d-2e}
                         \sum_{j=0}^{6-c}\binom bj w^j s^{c+j}.
\]
Take the determinant modulo \(s^7\). The
[checker](tools/check_f4_mixed_upper_alternative.py) uses
Freudenthal recursion in increasing deficit height for these
493 nonzero weight entries. The earlier deficits needed by
each recursion stay within this bound.

The integer quartic in (7) remains degree four and is
irreducible modulo five. Up to sign it is
\(2w^4+w^3-w^2-2w+2\), coprime to \(w^{25}-w\) there.
Thus it is irreducible over the rationals.
On the other hand \(A\) has rational normalized coefficients
and edge \((1+x_p)^l\). The other factor of \(J_0\) is also
polynomial after this normalization. In fact the minimum
exponents of each simple letter are additive, and those of
\(A\) are zero. After substitution the leading polynomial
of \(A\) has degree at most \(l\) in \(w\) since the edge
contributes \((-w)^l s^l\). The corresponding bound on the
other factor is \(4-l\). To see this, before specializing
\(x_p\), the order of \(J_0\) in \(x_i\) is two with
edge order four at \(x_p=-1\), by the first-layer angular
determinant, or by the same moment calculation as (7).
Indeed \(D^2 h_2\) on the centered inactive A2 alphabet at
the specified positive point is positive definite, and
the edge factor is proportional to
\(W S_1(x_p)^2(1+x_p)^2\) with \(W(-1)\ne0\).
After stripping \(x_i^2\) from the other factor its restriction
has order \(4-l\) at that sign. Both degree bounds must be
attained since (7) has degree four. This contradicts rational
irreducibility for either \(l=1\) or \(2\).

This concludes the alternative determinant proof on both
supports. The finite computation in §4 can instead be replaced
by the all-label quartic argument in §5 of the angular proof.
It addresses a genuine failure of the simple-layer assumption
at a double zero. The unbounded steps of §§1–3 are the
differential and Weyl character arguments above.

### Independent verification

Run with assertions enabled from this directory.

~~~sh
python tools/check_f4_mixed_upper_alternative.py
~~~

The checker reconstructs the two grade-two root lists, tests
the formal curvature identities of (6), and evaluates the
exceptional Taylor jet and rational point. It compares the 493
weights used in (7) with a second calculation by exact Weyl
division, retaining all deficits through \(x_i\)-grade six.
The other three bounds \(10,24,12\) are the coefficients of
\(2\lambda\) at those positions, since the longest element
acts by minus one. The two methods agree, and the determinant
coefficients and polynomial gcd check pass exactly. The
finite leading-jet samples in the checker test the threshold
cases of the expansions. Their all-label justification is (1).
