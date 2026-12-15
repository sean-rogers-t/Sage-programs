# Upper string zeros at an end with an active neighbor in F4

## Result

Consider an irreducible character \(\Phi\) of the complex simple
simply connected group F4 with highest weight \(\lambda\ne0\).
Use ordinary Bourbaki labels, and let the support consist of the positive
labels. Write \(D\) for log derivatives on the torus with character
lattice \(P=Q\). The Jacobian of the trace-projection map is, up to a
nonzero constant, \(J=\det D^2\Phi\). This uses the
[Kostant–Michor construction](https://arxiv.org/abs/math/0109066)
and [the explicit torus formula](https://arxiv.org/abs/1701.01538).

**Proposition.** Suppose the support is 12, 34, 124 or 134. At the
active end with active neighbor, the edge polynomial of the complementary
factor in the [mixed vertex argument](F4_MIXED_VERTEX.md)
contains **no** root of \(S_d(x)=1+\cdots+x^d\) except possibly
\(-1\), where \(d\) is the ordinary label of this end. For 12
and 34, [the separate sign analysis](F4_MIXED_UPPER.md#5-the-sign-on-the-two-active-supports)
below further excludes the sign except for two forced copies on 34
when both short labels are odd. The first four sections suffice for
the width argument.

More precisely, this applies to **every** divisor of \(J\) which, up
to a monomial, is regular and restricts to a nonzero polynomial in
\(x\) alone when the other active letters vanish, as detailed below.
No curvature exclusion, generic-coefficient hypothesis, monodromy
theorem or size bound is assumed. The proof is a project deduction.

## 1. How an upper zero moves

Order the nodes starting at the selected end as \(x,y,h,l\), also
using these names for the simple lowering letters. Thus \(x\)
is node 1 on 12 and 124, and node 4 on 34 and 134. The middle
bond has multiplicities
\[
 k=-C_{hy},\qquad m=-C_{yh}=2/k
\]
with coroot rows. We have \(k=2\) in the first orientation and
\(k=1\) in the second. Let \(n=d+1\) and let \(N\ge2\) be the
shifted label at \(y\). Node \(h\) is inactive. Our Levi for the
numerator calculation consists of \(x\) and the inactive nodes.

Center the other active variables perpendicularly to the inactive
nodes, leaving \(x\) unchanged. Use \(y\) again for the centered
neighbor and \(z\) for the centered \(l\) when active. These changes
of monomials are allowed on an angular cover. For 12 and 34 the
inactive A2 torus has coordinates \(X,Y,Z\) with \(XYZ=1\), oriented
so that the first fundamental label is at \(h\). For 124 and 134
the inactive A1 torus has coordinates \(u,u^{-1}\). Write \(h_j\)
for a complete symmetric polynomial in the respective alphabet.
Set
\[
 B=h_k,\qquad U=u+u^{-1}\quad\text{in the A1 case}.
\]
The highest monomial is \(x^{-a}y^{-b}z^{-c}\), omitting \(z\)
as necessary. The heights \(a,b,c\) are the ordinary simple-root
coefficients of \(\lambda\) at the active nodes.

Give \(y,z\) degree one and the angular variables and \(x\) degree
zero. For the normalized character \(f=t^{-\lambda}\Phi\),
\[
 f=S_d(x)\big(1+(1+x)yB+zU\big)+O_{\ge2},                   \tag{1}
\]
where \(zU\) is used only for three active nodes. Take \(\zeta^n=1\)
with \(\zeta\ne1,-1\). Then
\[
 f(\zeta)=\gamma y^s P+O_{\ge s+1},\qquad \gamma\ne0,\qquad
 \begin{array}{c|c|c|c}
 &s&P\text{ on A2}&P\text{ on A1}\\ \hline
 \zeta^N\ne1&N& h_{kN}&h_{kN}\\
 \zeta^N=1&N+m&s_{k(N+m)-1,1}&h_{kN}.
 \end{array}                                                   \tag{2}
\]
Here \(s_{K-1,1}=h_{K-1}h_1-h_K\) is the Schur polynomial for the
partition \((K-1,1)\).

For (1) and (2) group the Weyl numerator by left Levi cosets, keeping
the Levi denominator. The other inverse denominator starts with the
two first terms of (1) after the constant. Indeed roots of first
grade for either charged node form its attachment module. This follows
by bracketing its negative simple root vector with the negative Levi
generators. Jacobi moves every such bracket with the one outside
generator into that span, and the vector is highest for the Levi.
The labels are read off from the corresponding Cartan column.
The first charged reflection has cost at least two. In any Levi
dominant shifted numerator term write \(D_x,D_y\) for its simple
deficits. Its string at \(x\) is \(S_{d+D_y-2D_x}(x)\) up to a
monomial. In the range of costs used in (2) we have \(D_x=0\)
for the chosen coset representatives, as explained next. Thus
the string vanishes at \(x=\zeta\) if \(\zeta^{D_y}=1\).

For detail on the first surviving cosets, apply a reduced word to
\(\lambda+\rho\), from right to left. Every step increases just its
own deficit, by a positive integer since the initial weight is
strictly dominant. At the first use of the \(y\) reflection the
increase is \(N+D_x+mD_h\). Any preceding \(x\) step costs at least
\(n>m\). A second use of \(y\) cannot occur through \(y\)-deficit
\(N+m\). Indeed after the first use with cost \(e\), one of its
neighbors must act before a repeat. That neighbor then increases
the current \(y\)-label by at least \(e+n\) through \(x\), or by
at least \(2e-m\) through \(h\) if \(h\) had acted already (in
that case \(e\ge N+m\)). If \(h\) had not acted the increase
through \(h\) is at least \(2e+m\). In the case \(e=N+m\) any
further positive increase in deficit already overshoots the budget.

Thus in the first row the only relevant coset is \(s_y\), and
in the second it is \(s_y s_h\), where no active \(l\) can occur
at this total degree. When \(l\) is inactive any earlier \(l\)
before \(h\) would increase the \(h\)-deficit above one. Reflections
at \(l\) commuting past \(y\) are absorbed on the left. Likewise
all later Levi reflections are absorbed. The first coset has
inactive highest label \(kN\) at \(h\). The second has label
\(k(N+m)-2=kN\) there and label one at \(l\) if inactive. This
gives (2) after evaluating the simple string at the end. Its
scalar multiplier in the angular torus normalization is a
nonzero scalar multiple of \(S_{d+s}(\zeta)\). In particular the
delayed term is nonzero since \(\zeta^m\ne1\).

## 2. A quadratic necessary condition

Set \(y=\epsilon,\ z=\epsilon v\) with independent \(v\) when
present. Write \(x=\zeta\exp(\epsilon^{s-1}w)\) and
\(\beta=D_x S_d(\zeta)\ne0\). All log derivatives are taken
**before** substitution. In the three transverse directions take
the plane \(V\) orthogonal to the height covector, spanned by
the two angular directions in the A2 case and by
\(D_y-rD_z,D_u\), \(r=b/c>0\), in the A1 case. On this plane let
\(L,M\) be the restrictions of the following log Hessians, evaluated
at \(y=1,z=v\) after differentiation,
\[
 L=D^2\big((1+\zeta)yB+zU\big)|_V,\qquad
 M=D^2(y^s P)|_V.
\]
In particular \(L\) is generically invertible by spanning of
the positive weight moments, allowing rescaling of \(v\).

In the Hessian of \(\Phi\) divided by its highest monomial the
two directions \(D_x,D_y\) give a unit pivot. At \(\epsilon=0\)
its mixed entry is \(-b\beta\), bottom-right entry zero.
The remaining block starts at
\[
             \epsilon^s (\beta w L+\gamma M).                      \tag{3}
\]
In fact the \(V\) directions kill the highest monomial. Terms of
degrees \(2,\ldots,s-1\) vanish at \(x=\zeta\) by (2), so their
contribution starts in order \(s+1\). The couplings of \(V\)
with \(D_x,D_y\) have orders at least \(1,s\) respectively, and
the first diagonal entry of the inverse pivot has order at least
\(s-1\). Thus the Schur correction has order at least \(s+1\).
The same calculation gives the leading determinant also for
\(s=2\). In (3) and below we omit changes by nonzero constants
from the fixed basis.

Here are the two claims about that pencil needed for the proof,
over the Laurent polynomial ring \(R\) in the angular variables
and \(v\) when used.
\[
 \begin{split}
  &\det(wL+M)\text{ is irreducible over }\operatorname{Frac}(R),\\
  &\operatorname{tr}(L^{-1}M)\notin R .                            \tag{4}
 \end{split}
\]
Rescaling by the nonzero constants in (3) does not affect them.

To see why they suffice, strip the highest monomial from each
factor. Normalize \(\epsilon\)-orders individually. The determinant
has generic order two in \(\epsilon\), since the mixed pivot is
invertible near \(\zeta\) and the two directions in \(V\) require
positive degree, with nonzero leading coefficient for nearby
\(x\ne\zeta\) by (3), or by the following order argument.
In the local ring with variable \(\delta=\log(x/\zeta)\),
the \(V\)-block at order one is \(S_d(x)\) times the corresponding
matrix \(L(x)\). Pivot corrections start at order two. Thus after
division by \(\epsilon^2\), the restriction to \(\epsilon=0\)
has exactly a double zero in \(\delta\), with leading coefficient
a nonzero constant times \(\det L\).

Suppose a complementary factor restricts there, up to a unit
monomial, to a polynomial in \(x\) alone with order \(j=1\) or
\(2\) at \(\zeta\). Substitute \(\delta=\epsilon^{s-1}w\).
For the two factors of the normalized determinant the orders
are at most \(j(s-1)\) and \((2-j)(s-1)\), since their old
\(\delta\) terms give the top powers of \(w\) at those orders.
By (3) the sum attains the bound. Thus both orders are exact
and their leading polynomials have degrees \(j,2-j\) in \(w\).
For \(j=1\) this contradicts irreducibility. For \(j=2\) the
whole quadratic, normalized to be monic, would have Laurent
coefficients since the first factor has unit leading coefficient.
Its linear coefficient contradicts the second assertion of (4).
This argument uses no assertion about moving the zero of an
individual branch through a multiple root.

## 3. Two active nodes, an A2 angular torus

Discard the scalar \(1+\zeta\) in \(L\). Then \(L=D^2B\) and
\(M=D^2P\) in the angular variables. Each of \(B,P\) is symmetric
in \(X,Y,Z\), with \(XYZ=1\). At the identity its Hessian is
a positive multiple of the Euclidean metric on the plane of
sum-zero logs, and its third differential is a multiple of
\(\sum x_i^3\) there, by permutation invariance.

The ratios of third to second directional derivative on
\((1,1,-2)\) are
\[
 R(h_K)=-\frac{2K+3}{5},\qquad
 R(s_{K-1,1})=-\frac{2(K^2-9)}{5K}.
\]
Indeed the respective second moments are
\(K(K+1)(K+2)(K+3)/4\) and \(K^2(K-1)(K+1)/2\).
For \(h_K\) sum \((K-j+1)(K-3j)^l\) for \(0\le j\le K\),
\(l=2,3\), and for the second case use \(h_{K-1}h_1-h_K\).
The two ratios at \(B,P\) differ. In the first row of (2)
we have \(kN>k\). In the second row \(K=kN+2\ge5\) for \(k=1\)
and \(K\ge8\) for \(k=2\), since \(N\) is then at least three.

Consequently the discriminant of the monic quadratic has leading
homogeneous part a **nonzero multiple of the Euclidean quadratic
form** on the two log coordinates. Indeed \(L^{-1}M\) starts
as a scalar matrix. Its linear variation in direction \(v\) is
a nonzero multiple of the contraction by \(v\) of the invariant
cubic, viewed as a real symmetric matrix after normalization.
It is traceless since its trace is an invariant linear form.
Its discriminant is nonzero for some real \(v\), and is a
permutation invariant quadratic, giving the assertion. This
quadratic has rank two, so is not a square. A square discriminant
over the rational function field would have a regular square
root in the normal local ring at the identity and therefore a
square initial term. This proves the first part of (4).

For the trace, set \(X=Y=t,\ Z=t^{-2}\) and \(q=t^{-3}\).
Both angular Hessians are diagonal in the basis
\((1,-1,0),(1,1,-2)\). For a homogeneous polynomial of degree
\(K\), remove the common unit \(t^K\) in these two entries.
For \(B=h_1\) they are
\[
                      2,\quad 2+4q,
\]
and for \(B=h_2\) they are
\[
                    8+2q,\quad 12+2q+16q^2 .
\]
For \(k=1\) take \(q=-1/2\), so just the second denominator
vanishes. The second entries for \(P\) there are, respectively,
\[
 \begin{split}
 h_K:\quad&
 \frac{2(K+1)(K+3)}9\left(3K-2+2(-1/2)^K\right),\\
 s_{K-1,1}:\quad&
 \frac{3K^3+19K^2-20K-12-4(2K-1)(2K+3)(-1/2)^K}{9}.
 \end{split}
\]
For example substitute \(q=-1/2\) after applying
\((t_0\partial_{t_0}-3q\partial_q)^2\) to the generating function
\((1-t_0)^{-2}(1-qt_0)^{-1}\), multiplied in the second case
by \((2+q)t_0-1\). The first expression is positive for \(K\ge2\).
The second is positive for \(K\ge5\), even replacing the subtracted
power by one.

For \(k=2\) take \(q=-4\), so just the first denominator vanishes.
For \(P=h_K\) its first entry is
\[
 \sum_{a=1}^K C_a(-4)^{K-a},\qquad C_a=a(a+1)(a+2)/3.
\]
These are sums of \((i-j)^2\) with \(i+j=a\). For \(P=s_{K-1,1}\)
replace \(C_a\) by \(2C_a-2a^2\) for \(a<K\) and \(C_K-2K^2\)
at the end. Indeed a monomial in the Schur polynomial has coefficient
equal to the number of its positive exponents minus one. In both
series the first two terms cancel, then the absolute values strictly
decrease and stay positive. For the first series use \(K\ge4\)
and \(C_{a+1}/C_a=(a+3)/a<4\) at \(a\ge2\). In the second
\(K\ge8\), and the revised coefficient before the last is
\(2a(a^2+2)/3\), whose successive ratios are less than four from
\(a=2\) on. The last coefficient is \(K(K-1)(K-2)/3\), positive
and smaller than the same continuation. Both alternating tails
are therefore nonzero. This gives a genuine trace pole in each
case. A Laurent polynomial cannot have such a pole on the
one-parameter torus, proving the rest of (4).

## 4. Three active nodes, an A1 angular torus

Write a symmetric two-by-two matrix as its three entries in order
\(11,12,22\). Primes denote \(u\partial_u\). Put \(K=kN\).
After rescaling \(w,v\) by nonzero constants the pencil is
\[
 L=L_1+v L_2,\qquad L_1=(B,B',B''),\qquad
 L_2=(r^2U,-rU',U),\qquad M=(s^2P,sP',P'').
\]
Here \(P=h_K\) on \(u,u^{-1}\) in both rows of (2).

We claim \(M,L_1,L_2\) are linearly independent over \(\mathbb C(u)\).
Normalize these columns by \(s^2 u^K,u^k,r^2u\), respectively,
and put \(v(t)=(1,t,t^2)\). Their limits at infinity are
\(v(K/s),v(k),v(-1/r)\). If \(s=N+m\), these are distinct points
of a Vandermonde determinant. If \(s=N\), subtract the second
column from the first and consider the coefficient of \(u^{-2}\).
It is
\[
                      v(k-2/N)-v(k-2).
\]
Together with the other two limits it is independent unless
\(k+1/r=2+2/N\), by testing the quadratic
\((T-k)(T+1/r)\). For \(k=1\), \(r\ge2\) by the inverse Cartan
matrix. For \(k=2\),
\[
                r=\frac{3d_1+6d_2+2d_4}{2d_1+4d_2+2d_4}
                    \in(1,3/2).
\]
Thus \(N=2r\) is impossible as well.

Now the homogeneous determinant on the span of the three matrices
is a nonsingular conic. Dehomogenize at \(M\), so that
\(\det(M+w_1 L_1+w_2 L_2)\) is irreducible. Replacing the
coordinates by \(w_1=w,w_2=wv\) is invertible on \(w\ne0\).
Since \(\det M\ne0\), this proves irreducibility over
\(\mathbb C(u,v)\) as a polynomial in \(w\).
Finally the trace numerator
\(\operatorname{tr}(\operatorname{adj}(L_1+vL_2)M)\)
has degree at most one in \(v\), and is nonzero by positivity
at \(u=1,v>0\). The denominator \(\det(L_1+vL_2)\) has degree
two and nonzero constant term by the same positivity of both
individual matrices at \(u=1\). A nonzero Laurent quotient in
\(v\) is therefore impossible. This finishes (4) and the proof.

## Scope

At either two-active end (1 on 12, 4 on 34) this leaves only the
sign as a possible edge root once curvature is excluded. Its
multiplicity is at most two plus twice the oddness indicator of
\(d\), since the only relevant factors are \(S_d(x)^2(1+x)^2\).
At the corresponding ends of 124 and 134 it leaves at most twice
the oddness indicator of \(d\) copies of the sign, since the \(z\)-only contribution to \(\det L\)
does not vanish there. For the other edges see [the face tests](F4_MIXED_EDGES.md)
and [the exact A2 analysis](F4_MIXED_TRIANGLE.md). This calculation excludes complementary factors,
and requires the separate geometric argument to infer permutations
of the inverse points.


## Reproducible checks

Run the [independent finite and symbolic controls](tools/check_f4_mixed_upper.py)
with Python and SymPy and assertions enabled.

~~~sh
python tools/check_f4_mixed_upper.py
~~~

Both orientations and both supports per orientation passed. The
program reconstructs all 1,152 Weyl elements as matrices. On the
Levi dominant representatives it takes the deficits as **linear
forms** in the independent shifted labels. The bounds through the
first delayed layer hold for the whole unbounded box by checking
nonnegative coefficients of the increments over the minimum
labels. This confirms the short coset argument of §1. The angular
moment and pole identities of §3 are checked as rational generating
function identities. The program also checks the exceptional
coefficient condition of §4 by a direct three-column determinant.
The nonsquare, trace and divisibility arguments in prose are
independent obligations.



## 5. The sign on the two-active supports

**Further result, independent of the width bound.** On 12 and 34
use \(k=2\) and \(k=1\), respectively, as in §1. For a divisor with
the stated restriction at the end, the multiplicity at \(x=-1\)
is zero, except on 34 with \(d\) odd and \(N\) even, where it is
at most two. Those two copies in the complementary product really
occur by the [binomial formula](WALL_F4_BINOMIAL_EXACT.md) and the
fact that the distinguished component has nonmonomial angular
initial. Thus after removing the forced factors and excluding
curvature, the residual label at this end vanishes. This does
not yet say what the label at the other active node is.

### Setup

Work on the A2 angular torus throughout. Write \(H_F=D^2F\) for
its two-dimensional log Hessian, \(g_F=DF\), \(B=h_k\), and set
\[
  C_0=\begin{cases}
  h_2 & k=1,\\
  h_4-s_{31} & k=2,
  \end{cases}
  \qquad s_{31}=h_3h_1-h_4.
\]
In the inverse denominator relative to the Levi of §1, the first
two \(y\)-coefficients are \((1+x)B\) and \(D_2(x)\), with
\(D_2(-1)=C_0\). Indeed the grade-two roots give \(x h_2^*\)
for \(k=2\), and \(S_2(x)\bigwedge^2 h_1\) for \(k=1\), by
the root lists in the [end-ray proof](WALL_FOLD_F4_END.md), §2.
Here star denotes the inverse alphabet. Add
\(S_2(x)\operatorname{Sym}^2 B+x\bigwedge^2 B\) and use
\(\operatorname{Sym}^2 h_2=h_4+h_2^*\) and
\(\bigwedge^2 h_2=s_{31}\). Thus
\[
 f=S_d(x)(1+(1+x)yB+y^2 D_2(x))
       -[N=2]y^2 S_{d+2}(x)h_{2k}+O(y^3).                        \tag{5}
\]

We use \(\delta=\log(-x)\) near zero and the two-by-two pivot
\(D_x,D_y\) of §2. Its determinant at \(y=0\), after stripping
the highest monomial per entry, is \(b^2 W\) where
\(W=S_dD_x^2S_d-(D_x S_d)^2\), a unit at \(-1\).
The angular block before pivot elimination is \(D^2 f\).
The mixed columns are the gradients of \((D_x-a)f,(D_y-b)f\).
At \(y=0\) the determinant after stripping \(y^2\) therefore
has a root of order two or four at \(\delta=0\), according as
\(d\) is even or odd, by (5).

We recall a useful rule for reading a scaled determinant.
Suppose the specialization of a proposed divisor at \(y=0\)
has order \(j\) in \(\delta\), and its coefficient of
\(\delta^j\) is a Laurent unit in the angular variables.
With \(\delta=y^e w\) the first polynomial in \(w\) after removing
the common power of \(y\) has degree at most \(j\). If it has
degree \(j\), it has Laurent unit leading term from that
coefficient. When the scaled determinant has full degree in \(w\)
(the original order in \(\delta\)), both divisors attain their
degree bounds. These statements follow by expanding in \(y,\delta\)
with nonnegative exponents after stripping transverse monomials.
No choice of analytic roots of a multiple zero is needed.

### Even d

Take \(\delta=y w\). After eliminating the pivot the angular
matrix starts in order two with
\[
   -w H_B + H_C-c g_B g_B^t,\qquad
   C=C_0-[N=2]h_{2k},\quad c=\frac4{d(d+2)}.                    \tag{6}
\]
Here \(S_d(-1)=1\). The only mixed coupling of order one is
\(-y g_B\) with the \(x\) direction, and the inverse pivot has
first diagonal entry \(1/(D_x^2\log S_d)(-1)=c\).

If \(C\ne0\), the argument of §3 gives an irreducible quadratic
with non-Laurent trace. Indeed the rank-one correction starts in
degree two in angular logs at the identity and changes neither
the constant nor linear part used in the discriminant argument.
The third-to-second ratios of \(h_1,h_2,h_4,s_{31},h_4-s_{31}\)
are respectively
\[
              -1,\quad-7/5,\quad-11/5,\quad-7/10,\quad-21/5.
\]
At \(k=1,\ q=-1/2\) the numerator of the second entry in (6),
omitting \(-wH_B\) and a unit, is \(15-9c\ne0\). At \(k=2,\ q=-4\)
the first entry is unaffected by \(g_Bg_B^t\), which vanishes
in that direction. Its value after removing a unit is 40 for
\(N>2\) and 80 for \(N=2\). Thus no end root is possible here.

#### The zero leading displacement at k=1, N=2

Here \(C=0\). The roots at the first scale are zero and
\(-c g_B^t H_B^{-1}g_B\). The latter has a pole at \(q=-1/2\),
by the same derivative calculation. A proposed divisor containing
the zero at the end must therefore have \(j=1\), selecting the
zero leading displacement. Its simple root lifts to a power series
in \(y\) for \(\delta\) with Laurent coefficients, starting in
order at least two.

At \(x=-1\) we have
\[
                  f=1+y^4 h_2^*+O(y^5).                          \tag{7}
\]
Here is the grade calculation. The denominator roots of grades
1 through 4, collected by angular weights, give the following
inverse denominator through grade four. Each product below is
over \(T=X,Y,Z\).
\[
 \prod_T(1-y^2 T^2)^{-1}
 \prod_T(1-y^2 T^{-1})^{-1}(1-y^4 T^{-2})^{-1}
 \prod_T(1-y^4 T)^{-1}.
\]
In the products indexed by \(T\), both factors in the middle
product are included for each \(T\). At grade one the two signs
occur for every vector weight. At grade two the signs are \(+,-,+\)
for each dual vector weight. At grade three they cancel through
the required order. At grade four only the vector character occurs.
Thus the degree-two coefficient is \(h_2\) and the degree-four
coefficient is \(h_4+2h_2^*\). The Levi numerator is
\(1-y^2h_2+y^4s_{31}\) to this order, by the argument of §1 with
\(n\ge3,N=2,m=2\) and \(S_{d+2}(-1)=S_{d+4}(-1)=1\).
Now \(h_2^2=h_4+s_{31}+h_2^*\), proving (7).

Use the angular vector \(V=(Y-Z,Z-X,X-Y)\) on the sum-zero
log plane. It annihilates \(g_B\). In each Hessian contraction
hold its coefficients fixed. For \(\delta=O(y^2)\), the leading
rank-one matrix in (6) remains \(-c y^2 g_Bg_B^t\), and all
other entries start in order three. In degree three the \(V,V\)
entry comes solely from \(-y\delta H_B\), by (7) and vanishing
of the leading mixed entry on \(V\). Thus \(\delta=O(y^3)\) since
\(H_B(V,V)\) is generically nonzero. At this improved order
the angular block before pivot elimination starts at degree four.
The mixed \(x\) column is \(-y g_B+O(y^2)\), so a potential
correction to order four must still be considered. In fact its
order-two coefficient vanishes. To see this, in the degree-two
term of (5) at \(k=1\), \(D_2(x)=S_2(x)h_2+(1+x)^2 h_1^*\).
Both \(S_d S_2\) and \(S_{d+2}\) have value one at \(-1\)
and log derivative \((d+2)/2\), by reciprocity. Thus the mixed
\(x\) column is \(-y g_B+O(y^3)\), and the mixed \(y\) column
has order at least four. As a result, both on eliminating the
original pivot and on eliminating the rank-one part, the
correction to the \(V,V\) entry is of order at least six.
Writing \(\delta=y^3 w+\cdots\), we obtain
\[
                        w=H_{h_2^*}(V,V)/H_B(V,V).
\]
Let \(e_i\) be the elementary symmetric functions of the three
letters, with \(e_3=1\). Direct contraction gives
\(H_B(V,V)=e_1e_2-9\) and the numerator at \(e_2=9/e_1\) is
\[
              -8(e_1^3-27)(e_1^3-54)/e_1^3.
\]
Indeed \(h_2^*=e_2^2-e_1\) and the squared first derivative of
\(e_2\) on \(V\) is the cubic discriminant. Take for example
\(e_1=1,e_2=9\) and the three roots of
\(T^3-e_1 T^2+e_2 T-1\) as the letters. The denominator vanishes,
the numerator does not, and all letters are units. This contradicts
Laurent regularity of \(w\).

### Odd d and the two scales

Write \(\rho=2/n\). At \(x=-1\), if \(N\) is odd the first
surviving term in (2) now has \(s=N,\ P=h_{kN},\ \gamma=-1\).
If \(N\) is even and \(k=2\), it has
\(s=N+1,\ P=s_{2N+1,1},\ \gamma=1\).
Indeed the coset argument uses only \(n>m\) for the delayed
term, which holds in that case even for \(d=1\). In the
remaining case \(N\) even and \(k=1\), \(f(-1)\) vanishes
identically. The integer \(y\)-deficit is then always even
on the Levi cosets, since the shifted label \(N\) is even,
\(n\) is even, and the \(h\) contribution to that label is
twice an integer. Thus \(n+D_y-2D_x\) is even on every
Levi dominant representative, including those outside the low-cost
range. We denote this case by \(s=\infty\), omitting the \(P\)-term.

In the angular Schur complement the terms needed, after
multiplication by \(\rho\), are
\[
 y\delta^2 H_B-y^2\delta H_C+\rho\gamma y^s H_P,\qquad
              C=C_0-[N=2]\,(1+\rho)h_{2k}.                        \tag{8}
\]
To verify the orders, the uncorrected angular block follows
from (5) and (2) with
\(S_d=-\delta/\rho+O(\delta^2)\), \(1+x=-\delta+O(\delta^2)\).
The omissions have orders
\(O(y\delta^3+y^2\delta^2+y^3\delta+y^{s+1})\).
In the last term and hereafter ignore \(y^s\) if \(s=\infty\).
The couplings to \(x,y\) are respectively
\(O(y\delta+y^2)\) and \(O(y\delta^2+y^2\delta+y^s)\).
In the inverse pivot the first diagonal entry has order
\(O(\delta+y^s)\). Therefore corrections are of higher order
both at \(\delta=y w\), with (8) starting in degree three,
and for finite \(s\ge5\) at \(\delta=y^{s-2}w\), with (8)
starting in degree \(s\).

Suppose first \(s>3\), allowing infinity. At scale one the
quartic is proportional to
\[
                    w^2\det(w H_B-H_C).
\]
Its quadratic is irreducible with non-Laurent monic linear
coefficient, by the same test as (6) without the rank-one
term. For \(k=1\) here \(C\) is either \(h_2\) or \(-\rho h_2\),
and for \(k=2\) it is \(h_4-s_{31}\). Thus a complementary
divisor can select only zero roots, with multiplicity \(j\le2\).
If \(s=\infty\) this proves the claimed bound.

For finite \(s\ge5\), take the first polynomials at scale one,
whose degree bounds are attained. If the proposed factor selects
\(w^j\), the other factor has lowest power \(w^{2-j}\). Changing
to scale \(s-2\) therefore gives degree bounds \(j,2-j\) for
the two leading polynomials in the new \(w\). Explicitly the
terms of those powers persist with the same coefficients, and
any term of higher power must lie strictly higher after the
weight increase. By (8) the total degree at the second scale
is two, so both leading coefficients are retained, in particular
the Laurent unit for the proposed divisor. Now the pencil is
\[
                      -w H_C+\rho\gamma H_P .
\]
It again has nonsquare discriminant by the cubic comparison.
For \(k=1\), \(C=h_2,\ P=h_N\) with \(N\ge5\).
For \(k=2\) the ratio at \(C\) is \(-21/5\).
Equality at \(h_{2N}\) would require \(2N=9\), and at the
delayed Schur polynomial would require \(2K^2-21K-18=0\)
for \(K=2N+2\), impossible. For the trace at \(k=1\), use the
\(q=-4\) argument of §3. At \(k=2\) the two entries of \(H_C\)
on the repeated-letter line, up to a unit, are
\(32-2q,\ 32-2q-4q^2+64q^4\).
Take \(q=16\). Only the first vanishes, and the first entry
of \(H_P\) is positive after the same monomial normalization,
by the positive weight moments at positive letters. This proves
the pole condition and excludes the remaining zero roots.

### The single-scale quartic when s=3

Here (8) at \(\delta=y w\) gives
\[
         Q(w)=\det(w^2 H_B-w H_C+\rho\gamma H_P).                 \tag{9}
\]
There are three cases, in the order used below.

| Case | \(k,N\) | \(C\) | \(\gamma P\) | Scalar at the angular identity |
|---|---|---|---|---|
| I | 1,3 | \(h_2\) | \(-h_3\) | \(w^2-5w-15\rho\) |
| II | 2,3 | \(h_4-s_{31}\) | \(-h_6\) | \(w^2-3w-126\rho/5\) |
| III | 2,2 | \(-s_{31}-\rho h_4\) | \(s_{51}\) | \(w^2+(4+7\rho)w+21\rho\) |

The matrix in (9) is the displayed scalar times \(H_B\) at
the identity, by the second moments of §3. The scalar has two
distinct nonzero roots in each case. For III the discriminant is
\(16-28\rho+49\rho^2>0\). At each root the quadratic tangent
cone of (9) in the change of \(w\) and the two angular logs has
rank three. Indeed the \(w\)-variation is a nonzero scalar
matrix and the log variation is a traceless symmetric matrix
given by the invariant cubic, using a fixed orthonormal basis
and constant normalization. The latter variation is nonzero:
by §3, for its vanishing at a scalar root the necessary \(w\)
values in cases I, II, III are respectively
\[
                   5/2,\quad -9/4,\quad -11+7\rho.
\]
The first cannot be a root. The second would give
\(\rho=15/32\), impossible for \(\rho=2/n\) with integer \(n\).
The third would require \(14\rho^2-26\rho+11=0\), impossible
over the rationals. Thus in the tangent cone a nonzero square
in the \(w\) direction adds to a nondegenerate quadratic in
the angular plane, as in §3. A factorization with both factors
vanishing there would factor this rank-three quadratic. Hence
each double root at the identity must be taken in full or
left in full.

To connect these two pairs, specialize \(X=Y=t, Z=t^{-2}\)
and \(q=t^{-3}\), absorbing \(t^k\) in \(w\). Since the degrees
of \(B,C,P\) are \(k,2k,3k\), the first diagonal entry in the
basis of §3 is now a quadratic in the rescaled variable with
coefficients in \(\mathbb C[q]\). It is irreducible over
\(\mathbb C(t)\). To prove this, its discriminant divided by
four, calculated by the first-entry sums of §3, is as follows.
Write \(R=\rho\) temporarily.

* I gives \((1+4R)q^2+(8+16R)q+16+40R\), with nonzero
  discriminant in \(q\).
* II gives
  \[
        4R(q^6+8q^5+26q^4+60q^3+115q^2+196q+224)+(q-16)^2.
  \]
  After dividing by \(4R\), any polynomial square root up to
  sign would be \(q^3+4q^2+5q+10\). Its square has coefficient
  105 at \(q^2\) instead of \(115+1/(4R)\).
* III gives
  \[
  \begin{aligned}
   &(1-R)^2(q^6+8q^5)+(36R^2-34R+38)q^4\\
   &\quad +(120R^2-56R+96)q^3+(260R^2-152R+153)q^2\\
   &\quad +(400R^2-280R+88)q+(20R-4)^2 .
  \end{aligned}
  \]
  If \(R\ne1\), matching the four highest coefficients gives
  the candidate square root
  \[
       (1-R)(q^3+4q^2)+(10R^2-R+11)q/(1-R)+4-20R.
  \]
  The difference at \(q^2\) is
  \(-20R(7R^2+4R+9)/(R-1)^2\ne0\).
  At \(R=1\) the quartic \(40q^4+160q^3+261q^2+208q+256\)
  is nonsquare. In a candidate square \((a q^2+b q+c)^2\)
  one would need \(b=2a,\ ac=52\), contrary to
  \(a^2c^2=40\cdot256\).

Thus the discriminant is nonsquare in \(\mathbb C(q)\) by
unique factorization. It stays nonsquare in the cubic extension
\(\mathbb C(t)\). This proves the asserted irreducibility.

A proposed divisor with a positive end multiplicity gives a
polynomial in \(w\) dividing (9), with Laurent unit leading
coefficient. The complementary polynomial also keeps its degree
at the identity because \(H_B\) is invertible there. The first
diagonal entry on the repeated-letter line divides one of the
two specialized factors by irreducibility. The divisibility
persists at \(t=1\) since its leading term is a unit near 1.
Thus one factor contains both distinct scalar roots at the
identity. By the rank-three tangent cones it contains both
twice and must have degree four. Hence the proposed divisor
must take the whole quartic. But the monic coefficient at
degree three is \(-\operatorname{tr}(H_B^{-1}H_C)\).
In I it has a pole at \(q=-1/2\), in II and III at \(q=-4\)
where the first numerator entries are respectively \(40\)
and \(80+40\rho\). This last contradiction proves the sign result.

### Independent checks for the sign result

Run from this directory with assertions enabled.

~~~sh
python tools/check_f4_mixed_upper_sign.py
python tools/check_f4_mixed_upper_freudenthal.py
~~~

The [root and moment check](tools/check_f4_mixed_upper_sign.py)
reconstructs the graded inverse denominator from the 24 roots and
checks the active cosets, the angular weight multiplicity sums,
the special root condition at the identity, all three discriminant
obstructions, and the zero-leading-displacement pole calculation.
The [Freudenthal check](tools/check_f4_mixed_upper_freudenthal.py)
uses an independent character construction. It takes full four-by-four
Hessians by their weight moments, differentiates before setting
\(x=-(1+w y^e)\) at the indicated scales, and compares the initial
determinant coefficients at prime 1009. This parameter change has
the same leading log displacement. It runs 14 input weights covering
the distinctions above, including both scales for the zero leading
root and the later odd scales. It uses integer weight multiplicities
through the largest needed neighbor grade, which uses only earlier
deficits by the Freudenthal recurrence. Both checks passed. These
finite inputs check the signs and order calculations. The unbounded
label conclusions use the arguments in this section.


## 6. The separated supports 13 and 24

**Further theorem, independent of the width bound.** On 13 and
24 the full Laurent Jacobian \(J\) is irreducible, up to units.
We give both edges since the upper edge calculation alone would
leave the other label open. The input is the distinguished component
\(K\) of [the vertex proof](F4_MIXED_VERTEX.md), including its
edge divisibilities. The deductions here concern \(A=J/K\).
The degree of an edge of its normalized polynomial equals the
corresponding dominant label. The inactive labels are zero.

Order the chain starting at the active end as \(x,y,z,t\),
also denoting the simple lowering letters this way. The ordinary
labels are \((d,0,v,0)\) with \(d,v\ge1\). Set
\[
       k=-C_{zy},\qquad h=-C_{yz}=2/k,\qquad N=v+1 .
\]
Thus \(k=2\) on 13 and \(k=1\) on 24. Write \(a_j\) for the
simple heights of \(\lambda\) in these coordinates, so that
\[
     a_z=2a_t,\qquad 3a_t=k a_y+v,\qquad a=a_t>0 .
\]
Use the restriction and curvature tests (6) and (7) in
[the mixed edge argument](F4_MIXED_EDGES.md), §3. The proof of
these tests uses only that the retained two-dimensional face
has nonzero bordered determinant and that both omitted heights
are positive. In particular the divisibility test is valid even
when just one of the two first layers is nonzero. Changing the
second retained letter by multiplication by the first is a
unimodular substitution, harmless at any nonzero first letter.
In the calculations below \(h_j\) denotes a complete symmetric
function in the specified three letters and \(S_j(r)=h_j(1,r,0)\).

### The inner active edge

Retain \(z,w=zt\). The face character is
\(f=h_v(1,z,w)\), and the \(x,y\) coefficients are
\[
       f,\qquad L=f h_k-h_{v+k},
\]
respectively, on the same alphabet. The first formula uses the
disjoint active node. The second is the first attachment layer
at the inactive \(y\), with its numerator correction from \(s_y\).
In particular \(L(z,0)=(S_v-1)S_{k-1}\). The restricted complement
divides both \(G f\) and \(G L\), where we can take
\[
 G=f^3\det D^2\log f\,/w,\qquad G(z,0)=W S_{v-1},
 \qquad W=S_v D_z^2 S_v-(D_z S_v)^2 .
\]
Nonzero powers of \(z\) are units here. The vertex table allows
the nontrivial roots of \(z^v=1\) and, when \(k=2\) and \(v\)
odd, an extra \(-1\).

In the extra case \(f\) has a simple zero while \(G\ne0\)
at the edge point. The root would require the common germ of
\(f\) and \(h_{v+2}\). At \(z=-1,w=0\) their log-\(z\)
displacements per unit \(w\) are \(2/(v+1)\) and
\(2/(v+3)\), respectively, by differentiating their strings.
There is no common germ.

At a nontrivial \(\zeta^v=1\), \(f=1\) and \(G\) has a simple
zero at \((\zeta,0)\). Thus the root would force the simple
\(G\) germ into the face of \(A\). Put \(u=\log(z/\zeta)\) and
\[
 \beta=D_z S_{v-1}(\zeta)=\frac{-v}{1-\zeta},\quad
 H=(D_z^2\log S_v)(\zeta)=\frac{-v(v+2)\zeta}{(1-\zeta)^2},
 \quad R=S_{v-2}(\zeta)=-1/\zeta .
\]
Since \(f=S_v+w S_{v-1}+w^2 S_{v-2}+\cdots\), the first
variation of \(G\) is
\(H(\beta u+4Rw)-\beta^2 w\). On its germ the displacement
and a null vector of \(D^2\log f\) therefore satisfy
\[
 u=c w+O(w^2),\quad c=(\beta^2/H-4R)/\beta,\qquad
 V=D_w+(\tau w+O(w^2))D_z,\quad \tau=-\beta/H .                 \tag{10}
\]
Here \(V\) is a log Hessian null vector, not differentiation
along the germ. At nearby points with \(w\ne0\) and \(L\ne0\)
the curvature test requires
\[
                         \lim_{w\to0} V\log L=a_t/a_y .          \tag{11}
\]
Indeed \(V\log f\to0\), the \(x\)-layer ratio is one, and
the height in the \(w\) direction is \(a_t\).

If \(M=S_{k-1}(\zeta)\ne0\), the linear part of \(L\) is
\(\zeta\beta M u\) with zero coefficient at \(w\). Since
\(c\ne0\), \(L\) is a unit at the general point of this germ.
The limit in (11) is
\(\tau/c=v/(3v+8)<1/3\), while \(a_t/a_y>k/3\).
If \(M=0\), then \(k=2,\zeta=-1,\ v\) even. In this case
\[
 L=-\tfrac v2 u^2+w^2+O_{\ge3}(u,w),\qquad
 c=\frac{2(3v+8)}{v(v+2)},\quad \tau=\frac2{v+2}.
\]
Indeed the pure edge term is \((S_v-1)(1+z)\), the coefficient
of \(w\) is \(S_{v-1}(1+z)^2\), and that of \(w^2\) equals
one at \(-1\). The coefficient of \(w^2\) on the germ is
\[
          1-v c^2/2=\frac{P(v)}{v(v+2)^2},\qquad
             P(v)=v^3-14v^2-92v-128 .
\]
It is nonzero, since \(P\) has a unique positive root, between
18 and 20. Thus (11) applies here too, with left side
\[
       \frac{2-vc\tau}{1-vc^2/2}
           =\frac{2v(v^2-2v-12)}{P(v)} .
\]
Subtracting \(2/3\) or \(1\) gives fractions with strictly positive
numerators over \(P(v)\), so this value is outside \([2/3,1]\).
But \(a_t/a_y=(2d+3v)/(3d+4v)\) lies inside that interval.
The inner edge therefore has degree zero in both orientations.

### The end edge

Here the vertex table permits only roots of \(S_d(x)\).
Retain \(x,y\) and take \(Y=z,\ Z=zt\) as transverse letters.
Reflection at the inactive \(t\) swaps them. Both the normalized
character and \(A\) are polynomial in \(Y,Z\), since a term
with negative exponent after substitution would give one with
negative \(t\)-exponent by this reflection. The two heights
are \(a,a\). Write \(F_{i,j}(x,y)\) for the normalized A2
character of labels \(i,j\) in the retained order. Then
\[
  f_0=F_{d,0}=h_d(1,x,xy),\qquad
  [Y]f=[Z]f=f_0 h_h(1,y,xy)
\]
for the full normalized character \(f\). At a nontrivial
\(\zeta^{d+1}=1\), \(y=0\), the attachment polynomial is
one and the bordered determinant after removing \(y\) is
nonzero since \(W(\zeta)\ne0\) and
\([y]f_0=x S_{d-1}(x)=-1\) at \(\zeta\). Thus any allowed
edge root would force **exactly the simple germ** \(f_0=0\)
in the retained face. We test its analytic continuation
following the moving-face method of
[the middle proof](WALL_F4_MIDDLE.md), §3. There is an extra
numerator term in one orientation.

Use the analytic inverse
\[
   \log(x/\zeta)=X(b,y,Y,Z),\qquad b=f,\qquad B=D_x f,
   \qquad X_0=X|_{b=0},\ B_0=B|_{b=0}.
\]
Let \(X_*=X_0|_{Y=Z=0}\), \(B_*=B_0|_{Y=Z=0}\),
\(x_*=\zeta\exp X_*\). We have
\(S_d(x_*)=y+O(y^2)\), so \(X_*\) has nonzero linear term.
Put \(H_j=\sum_{i=0}^j Y^i Z^{j-i}\). The expansion at fixed
small general \(y\) is
\[
 \begin{aligned}
 X_0 &= X_*+C H_N-C'YZ H_{N-1}-C''H_{N+1}+O_{\ge N+2},\\
 C&=F_{d,hN}/B_*,\qquad C'=F_{d,h(N+1)}/B_*,\\
 C''&=[k=1]\,y F_{d+1,h(N+1)-2}/B_* .
 \end{aligned}                                                    \tag{12}
\]
All \(F\)'s on the right are evaluated at \(x_*,y\).
To obtain this, group the Weyl numerator by the Levi on
\(x,y,t\), dividing by its denominator. Beyond the identity
the representatives through \(z\)-cost \(N+1\) are
\(s_z,\ s_zs_t,\ [k=1]\,s_zs_y\), with the last entry present
only for the stated condition. Their signs are \(-,+,+\).
The first \(z\) reflection costs \(N\) plus the prior \(t\)
deficit and \(k\) times the prior \(y\) deficit. Prior \(x\)
steps commute through \(z\) unless they precede \(y\), when
they would raise its deficit above one. With first cost \(N\)
a repeat through \(y\) adds at least \(N+k\), and a repeat
through \(t\) at additional cost one is the braid already
absorbed by the left Levi. This gives precisely the listed
representatives. Their \(t\) strings give the displayed
homogeneous polynomials, including \(YZ\) for prior \(t\)
deficit one. A prior \(y\) step raises the \(x\) label by one
and reduces the new \(y\) label by two. The other inverse
denominator is a unit. This proves (12) since \(2N>N+1\).

For every \(j>0\), the first \(y\) coefficient of \(F_{d,j}\)
is \(S_d(1+x)\) with \(S_d=S_d(x)\), by the first active layer.
Thus \(F_{d,j}(x_*,y)=y+O(y^2)\), whereas
\(F_{d+1,j}(x_*,y)\to S_{d+1}(\zeta)=1\).
In particular \(C\ne0\) generically and
\[
        C'/C\longrightarrow1,\qquad C''/C\longrightarrow[k=1].
\]
Write
\[
 \log B_0=\mathrm{const}(y)+L(Y+Z)+g_2(Y^2+Z^2)+g_{11}YZ+\cdots .
\]
Here \(L\to1\) as \(y\to0\), and for \(N\ge3\) also \(g_2\to1/2\).
Indeed the coefficients used come only from the remaining inverse
denominator, which restricts to
\(1/((1-Y)(1-Z))\) at \(y=0\) by the \(z,t\) root list.

### The necessary analytic identity

For completeness we give the pole calculation with the extra
term of (12). Primes are log derivatives in \(y,Y,Z\) at fixed
\(b\). In the frame \(D_x\) followed by \(D_j+X'_jD_x\)
the full Hessian after removing the highest monomial has mixed
column and tangential block
\[
  M=B g-(B-a_x b)\nu,\quad g=(\log B)',\quad
  \nu=(a_y,a,a)+a_x X',\qquad -B X''+b\nu\nu^t .
\]
These follow by differentiating \(f=b\) along the tangent vectors
and evaluating the Hessian on them pointwise. On the proposed
analytic continuation \(b\) has order at least one in \(Y,Z\).
Test against \(U\) supported on the last two directions and
annihilated by \(M\). Normalize by \(B-a_x b\), a unit, so that
on scaling \(Y,Z\) by \(\epsilon\),
\[
 U=(a-\epsilon L Z,\,-a+\epsilon L Y)+O(\epsilon^2).
\]
In particular \(\nu(U)=B g(U)/(B-a_x b)=O(\epsilon)\).
Use the normal, \(y\) and one last direction as pivot. This
pivot is invertible at \(b=Y=Z=0\) because the last direction
pairs with the normal by \(-B_*a\), and the \(y\) diagonal
is \(-B_* D_y^2 X_*\ne0\) at general small \(y\). Couplings
of \(U\) into the pivot are \(O(\epsilon^N+b\epsilon)\)
by (12). Using \(X=X_0+b/B_0+O(b^2)\), the first-derivative
squares from differentiating \(1/B_0\) cancel against
\(b\nu(U)^2\). Thus the necessary determinant equation is
\[
 0=-B X_0''(U,U)+b(\log B_0)''(U,U)
          +O\left(b^2\epsilon+(\epsilon^N+b\epsilon)^2\right).
\]
Every second derivative tested against \(U,U\) contributes
at least one transverse power, giving the stated \(b^2\) error.
It follows that \(b\) starts at order at least \(N-1\), by
the nonzero linear denominator \(a^2 L(Y+Z)\). In degree \(N\)
the first coefficient of \(b/B\) must equal
\[
          R_0=C(D_Y-D_Z)^2 H_N\,/\big(L(Y+Z)\big).
\]
Even \(N\) is impossible since the numerator at \((1,-1)\)
is \(C N(N+2)\ne0\). For odd \(N\ge3\) one can compare
degree \(N+1\) too. At \((1,-1)\) the continued \(R_0\)
equals \(C(N+1)((N+1)^2-3)/(2L)\), by summing alternating
cubes. The next numerator and denominator at that point are
\[
    2aLCN(N+1)+a^2 C'(N^2-1)-a^2 C''(N+1)(N+3),
           \qquad 8a^2g_2+4aL^2 .
\]
These are the contractions with the displayed \(U\), holding
its coefficients fixed. In particular the extra term uses
the same even-index evaluation with \(N+1\). The numerator
must equal \(R_0\) times the denominator, or
\[
 \frac{C'-(N+3) C''/(N-1)}{CL}
     =\frac{4g_2}{L^2}\frac{(N+1)^2-3}{N-1}+\frac{2(N+2)}a .      \tag{13}
\]
Only now let \(y\to0\). The left side tends to
\(1-[k=1]\,(N+3)/(N-1)\le1\). The right side tends to a
number strictly greater than one. This contradiction eliminates
the end root, including the sign. Every label of the complement
is now zero, proving the further theorem.


### Independent checks on the separated supports

Run the [separated support check](tools/check_f4_mixed_upper_separated.py)
with assertions enabled.

~~~sh
python tools/check_f4_mixed_upper_separated.py
~~~

The program verifies the shifted cosets as affine functions of
the two independent labels over the whole parameter range,
reconstructs both attachment lists, tests the lower-edge
bordered Taylor expansion by direct differentiation, and
checks the alternating sums in (13) by rational generating
functions. To check the passage from the analytic equation
to an actual Jacobian it also computes full four-by-four
Hessian determinants from [integer Freudenthal
multiplicities](tools/check_f4_mixed_upper_freudenthal.py)
through the necessary orders, independently of the Weyl
expansions and pivot. The test sets \(d=1,\ y=2,\ x_*=-1/3\),
and takes \(Y=\epsilon,\ Z=-\epsilon\) with
\(x=x_*(1+R_0\epsilon^{N-1})\) at odd \(N\), \(x=x_*\)
at even \(N\). Both orientations matched exactly over the
rationals for \(N=2,3,5\). These inputs check the pivot and
the extra numerator term. They are separate from the
argument for unbounded labels.
