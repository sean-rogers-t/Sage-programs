# No residual quadratic with zero middle weight

**Theorem (project deduction).** In the remaining noncollinear
case of the [quadratic radial calculation](A_STRICT_RADIAL_CUBIC.md),
one has \(A_1>0\). This concerns the weight of slots of
endpoint exponent one, not an individual Taylor coefficient.
The proof works on the whole moving angular family. Its
dimension argument would not exclude special isolated
configurations with a nongeneral initial normal.

We use the [endpoint moments and overlap](A_STRICT_CONTACT_RADIAL_OVERLAP.md),
the [real endpoint review](A_STRICT_PARITY_RADIAL.md),
[the independent normal calculation and genus bound](A_STRICT_RADIAL_GENUS.md),
and the marked genericity of the initial projective normal.
All differential and dimension arguments below are in
characteristic zero.

## 1. Passing to a rational curve

Suppose \(A_1=0\). Let \(W=A_2>0\), so \(A_0=W+1\),
\(A=\sum_i a_i=2W+1\). Write
\[
    Z_i=P_i(t)+u+b_i h,\qquad
    P_i(t)=p_{i0}+p_{i1}t+p_{i2}t^2 .
\]
The endpoint places are unramified. At infinity write
\(T=(u_2,h_2)\) and \(S=(u_1,h_1)\) for the quadratic
and linear coefficients of the shifts at any given place.
There are at least three noncollinear \(T\)'s by hypothesis.
If \(T\) lies on the incidence line
\(X+b_iY+p_{i2}=0\), then \(S\) satisfies
\(X+b_iY+p_{i1}=0\), since exponent one is absent.
Any two different \(T\)'s have at least one common incident
slot by \(A-2W=1>0\). Thus the differences of the corresponding
\(S\)'s are parallel to the differences of the \(T\)'s.
Each \(T\) lies on two different connecting lines by
noncollinearity, so its \(S\) is unique. On any noncollinear
triple the three differences have a common proportionality
factor. Every further point makes a noncollinear triple with
some pair of the original three. Hence \(S=S_*+cT\) for one
\(c\) and one vector \(S_*\).

Every slot meets at least one leading point by the overlap
proof. Consequently \(p_{\bullet 1}-c p_{\bullet 2}\)
belongs to the two-dimensional shift span. Pairing with
\((a_i/Z_i)_i\) gives \(0-cW/t^2=0\) by the moment
identities. Thus \(p_{\bullet1}\) belongs to the shift
span and is zero since the polynomial part is in a fixed
complement. We have proved that \(P\) is affine in
\(x=t^2\).

Write \(L\) for the algebraic closure of the angular
coefficient field, \(F=L(t,u,h)\) and \(F_0=L(x,u,h)\).
All branches of \(F_0\) above real \(x\ne0\) have real
shifts, **including negative \(x\)**. Indeed the same
imaginary-part test applies to the two stationary equations
since their polynomial parts are now real there. The product
is nonzero and finite outside the endpoints by pulling back
to \(F\). All angular data used for this real test can be
taken on a general real patch as in the endpoint argument.
Thus \(F_0\) is unramified above both endpoints, by comparing
the two rays of a local uniformizer. In particular \(x\)
is not a square in this field. We have
\[
  [F:F_0]=2,\quad [F_0:L(x)]=[F:L(t)]=N .
\]
The quadratic extension adjoining \(\sqrt x\) ramifies
exactly at the \(2N\) points above zero and infinity of
\(x\). Riemann–Hurwitz and the genus bound give
\[
       g(F)=2g(F_0)+N-1\le N-1 .
\]
Thus \(F_0\) is rational. Its smooth projective model admits
a real parameter \(y\), since it has real points. Equivalently
take a real place over \(x=0\) and a real generator of the
degree-one linear system there on the genus-zero model.
We may choose the point \(y=\infty\) away from the endpoints
of \(x\) and the chosen initial point.

## 2. Real binary forms and the rank bound

Let \(R\) denote the set of \(2N\) distinct finite real
coordinates of the endpoints in this parameter. Put \(R_0\)
over zero, \(R_\infty\) over infinity, and define the monic
polynomials
\[
 f(y)=\prod_{z\in R_0}(y-z),\qquad
 g(y)=\prod_{z\in R_\infty}(y-z).
\]
Thus \(x=c_0 f/g\) with \(c_0\ne0\). Every \(Z_i\)
has exponents zero or one relative to \(x\), since relative
to \(t\) they were zero or two. It is a unit elsewhere.
Hence for a subset \(U_i\subset R\) of size \(N\),
\[
 Z_i=c_i B_i/g,\qquad B_i(y)=\prod_{z\in U_i}(y-z).
\]
Indeed the divisor of \(Z_i g\) consists of \(N\) distinct
zeros on \(R\) and a pole of order \(N\) at infinity.
Each \(z\in R_0\) belongs to sets of total weight \(W\).
Each \(z\in R_\infty\) belongs to sets of total weight \(W+1\).
All choices of subsets are finite.

The functions \(V_i=x/Z_i\) have simple poles at most
on \(R_\infty\). Their span over \(L\) is the **entire**
space of functions with these pole bounds, of dimension
\(N+1\). Indeed the evaluations over a general \(t\) have
rank \(N\) by the independent normal calculation, hence
the same rank over a general \(x\). The moment identities
give both \(1,x\) in the span, adding at least one dimension
to the rank on a fixed fiber. As a result the functions
\[
                         v_i=f/B_i
\]
also span this complete space, by constant rescaling.
The two stationary sums are independent constant relations
on the \(V_i\), so with \(r=n-1\) slots,
\[
                                r\ge N+3 .                    \tag{1}
\]

## 3. A tangent-space bound for the endpoint coordinates

Write \(\mathbf 1_U\) for the vector of memberships in a set
of roots. Define the symmetric matrix
\[
 C=\sum_i a_i \mathbf 1_{U_i}\mathbf 1_{U_i}^t
      -W\mathbf 1_{R_0}\mathbf 1_{R_0}^t
      -(W+1)\mathbf 1_{R_\infty}\mathbf 1_{R_\infty}^t.
\]
Its diagonal vanishes by the endpoint weights. Its row
sums vanish since every set in the definition has size \(N\).
The logarithmic speed identity, after changing variable to
\(x\), reads
\[
              \sum_i a_i (d\log Z_i)^2=W(d\log x)^2
\]
on the curve. Indeed the exponent-two weight contributes
\(4W\) in the original variable \(t\). Expanding by the
roots yields
\[
 0=\sum_{z,w\in R}\frac{C_{zw}}{(y-z)(y-w)},\qquad
 E_z=\sum_{w\ne z}\frac{C_{zw}}{z-w}=0 .
\]
The second set of identities is obtained by simple residues.
Its Jacobian \(D=(\partial E_z/\partial w)_{zw}\) is
symmetric with off-diagonal entries \(C_{zw}/(z-w)^2\)
and the diagonal making row sums zero. Set
\[
     T=\ker D,\qquad J=[\operatorname{diag}(z),D].
\]
Thus \(J\) is skew with entries \(C_{zw}/(z-w)\) away
from the diagonal. Since \(D\) kills \(T\) on both
sides, \(JT\) is perpendicular to \(T\). Consequently
\[
           2\dim T-\dim(T\cap\ker J)\le2N .                  \tag{2}
\]

### The common nullspace

We claim \(\dim\ker J\le2\) at the configurations here.
Take an arbitrary real vector \(\delta=(\delta_z)_{z\in R}\)
in this kernel, viewed as an infinitesimal change in the
roots, with \(y\) initially fixed. No preservation of the
stationary equations under this change is assumed.
Use the symmetric tensor
\[
 \begin{split}
 \mathcal D&=\sum_{z,w}C_{zw}
               \,d\log(y-z)\,d\log(y-w)\\
  &=\sum_i a_i\,d\log(B_i/g)^2
                           -W\,d\log(f/g)^2 .
 \end{split}
\]
The second equality holds also for moving roots by the
constant membership totals. We use monic factors, with
no additional varying scalar coefficients. The tensor
vanishes on the two directions \(\partial_y,\delta\)
and all their linear combinations. Indeed its vertical
entry vanishes by \(E=0\). The mixed entry has only
potential simple poles, with residues
\(-\delta_z E_z-(J\delta)_z=0\). The entry on \(\delta\)
twice has residues \(2\delta_z(J\delta)_z=0\).
All entries tend to zero at infinity.

Put \(x_*=f/g\). Choose
\(w(y)=-\delta x_*/\partial_y x_*\), a real rational
function, and use the direction \(\delta+w\partial_y\)
that kills \(x_*\). At general real \(y\) positivity of
the \(a_i\) makes all terms on the right vanish separately.
Consequently, as rational functions,
\[
                  \delta v_i+w\,\partial_y v_i=0
                   \quad\text{for every }i.                 \tag{3}
\]
Here the variations are applied to the displayed monic formulas,
not to any unrelated choice of basis for the linear system.

The vector field \(w\partial_y\) has no poles. At any
finite point away from \(R_\infty\), the \(\delta v_i\)
are regular and the \(\partial_y v_i\) cannot all vanish:
the \(v_i\) span the full degree-\(N\) system in a chart
containing the constant function. For example the system
contains \(1/(y-p)\) with \(p\in R_\infty\), whose derivative
is nonzero there. At any root of \(g\), use the equation
killing \(1/x_*\), which has a simple zero there.
At infinity use the coordinate \(1/y\). The functions
\(v_i\) all have constant value one there by monicity,
so \(\delta v_i\) vanish there and some derivative in this
coordinate is nonzero by the same complete-system argument.
Thus the vector field also vanishes at infinity.
It follows that \(w\) is affine linear in \(y\).

At a zero of \(f\), the equation killing \(x_*\) gives
\(w(z)=\delta_z\) by simplicity. At a zero of \(g\), use
\(1/x_*\) instead. Hence \(\delta\) is the restriction of
an affine linear field to all the coordinates. This proves
the claimed nullity bound, also over the algebraic closure
by scalar extension. Equivalently one may do the argument
over any real closed field of the specialized real data.
It follows from (2) that
\[
                            \dim T\le N+1 .                   \tag{4}
\]

## 4. Counting initial parameters

The equations \(E_z=0\) are on distinct ordered points and
transform into themselves up to units under simultaneous
projective changes of coordinate. This follows from the
zero row sums by substituting a fractional linear function
in the differences. Their tangent space at the actual
configuration is \(T\). The three-dimensional projective
action is free on ordered triples of distinct points, so
after fixing three coordinates the possible configurations
near this point have dimension at most \(N-2\) by (4).
One can fix the three coordinates at distinct finite values
with the pole of the new chart off the configuration and
initial point. Equivalently use the usual local product
of the projective group with the slice at an ordered triple.
The argument concerns algebraic dimension, so singularities
of that slice cannot increase the resulting bound.

Adjoin the coordinate \(y_0\) of the initial point over
\(x=1\), adding at most one parameter. This also fixes
\(c_0\) by \(x(y_0)=1\). The normalized functions
\[
       q_i(y)=Z_i(y)/Z_i(y_0)
          =\frac{B_i(y)g(y_0)}{g(y)B_i(y_0)}
\]
are then fixed. The vectors \((q_i(y)-q_i(y'))_i\)
for \(x(y)=x(y')\) span precisely a two-plane. Before
division by the initial letters their span lies in the
span of the two shift vectors. If it had dimension less
than two, a nonzero constant combination of \(u,h\)
would be equal on all sheets, hence rational in \(x\)
by separability and thus rational in \(t\), contrary to
the overlap theorem. The normalized plane is defined by
the root data and \(y_0\) up to algebraic extensions.
It contains the vector \((1/Z_i(y_0))_i\) since the
first shift vector was all ones.

The projective point of these initial reciprocals therefore
has at most
\[
                        (N-2)+1+1=N
\]
independent parameters. In contrast it is projectively
general on the hyperplane \(\sum_i a_i/Z_i(y_0)=0\)
of dimension \(r-2\ge N+1\) by (1). All weights and
membership lists in this count are fixed or have finitely
many possibilities. This contradiction proves the theorem.
