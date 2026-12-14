# Independent checks on the E8 highest-root ray

These are project deductions and checks on the
[single-fold proof](E8_ALL_ROOT_RAY.md). The compatible
one-parameter charts use a fixed Euclidean form, so a
constant normalization of the full gradient is harmless.
All derivatives on a character torus are logarithmic unless
an ordinary derivative is displayed.

## 1. A different fold with dominant normals

Choose the root \(\theta=(1,\ldots,1)/2\) in the Euclidean
E8 realization. The roots \(\gamma\) with
\((\theta,\gamma)=1\) are \(e_i+e_j,\theta-e_i-e_j\)
for \(i<j\). On a determinant-one letter torus their
projections give
\[
               P=e_2(t)+e_2(t^{-1}).
\]
This torus covers the effective E7 torus up to isogeny.
Indeed the projected characters are integral on this torus
and their differences span the sum-zero hyperplane. They
generate the weight lattice of the minuscule representation
on its effective torus. All rank tests thus transfer.

Set \(t=(a,\ldots,a,a^{-7})\), \(v=(1,\ldots,1,-7)\),
\(U=a^2+a^{-2},\ V=a^2-a^{-2}\). Choose \(U^2=8/3\).
Then \(UV\ne0\). The axis and the six-dimensional sum-zero
space on the first seven positions are orthogonal by
permutation symmetry for both \(D^2P\) and \(D^3P(v,-,-)\).
Before imposing the equation on \(U\) we have
\[
 \begin{split}
 P&=7U^3,\qquad D_vP=42 U^2V,\\
 D_v^2P&=84U(3U^2-8),\\
 D^2P\big|_{\text{six-space}}&=U(U^2+2)\,I .
 \end{split}
\]
The last line follows by summing the pair weights on the
first seven positions and those meeting 8 separately.
Apply \(D_v=a\partial_a\), so \(D_vU=2V\). At the chosen
point the Hessian has kernel exactly the axis, the axial
third derivative is nonzero, and the third tensor contracted
with \(v\) is invertible. This gives an ordinary fold.
Solving \(D^2P(t)v=0\) for the seven torus coordinates by
the implicit theorem now gives a dominant map to the
projective normal space. The critical divisor is irreducible
by the [minuscule argument](EXCEPTIONAL_MINIMAL_MONODROMY.md),
so this is the same generic normal as in the main proof.

## 2. Same vertex, including the second correction

We use two results of the cited minuscule argument and
[the equal-order comparison](WALL_FOLD_FUNDAMENTAL.md).
The residual branch has scalar stabilizer \(\{\pm1\}\),
and over its general point there are two critical inverses
related by inversion followed by the central sign. In the
cross-facet proof these statements use the two opposite
nonzero tangent slopes and the matching of the opposite
facets. Knowing the degree of the torus map alone would
not establish either assertion.

To rederive the second correction, put \(A=2m\), write the
radial letter as \(\rho/\epsilon\), and retain the centered
residual variables. The first three coefficients of
\(\epsilon^A\chi\) are
\[
         \rho^A+\epsilon\rho^{A-1}P+
                 \epsilon^2\rho^{A-2}B_2 .
\]
The residual coefficients are
\(B_2=\chi_{\rm ad,E7}+1\) for \(m=1\) and
\(B_2=(P^2+P(t^2))/2+1\) for \(m\ge2\), from the
height-two root and the symmetric square of the first
layer. In the latter case the first active numerator
correction has cost \(m+1>2\).

Fix the scaled radial derivative divided by \(A\) to be one.
At \(\rho=1+O(\epsilon)\) we get
\[
 \rho=1-\epsilon(1-1/A)P/A+O(\epsilon^2),\qquad
 \epsilon^{A-1}D_t\chi
   =DP+\epsilon\{DB_2-(1-1/A)^2P\,DP\}+O(\epsilon^2).
\]
An opposite vertex, after inversion on the source, needs
\(\rho(0)^A=-1\). The leading gradient comparison would
require \(\rho(0)=\pm1\), impossible. At the same vertex
the simultaneous radial and residual central signs simply
describe the same E8 point. In fact the first-layer roots
generate the root lattice as in the equal-order comparison,
so preserving all these monomials suffices.

At the remaining possible mate the braces in the expansion
change sign. Implicit first-order motion contributes only a
Hessian image and disappears upon pairing with the common
normal \(v\). Therefore a persistent mate requires
\[
              \frac{D_vB_2}{P D_vP}=(1-1/A)^2 .
\]
This rational identity on an irreducible divisor can be
tested at the regular point of §1. There
\[
 P(t^2)=7(U^2-2)^3,\qquad
 \chi_{\rm ad,E7}=7U^4+7U^2-7,
\]
the latter by summing the 126 orthogonal roots and seven
zero weights. The two ratios are \(19/224\) at \(m=1\)
and \(113/112\) at every \(m\ge2\). Neither is possible.

## 3. Other heights and simplexes

At larger height, vanishing of the leading gradient and
annihilation of the limiting normal by the Hessian are
separate necessary conditions. In the
[D7 argument](E8_ALL_D7_ZEROS.md), at a trace of multiplicity
\(s\), a vanishing free block adds two to the guaranteed
order \(s\) of \(BQ\), a vanishing pinned block adds one.
At a pin the leading second-order coefficient of the
Chebyshev operator vanishes, exactly compensating for this
difference. Thus with at most one nonzero block its
application to \(R\) has at least \(n-1\) zeros counted
with multiplicity and degree at most \(n-2\). The resulting
contradiction excludes an entire union of possible kernels
inside a finite collection of codimension-two linear spaces.
A mere pointwise rank of two would not give this conclusion
for a moving kernel.

Here is a parallel first-order argument for the complete
function on any coordinate torus. For \(k\) nonzero letters
write \(X^{m+k-1}=B Q+R\) where \(B=\prod(X-z_i)\),
\(\deg R<k\). The coefficient at \(X^{-1}\) in the expansion
of \(X^{m+k-1}/B\) is \(h_m\), and
\(\partial_{z_i}h_m=Q(z_i)\). A singular zero forces
\(\deg R\le k-2\), and \(BQ\) vanishes to order at least
\(s+1\) at a repeated letter of multiplicity \(s\). Then
\((X\partial_X-(m+k-1))R\) is divisible by \(B\) and has
smaller degree. This gives \(R=0\), impossible at nonzero
letters. The one-letter case is immediate.

Consequently the projective simplex log gradient is finite,
including at the coordinate boundary. At equal height its
preimages of a fixed direction are finite, so a general
normal would force rank one for one of the corresponding
Hessians. The identity \(M\mathbf1=mY\) then forces
\(M=YY^t/h_m\) and \(h_m\ne0\). Substituting this into the
divided differences in the main proof excludes zero entries
and equal \(Y_i/h_m\). For a nonvertex target root the
inner products \(r_i\) with the vertices are therefore
distinct members of \(\{-1,0,1\}\). The squared projection
norm is
\(\sum r_i^2-(\sum r_i)^2/(k+1)\). Equality to two needs
\(\sum r_i=0\), contradicting \(\sum Y_i=mh_m\ne0\).
A signed vertex itself would have only one nonzero coefficient.

At equal vertex height but smaller first cost the first
deficit face in the 56 is proper. An alternative shape check
uses the residual E7 diagram. A connected retained subtree
through node 7 is a path with 7 at an end unless it contains
the fork and all three neighbors. The latter requires all
nodes 2 through 7 and thus, for a proper exposed face, gives
exactly D6 with 7 its vector node. Its stationary zeros have
invertible angular Hessian. This excludes a general normal
and leaves only the comparison of §2.

## 4. Equal-height D7 check from the generating series

Use \(x_i=t_i+t_i^{-1},\ p_i=t_i-t_i^{-1}\) and
\(f=P_m,\ Y_i=p_i\partial_i f\), where \(\partial_i\)
differentiates the trace. First we independently derive the
Casimir equation used at the pins. In \(n\) variables put
\[
 \Psi=(1-z^2)\prod_i(1-x_i z+z^2)^{-1},\quad
 b=z+1/z,\ d=1/z-z,\quad u_i=(b-x_i)^{-1},
 \quad U_1=\sum u_i,\ V_1=\sum u_i^2 .
\]
With \(E=z\partial_z\) one has
\(E\log\Psi=1-n-b/d+dU_1,\ EU_1=dV_1\).
The differential operator
\[
 {\cal C}=\sum_i ((x_i^2-4)\partial_i^2+x_i\partial_i)
  +2\sum_{i<j}
    \frac{(x_i^2-4)\partial_i-(x_j^2-4)\partial_j}{x_i-x_j}
\]
satisfies
\[
 \frac{{\cal C}\Psi}{\Psi}
 =d^2(U_1^2+V_1)-3bU_1+n(2-n)
 =\frac{(E^2+2(n-1)E)\Psi}{\Psi}.
\]
Indeed \(\partial_i\Psi=u_i\Psi\) and
\((x_i^2-4)u_i=d^2u_i-b-x_i\).
Taking a coefficient proves the radial equation for every
\(m\). At two coinciding pins with \(\partial_i f=\partial_j f=0\)
the divided difference contributes zero. The common trace
factor vanishes and the numerator vanishes to at least
second order there. At opposite pins the denominator is a unit.

For nonzero radial target consider the stationary equations
\(Y=W f\) on \(f\ne0\). The constant quotient \(f/t^W\)
along a hypothetical curve is a nonzero rational function
with zero differential, hence constant also on its complete
normalization. Every escape has positive exposed height.
Cancellation of its leading term forces cancellation of the
leading gradient as well, excluded by §3. Thus each escape
gives a pole of \(f\), with no zeros possible anywhere by
the quotient identity. This proves finiteness and justifies
the rank-one test.

* For \(W=m e_1\), rank one forces the other six letters to
  be pins with vanishing trace gradients, by the mixed and
  diagonal equations. In the radial equation the first sum
  gives \(m^2 f\) and only pairs meeting 1 remain. For \(R\)
  plus and \(6-R\) minus pins this gives
  \((2R-6)t_1=-6\). On the other hand the derivative at a
  pin is monic integral of degree \(m-1\) in \(x_1\), directly
  by expanding \(z\Psi/(1-x_j z+z^2)\). This excludes \(m=1\)
  at once and otherwise makes \(t_1\) an integral rational
  unit, impossible away from the pins.
* For \(W=m\mathbf1\), rank one instead gives
  \((1+m)t_it_j=m-1\) for every pair, including equal letters
  by the diagonal relation. This is impossible at \(m=1\).
  Otherwise all letters are equal and real and every nonzero
  character term has the same sign by parity. The normalized
  log gradient must lie in the convex hull of the weights,
  contradicting \(\|W\|_1=7m\).

For a tangent target put \(Y_1=Y_2\ne0,\ f=Y_j=0\)
for \(j>2\). The finiteness of each fixed-\(t_1\) fiber
uses the exposed simplex gradient again. An escape omitting
position 1 cannot have its leading nonzero gradient parallel
to \(e_1+e_2\). On a moving curve \(t_1t_2\) is constant by
\(df=0\). Five pinned remaining letters have nonzero trace
sum, so consecutive geometric sums would both vanish from
the two highest powers of \(t_1\) in \(f\). If instead
\(j>2\) is free, the divided difference gives
\(D_j(D_1-D_2)f\ne0\) generically. The radial mixed row
therefore contributes two ranks, and restriction to its
angular kernel contributes at least one more. The union
of projective kernels has dimension at most five, including
the finitely many rank-drop points with rank at least two.
This is strictly smaller than the six-dimensional family
of limiting normals.

## 5. Reproduction and scope

~~~sh
python -B tools/check_e8_all_root_ray_review.py
~~~

The [independent script](tools/check_e8_all_root_ray_review.py)
uses doubled Euclidean E8 roots, exact Laurent arithmetic
modulo \(3a^8-2a^4+3\), and symbolic rational identities for
the radial operator. It checks the normal derivative and both
corrections without the simple-root witness or project code.
The arguments above handle the unbounded label. As in the
main proof the nonproperness, irreducibility and minuscule
branch inputs are previous project results. This check does
not assert a single actual swap on every other E8 ray.
