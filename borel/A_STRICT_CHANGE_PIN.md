# A pin exceeding every fixed-radial angular order

**Claim.** In the [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
for \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\), every
competing real family must satisfy
\[
                              p\le C .
\]
Here \(p\) is the largest order of a root pin and \(C\) the
largest elementary order of the angular velocities at **fixed**
radial parameter. The proof uses the actual Weyl alternants,
the generic marked conormal, and the regularity of the
strictly dominant weight \(\lambda\). It does not assume a
bound on the multiplicity of the exposed character.

This is a project deduction in the strict type A problem of
[the second session](A_STRICT_SECOND_SESSION.md). We keep the
effective torus and trace normalization there. Entries of
\(\lambda\) below are in the \(n\) vector-letter coordinates,
of sum zero, and are pairwise distinct. At most one can be zero.

The [two-column identity](A_STRICT_CHANGE_PAIR.md) gives a
shorter replacement for the last determinant comparison below.
The cycle proof is retained as a separate check.

## 1. Two fixed directions

Suppose \(p>C\). In the sum-zero space let \(U\) be the
span of the \(n-3\) normalized angular residues. The adjusted
equations give
\[
 J e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
 J u_i=O(\epsilon^{1-C_i}),\qquad C_i\le C<1+\rho,
\]
where \(g(X)=\epsilon^A\Phi(s\exp X)\),
\(G=\nabla g,\ J=D^2g(0)\). Thus \(U\subset\lambda^\perp\)
by symmetry. At a maximal pin \(\alpha=e_a-e_b\),
the angular derivative of \(\log(s_a/s_b)\) has order
at least \(p\), also under the integral angular change
of frame. Hence \(\alpha\perp U\), so
\[
                  E=U^\perp=\langle\alpha,\lambda\rangle .
\]
There is no other maximal pin up to sign. Two independent
roots would span \(E\) and force \(\lambda\) to vanish
outside at most four positions, contrary to its distinct
entries. The initial growth \(w\) is perpendicular to \(E\)
since growth is equal on a pin and \(\lambda(w)=0\).

The matrix of leading coefficients of \(J\) at its lowest
order kills \(U\). Indeed \(\nu J\le-\rho\), so the angular
bounds are strictly higher. It kills the marked normal
\(v\) because \(Jv_\epsilon=0\) and \(v_\epsilon=v+o(1)\).
We have \(\lambda(v)=0\) and \(\alpha(v)\ne0\) by genericity
in \(\lambda^\perp\). Thus its image is the line of
\(\lambda\) and its rank is one. In particular its trace
is nonzero. In the radial equation
\[
                \Delta g+d\cdot G=\kappa g
\]
the single maximal root pair gives a nonzero coefficient
at order \(-p\) in \(d(0)\cdot G(0)\), since
\(G(0)=\lambda+O(\epsilon)\) and \(\lambda(\alpha)\ne0\).
The scalar at the center is bounded. Thus \(\nu J=-p\).

Define the first scale with bounded gradient by
\[
       B=\max_{j\ge2}
                  \frac{-\nu D^j g(0)}{j-1}\ \ge p .
\]
The maximum exists because the finite exponential sum gives
a uniform lower bound on the derivative orders. At this
positive scale the coefficient
\[
 F(X)=\operatorname{res}
         \epsilon^{-B}\big(g(\epsilon^B X)-g(0)\big)
\]
is a polynomial of degree \(d_F\ge2\). Its linear part is
\(\lambda(X)\). It depends only on \(E\). Indeed the spatial
derivative of \(G(\epsilon^B X)\) along \(u_i\) is
\(\epsilon^{B-C_i}\) times the corresponding angular derivative
at fixed \(X,\epsilon\). The latter preserves integrality.
Thus the reduced Hessian kills \(U\) identically, and the
linear part also annihilates \(U\).

In orthonormal coordinates write \(x\) in the root direction
\(\alpha\) and \(y\) in the remaining direction of \(E\).
At \(B>p\) the scaled equation gives ordinary harmonicity
of \(F\), with zero quadratic part by \(\nu J=-p\).
At \(B=p\), translate \(x\) so the limiting reflection
wall has equation \(x=0\). Then \(F\) is even in \(x\) and
\[
               F_{xx}+F_{yy}+2F_x/x=0 .
                                                        \tag{1}
\]
In fact the single pin contributes the limiting drift
\(2\alpha/(\alpha X+\operatorname{res}\epsilon^{-p}\log(s_a/s_b))\),
and interchanging these two letters gives the affine
reflection. One can clear the denominator first. Translation
to the wall takes place at bounded scaled displacement and
the Taylor coefficients tend to higher orders with degree.
The scalar eigenvalue term disappears since it is multiplied
by \(\epsilon^B\). Thus \(xF\) is harmonic at the pin scale.
Its highest homogeneous term is proportional to
\(\operatorname{Im}(y+\mathrm i x)^{d_F+1}\) by oddness
in \(x\). In particular the coefficient of \(y^{d_F}\) in
\(F\) is nonzero. If \(d_F=2\), the quadratic part has
two nonzero diagonal entries by (1), impossible by the
rank-one Hessian. Hence in both cases \(d_F\ge3\).

## 2. Bounded initial numerator and the scale above the pin

Write \(\gamma=\nu g(0)\), allowing infinity.
For \(\gamma\ge B\), multiply the initial scalar at order
\(B\) by the reduced denominator. The top part of this
product is \(F_{d_F}\) for \(B>p\), and a nonzero constant
times \(x F_{d_F}\) for \(B=p\), where \(x\) denotes just
its linear part in the top term. This product before taking
top terms is the initial Weyl numerator up to scalar. It
has a common-nilpotent determinant by the
[alternant lattice construction](A_STRICT_ALTERNATE_ALTERNANT.md).
The [row grades](A_STRICT_CONTACT_STATIONARY.md) in §5
therefore allow at most two monomials in the top part
when the exponents of all but two prescribed slots are
fixed. To recall the reason, the degrees added to the
two initial column grades must realize a fixed pair
of row grades.

Choose two nonpin slots \(i,j\) with nonzero entries of
\(\lambda\). They project onto the \(y\)-axis with
nonzero coefficients. For \(B=p\) fix exponent one on
a pin slot and zero on all remaining slots except \(i,j\).
The nonzero \(y^{d_F}\) term gives \(d_F+1\) monomials,
impossible. For \(B>p\) use the same count without any
pin variable if the \(y^{d_F}\) term is present.
Otherwise the ordinary binary harmonic top form has
nonzero \(xy^{d_F-1}\) coefficient. Fixing one pin
variable with exponent one then gives \(d_F\) monomials,
again impossible.

For \(B>p\) and \(\gamma<B\), the
[binary degree proof](A_STRICT_CONTACT_BINARY.md)
under “Binary harmonicity versus the cycle support”
applies with displacement \(B\) and variation zero.
Its input is the [order-zero cycle comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md)
for bounded full gradient, \(B>p,\gamma<B\), and an
ordinary harmonic top part on a plane containing \(\lambda\).
It gives \(d_F\le3\). The remaining case is exactly the
[binary cubic exclusion](A_STRICT_ALTERNATE_BINARY.md)
with \(b=B,q=0\) in that note and \(E\perp w\). Neither
of these two inputs requires that \(B\) equal the
adjusted radial order.

## 3. The large scalar at the pin

It remains to handle \(B=p,\ \gamma<p\). Put \(D=p-\gamma>0\).
The initial scalar has a larger constant than the response
to spatial displacement. With \(\Gamma=\operatorname{res}
\epsilon^{-\gamma}g(0)\), its logarithmic ratio has
coefficient \(\Gamma^{-1}F\) at order \(D\) and no earlier
terms. For the next argument write \(F\) for this rescaled
polynomial. Work at a generic displacement \(X\) at scale
\(p\), with independent letter entries, evaluating the
following derivative identities **as polynomial identities
in this displacement**. Translation in the common letter
does not change the character. Recentring generically
preserves every pin order and the leading constant.

Use the [evaluation matrices](A_STRICT_PINNED_CYCLES.md)
of §§2 and 4 there at scale \(p\), at this displaced point.
Write \(B_{ij}\) for the entries of the numerator generator,
using \(B\) here only as a matrix symbol. Superscript zero
means denominator. Put
\[
       l_i=B_{ii},\qquad P_{ij}=B_{ij}B_{ji},\qquad
       T_{ijk}=B_{ij}B_{jk}B_{ki}.
\]
In the symmetric denominator gauge the two off-diagonal
entries on a pair have the same order \(u_{ij}\).
The reference formula gives \(p+\tfrac12|\nu s_i-\nu s_j|\)
at distinct growth and \(p-\nu(s_i/s_j-1)\) at equal
growth. The only pair of order zero is the pin pair.
All reference loops off the pin have positive order
by the denominator product. A pair is low when
\(2u_{ij}<D\), crossing otherwise. Low adjacency, with
the diagonal included, is an equivalence relation by the
ultrametric inequality at fixed growth.

Taking first, mixed second and squarefree third derivatives
of the log ratio gives
\[
 \begin{split}
 l_i-l_i^0&=O(\epsilon^D),\\
 P_{ij}-P_{ij}^0&=-\epsilon^D F_{ij}+o(\epsilon^D),\\
 T_{ijk}+T_{ikj}&=\epsilon^D F_{ijk}+o(\epsilon^D).
 \end{split}                                                 \tag{2}
\]
The last uses the exact cancellation of the reference
triangles by the skew off-diagonal gauge. Derivative
subscripts on \(F\) mean the original letter derivatives.
All identities use the actual normalized scalar, so the
order \(D\) holds also for the repeated log derivatives.

### Choosing the crossing

There must be two active nonpin slots \(i,j\) on a
crossing pair. Otherwise at least \(n-3\) active nonpin
slots form one low clique. At any one of them, say \(i\),
choose a smaller positive displacement exponent \(b\)
below every positive pin order, so small that
\((1-d_F)p+d_F b<0\). The order of its univariate
degree \(d_F\) scalar coefficient is exactly this
number by the nonzero \(y^{d_F}\) coefficient. Every
lower degree is strictly later by the scale-\(p\)
bounds and boundedness of the central scalar. Thus the
initial polynomial on this letter has degree at least
\(d_F\). But the
[one-letter estimate](A_STRICT_ALTERNATE_BINARY.md), (5),
bounds it by \(n-(n-3)-1=2\). It applies since the growth
vector is nonconstant, and one may make \(b\) arbitrarily
small. This contradiction proves the assertion.

For a crossing pair of active nonpin slots \(i,j\), we
have \(F_{ij},F_{iij},F_{ijj}\ne0\) at the generic point
because the two letter directions project to nonzero
multiples of the \(y\)-axis and \(d_F\ge3\).
We use cost to mean valuation of a product.

### Orientations and a fourth derivative

Each triangle with a crossing edge has at least two
crossing edges. Its two oriented products have sum of
cost at least \(D\) in the sense of (2), and their product
has cost at least \(2D\) since it is the product of three
pair products. Thus each orientation costs at least \(D\).
Indeed a cheaper term would require cancellation by one
of the same cost. If there is no zero-cost pair, at most
one orientation costs \(D\). For a triangle wholly within
a low clique the corresponding bound on each orientation
is \(\min(D,u_{ij}+u_{jk}+u_{ki})\), by the same reasoning
and equality of the low pair costs with the reference.

The matrix derivative formula of the pinned calculation is
\[
             \partial_i P_{ij}
              =(l_j-l_i)P_{ij}+\sum_{k\ne i,j}T_{ijk}.
\]
The first term and its reference cost strictly more than
\(D\), since \(i,j\) are nonpin and the pair crosses.
The reference triangles on this edge cost strictly more
than \(D\) as well, since the third edge has positive
order and there are at least two crossings. Thus some
\(T_{ijk}\) costs \(D\) by \(F_{iij}\ne0\), and some
\(T_{jil}\) costs \(D\) by \(F_{ijj}\ne0\). The third
vertices \(k,l\) must differ, since neither triangle
can contain the pin pair. Their leading coefficients
at order \(D\) are precisely \(F_{ijk},F_{ijl}\ne0\)
by (2). In particular we cannot have both \(k,l\)
on the pin if the chord \(kl\) is crossing.

The directed quadrilateral obtained by removing the two
opposite edges on \(ij\) has product
\[
                         M=T_{ijk}T_{jil}/P_{ij}.             \tag{3}
\]
It costs at most \(D\). We justify carefully that it
has cost exactly \(D\) and contributes alone.

* If \(kl\) is low, put \(u=u_{kl}\).
  Splitting the quadrilateral using the two arrows on
  \(kl\) expresses \(M P_{kl}\) as a product of the
  two triangles on \(ikl\) and \(jkl\) in appropriate
  orientations. At least one of these crosses, since
  \(ij\) crosses. The other costs strictly more than
  \(2u\), by the triangle bound. In the all-low case
  one of its two other reference edges has order at
  least \(u\), and each of those two edges has strictly
  positive order since its outside vertex \(i\) or \(j\)
  is nonpin. This argument includes \(u=0\). As
  \(P_{kl}\) costs \(2u\), we get a contradiction.
* Thus both diagonals of the displayed quadrilateral
  cross. The low pairs on its four vertices form a
  matching and all reference off-diagonal orders here
  are positive. Every reference quadrilateral costs
  strictly more than \(D\). Every oriented triangle
  costs at least \(D\). The reverse of any quadrilateral
  of cost at most \(D\) has cost strictly greater, since
  the combined cost includes at least two crossing pairs
  and the other pair costs are positive. Any other
  quadrilateral together with it decomposes into two
  directed triangles and a two-cycle. To see this, use a
  differing chord and its return path in the first cycle.
  This removes one triangle, leaving five edges without
  loops on four vertices, necessarily a triangle and a
  pair. Hence this other quadrilateral also costs strictly
  more than \(D\).
* The squarefree fourth derivative of the log determinant
  is minus the sum of the six oriented quadrilaterals on
  those four slots. Its discrepancy from the reference
  has order at least \(D\), so (3) costs exactly \(D\)
  and its negative is the only contribution at that
  order. Equation (3) now gives \(\nu P_{ij}=D\).
  With \(\pi\) its coefficient there and \(\pi^0\)
  that of \(P^0_{ij}\), we have
  \[
                   \pi=\pi^0-F_{ij},\qquad
                   \pi F_{ijkl}=-F_{ijk} F_{ijl}.             \tag{4}
  \]
  The reference coefficient \(\pi^0\) need not be
  zero at the crossing threshold. It is constant in
  \(X\), since both slots are nonpin.

### The contradiction

Put \(S=F_{yy}\). Write \(c_i,c_j\ne0\) for the two
projections to \(y\). Then (4) has the form
\[
       (S-a)\partial_k\partial_l S
                    =(\partial_k S)(\partial_l S),\qquad
                 a=\pi^0/(c_i c_j).
\]
At least one of \(k,l\), say \(k\), is nonpin. Its
\(y\) projection is nonzero since \(\partial_k S\ne0\).
Consequently \(\partial_l S/(S-a)\) is independent of \(y\).
But \(S-a\) has positive degree \(d_F-2\) in \(y\)
with nonzero constant leading coefficient. The numerator
has smaller degree in \(y\), even if \(l\) is pinned.
Thus this rational function vanishes, contradicting
\(F_{ijl}\ne0\).

This proves the claim. The use of a fixed binary plane
is essential here. The argument does not exclude \(p=C\)
or \(\rho\le p<C\), where additional angular directions may
enter the pin-scale polynomial.

## Independent algebraic checks

Run [the exact controls](tools/check_a_strict_change_pin.py) with

    python -B tools/check_a_strict_change_pin.py

The checker directly expands the exponential-column determinant
in an arbitrary four-by-four matrix, using the ordinary scalar
logarithm series. It verifies the mixed second derivative, both
the repeated and squarefree third derivative formulas up to
relabeling, and the squarefree fourth derivative. It exhausts
the twelve pairs of distinct nonreverse oriented quadrilaterals,
checks both cuts in (3) as multiset identities, and tests 43
nonzero instances of the mixed logarithmic derivative obstruction
on the weighted harmonic forms through degree thirteen. These
tests do not certify the valuation hypotheses. The proof above
uses them for generic displacements as well as the original
center.
