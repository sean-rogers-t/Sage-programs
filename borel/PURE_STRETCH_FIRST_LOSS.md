# Every mixed degree of a product character

For a highest weight with equal positive Dynkin labels we determine **all**
the projective degrees of the graph of the torus gradient. This includes
the ordinary number of sheets and every intermediate loss from the
Newton volume. The answer uses lower-rank parabolic chamber counts
and projected polytope volumes. It also works for the dual string family.
For arbitrary common shifted divisors we obtain simultaneous upper
bounds, each strict when the remaining character is nonconstant and
a loss is possible.

These are deductions here. We use standard toric divisors, normalized
volumes and intersection theory as in
[Fulton](https://doi.org/10.1515/9781400882526), the arrangement count in
[Counting sheets](RHO_ESCAPE_AND_DEGREE.md), and the graph interpretation in
[Where the missing Newton degree goes](DEGREE_DEFICIT.md).
The arrangement input includes a proof from the real bounded-region
theorem of Zaslavsky. See the cited notes for those references. No
statement of priority is intended.

## 1. The formula on a torus

Use a torus with character lattice \(M\) of rank \(r\ge 2\). Suppose
\[
 P=t^\gamma\prod_b (1-c_b t^{\beta_b}),\qquad
 c_b\ne0,\quad \beta_b\ne0
\]
has zero interior to its Newton polytope. Constants and repetitions of
directions are allowed. On the normalized projective graph of the map
\([1:D_{\log}P]\) let \(H\) denote the pullback of the polytope divisor
and \(D\) the pullback of the target hyperplane. The source compactification
is the normal projective toric variety of the polytope. Set
\[
                  a_j=H^jD^{r-j},\qquad n=r-1.
\]
The same calculation works when the actual function is a monomial
multiple of a binomial product, keeping that monomial when drawing its
polytope. Write \(h_\nu\) for the height of a facet of primitive outward
normal \(\nu\). Always sum over actual facets, including both orientations.

On the open torus of the facet, of character lattice \(M\cap\ker\nu\),
use the arrangement of translated subtori from those binomials parallel
to the facet. Split disconnected intersections into connected components.
A flat \(S\) means a nonempty such component. Allow the whole torus as
well. Its weight \(\mu_S\) is the absolute constant coefficient of
the characteristic polynomial of the central arrangement of directions
vanishing there, in the **normal** space, ignoring repetitions. The whole
torus has weight one. Let \(\int_S\) mean intersection on its closure.
With \(H\) restricted as appropriate we have
\[
 \boxed{\displaystyle a_j=\sum_\nu h_\nu
           \sum_{\dim S=j}\mu_S\int_S H^j,\qquad 0\le j\le n.}       \tag{1}
\]
The last degree \(a_r\) is the normalized volume by definition.
The \(j=0\) formula recovers the arrangement degree. Every \(\int_S H^j\)
is just the normalized volume of the projection of the facet to
the character lattice of \(S\), with a point of volume one. Indeed
the monomial system on the closure restricts to that projection.
Equivalently normalize the closure using the induced fan on its
one-parameter subspace. The support function then restricts to the
support function of the projection, and finite birational normalization
preserves the top intersection. This argument works for mixed
intersections too, by taking nonnegative integer combinations of
divisors and extracting coefficients.

## 2. Two sections at infinity

We work on normal graph closures, which are finite over their images in
the product. A dimension bound on the pair of limits therefore applies to
centers of divisors there. It is enough to argue along arcs at generic
divisor points, with residue extensions if needed.

Consider first the target section given by the first homogeneous
coordinate. Its divisor measures poles of the vector \(D_{\log}P\).
A pole can only lie over the toric boundary. Fix the face of the source
limit and let its dimension be \(m\le n\). The binomial factors having a
zero at the limit all come from parallel directions. After taking out
a monomial, all other factors at a generic such point are units. In
logarithmic differentials their contributions to
\(D_{\log}P/P\), including the monomial, are bounded. A vanishing
factor with direction \(\beta\) contributes \(\beta/\ell_\beta\)
plus bounded terms, with \(\ell_\beta\) its local logarithm.

If these directions have rank \(k>0\), the source limit ranges over a set
of dimension at most \(m-k\). The target direction at infinity belongs to
their projective span. To check cancellation, take those linear logarithms
having the largest order. Their leading coefficients have the form
\(\beta(z)\) in one vector \(z\), since linear relations of directions hold
on compatible local logarithms. Pairing the leading sum with \(z\)
gives the number of these factors including repetitions. Thus even the
span of the maximal-order subset contains the limiting direction. Now
\(m-k+k-1<r-1\) excludes such a divisor.

Without any vanishing factor the normalized gradient limit is determined
by the point on the face. Pairing with an exposing normal gives the nonzero
height times the face polynomial. This leaves only facets. At their
generic points the graph is the original toric chart, and the pole order
is precisely \(h_\nu\). Its image cycle over the facet is the closure of
the graph of
\[
             [1:L],\qquad L=D_{\log}f/f ,
\]
up to a projective linear identification, where \(f\) is the angular
product. In fact one may use the radial derivative divided by the height
as the first coordinate on that hyperplane. Translation of the angular
exponents shifts \(L\) by a constant. The map onto the graph is of
degree one by the source coordinate.

Next let \(A\) be the target hyperplane class on this angular graph.
We claim, also for additional globally generated divisor classes \(T_i\)
pulled back from the facet,
\[
 \int A^k \prod_{i=1}^{n-k} T_i
           = \sum_{\operatorname{codim} S=k}
                     \mu_S\int_S\prod_{i=1}^{n-k} T_i.               \tag{2}
\]
The case \(k=0\) is immediate. For \(k>0\), take the pole divisor of
\(L\). The same dimension argument now excludes **all** poles over the
boundary of the facet, where the source orbit has dimension at most
\(n-1\). With no vanishing parallel factor this log derivative is bounded.
Over the angular torus a pole divisor must dominate the product of a
codimension \(b\) flat with its projective normal target
\(\mathbb P^{b-1}\), again by dimensions.

At the generic point of this flat the maximal-order directions must
span rank \(b\), since otherwise the target would lie in one of finitely
many smaller subspaces. All vanishing logarithms therefore have the
same order. Blow up the smooth flat there. The center lies in the open
exceptional chart of directions where all these linear forms are nonzero.
For codimension one use the flat itself. On this chart the map extends
and its pole is simple. Its projective map on normal directions is given by
\[
                     z\longmapsto
                  \left[\sum_\beta \beta/\beta(z)\right].
\]
It has degree \(\mu_S\). Indeed this is the local homogeneous calculation
in [Counting sheets](RHO_ESCAPE_AND_DEGREE.md). The positive
multiplicities make the real logarithmic Hessian definite and a general
real right side has only real preimages, by pairing imaginary parts.
Affine scaling is unique by homogeneity. On a general affine slice the
solutions are the critical points on bounded chambers. The directions
are integral and hence real, even for arbitrary complex \(c_b\).

In particular the center on the blowup chart is its generic exceptional
point by dimension. The corresponding valuation is unique, is simple as
a pole, and actually occurs since the chart dominates the indicated
product at infinity. Equivalently its generic point maps to a divisor
point on the normalized graph and the two valuation rings coincide.
The pushed-forward pole cycle is thus
\(\sum_{S\text{ proper}}\mu_S[\bar S\times\mathbb P^{b-1}]\),
using each flat's own \(b\). Intersecting with the other \(k-1\)
hyperplanes selects exactly \(b=k\) and proves (2).
Applying (2) after the first section proves (1).

## 3. An enlarged system for arbitrary common shifts

Take a simple group of rank \(r\ge3\), ordinary labels \(l_i\), and
suppose all \(l_i+1\) are divisible by \(s\ge2\). Write the highest weight
as \(\lambda=s(\eta+\rho)-\rho\). The Weyl formula gives
\[
 \chi_\lambda=P R,\qquad
 P=\prod_{\alpha>0}(1+t^{-\alpha}+\cdots+t^{-(s-1)\alpha}),\qquad
 R=t^{(s-1)\rho}\chi_\eta(t^s).
\]
This positioning makes both factors honest Laurent polynomials even
on the effective lattice \(M=Q+\mathbb Z\lambda\), with \(Q\) the root
lattice. We can also work on the full weight lattice. Set \(H=H_0+H_R\)
from the two Newton polytopes. Use \(a_j,D\) now for the graph degrees
and target bundle of the **actual** gradient of \(\chi_\lambda\). Let
\(\widetilde a_j,\widetilde D\) denote the corresponding objects for
the enlarged system
\[
  1,\qquad
    t^u(P,D_{\log}P),\qquad u\in M\cap\operatorname{Newt}(R).
\]
It contains the original sections by the product rule. On a common graph
model \(\widetilde D-D\) is therefore effective. Both classes are nef.
With heights and facets from the full polytope, and flats from \(P\),
\[
 \boxed{\displaystyle
 a_j\ \le\ \widetilde a_j
   =\sum_\nu h_\nu \sum_{k=0}^{n-j}\binom{n-j}{k}
        \sum_{\operatorname{codim} S=k}\mu_S
                      \int_S H^j H_R^{\,n-j-k},
 \qquad 0\le j\le n .}                                              \tag{3}
\]

Indeed, in the first pole calculation the extra projective data are the
monomial system of \(R\), which is everywhere defined on the toric source
since the full polytope is the Minkowski sum. The scalar coordinate in
\((P,D_{\log}P)\) drops out at any vanishing factor. The same dimension
argument still gives just the ordinary facets with their full heights.
On each facet the projective target is the product embedding of the
angular log derivative graph coordinates with the monomial coordinates
of the residual facet. This pulls its hyperplane back to \(A+H_R\).
The angular graph with its source coordinate already determines this
additional map, so expansion and (2) give (3).
For \(\eta=0\), (1) shows equality in (3) even though the enlarged system
includes the scalar itself.

## 4. Quantitative strictness when the residual character is nonconstant

On a facet define \(C\) to be the sum of the classes of the common
walls
\[
               t^\alpha=\zeta,\qquad \zeta^s=1,\quad\zeta\ne1
\]
for retained positive roots \(\alpha\) forming a saturated pair in the
retained root lattice with **every other** retained positive root.
Each such binomial uses its own segment bundle on the facet. This is
globally generated since the full facet is a Minkowski sum with this
segment. Disconnected walls on a covering torus are taken in full.
In the simply laced case \(C=H_0\). In every type the shortest roots
of the retained system qualify. Indeed a root span cuts out a parabolic
system by taking the roots orthogonal to a general element of the
annihilator. Its root lattice is saturated by conjugacy to a subset of
simple roots. In rank two here the possibilities are
\(A_1^2,A_2,B_2\), and the only bad pair is the two long perpendicular
roots in \(B_2\).

For each \(0\le j\le r-3\),
\[
 \boxed{\displaystyle
    \widetilde a_j-a_j\ \ge\
        \sum_\nu h_\nu\int_{\mathrm{facet}\ \nu}
                    H^j H_R^{\,r-2-j} C .}                           \tag{4}
\]
For \(\eta\ne0\) the right side is **positive**, even using just one
suitable facet. In particular the enlarged bound on the number of sheets
is attained exactly at the pure characters. The remaining entries
\(a_{r-2},a_{r-1},a_r\) always equal the full volume by
[the base codimension argument](DEGREE_DEFICIT.md).

Here are the cycle details. Intersect each chosen wall with the residual
face polynomial using its own bundle \(H_R\). These divisors meet
properly and their maximal intersection components are in the open
angular torus generically. Indeed on any orbit meeting a wall, the
parallel segments still include its direction. The surviving residual
polynomial up to translation has positive coefficients, with exponent
differences in \(s\) times the lattice of parallel roots, since it
comes from the powered character. There is no cancellation when
imposing \(t^\alpha=\zeta\). More explicitly the retained parallel
root lattice is saturated within the full root lattice for the chosen
Weyl face, and \(\alpha\) is primitive there. Combining coincident
terms on the wall therefore adds equal phases. This applies on all
lifts to the actual orbit lattice. On a boundary orbit either divisor
may also be empty. This rules out a component confined to the boundary.

Likewise on the open facet, simultaneous equations of that wall
and any other nonparallel common wall impose two saturated root
conditions. Restriction of the residual polynomial on their intersection
is generically nonzero by the same phase argument. Parallel distinct
walls are disjoint there. Thus at each generic component \(S'\) of the
chosen wall times the residual divisor just **one** common factor
vanishes. The components counted for different walls and facets are
distinct.

Take a radial parameter \(x\) and the simple common factor \(U\) as
another coordinate there. The whole scalar is \(x^{-h_\nu} U B\)
times a unit, where \(B\) is the normalized residual function.
The original system has base there. Its localized base ideal is
contained in
\[
                       (x^{h_\nu},U,B)
\]
by the product rule. This parameter ideal in the regular local ring
of dimension three has multiplicity \(h_\nu m\), with
\(m=\operatorname{ord}_{S'}(B|_{x=U=0})\), by successive intersections.
Thus the original base multiplicity is at least \(h_\nu m\). The
enlarged system is free there. Its map on \(S'\) agrees, in projective
coordinates, with the residual monomial system, since the common factor
has nonzero derivative of fixed direction there. This map extends to
\(\bar S'\), with hyperplane class \(H_R\).

On a common graph put \(E=\widetilde D-D\). All summands in the
difference of the powers paired with \(H^j\) are nonnegative. Retain
\[
                      E H^j D^2\widetilde D^{\,r-3-j}.
\]
Use only the divisors of \(E\) over the generic \(S'\)'s just found.
There they are the full original exceptional cycle with its
multiplicities. Pushing that cycle with \(D^2\) to \(\bar S'\) gives
the localized Hilbert–Samuel multiplicity, by the blowup calculation in
[the deficit formula](DEGREE_DEFICIT.md). On those divisors the enlarged
target map agrees everywhere with the map factored through \(\bar S'\)
just described, since they agree generically. Summing gives (4).

Finally delete a leaf leaving a positive label of \(\eta\) in the
connected remaining diagram. Such a choice exists since a tree has at
least two leaves. The residual facet is full dimensional there by
irreducibility of the reflection action, so its monomial system on the
angular torus is finite onto its image. On a shortest-root wall the
residual has at least two exponent terms even after projection, by
full dimension and the no-cancellation argument. It has a nonempty
divisor there. Both \(H_R\) and \(H\) on each resulting \(\bar S'\)
therefore give generically finite morphisms onto their images. Their
displayed mixed degree is positive, for example by cutting successively
on the common finite open set. This proves strictness.

## 5. Evaluating every entry without enumerating torsion points

The formulas simplify in root coordinates. Write \(I\) for a deleted-node
Levi diagram, meaning the retained nodes. In its root space consider all
subspaces \(U\) spanned by rank \(k\) sets of roots. Count each subspace
once. Set \(\Psi=\Phi_I\cap U\), a parabolic subsystem. This includes
the empty subsystem. Write
\(\operatorname{pr}_U\) for projection modulo that span, with quotient
of the **root** lattice of \(I\). Use the [alcove formula](RHO_ESCAPE_AUDIT.md)
for the root-torus chamber count \(A_\Psi(s)\). Equivalently this
counts compact chambers for the walls \(t^\alpha\in\mu_s\setminus\{1\}\)
in \(\Psi\), with value one for the empty system. For a pure dual-scaled
product use its inherited string lengths in this same prescription.

In (1) or (3) use the following replacements together.

* Replace the codimension \(k\) flat sum by a sum over the \(U\)'s,
  with \(\mu_S\) replaced by \(A_\Psi(s)\). Compute the intersections
  from the projected facets under \(\operatorname{pr}_U\). Mixed
  volumes are normalized in the convention
  \(\operatorname{MV}(K,\ldots,K)=\dim(K_{\rm ambient})!\operatorname{vol}(K)\).
* Use the root-coordinate heights \(\langle\lambda,\omega_i^\vee\rangle\)
  when deleting \(i\), including the usual orbit factor
  \(|W|/|W_I|\). Multiply the whole answer by \([M:Q]\) **once**.

Indeed the lattice of \(\Psi\) is saturated. For fixed span the
rank-\(k\) flats on the root torus are exactly inverse images of the
full vertices of that subsystem's compact arrangement. Independence
of the active directions forces all vertex coordinates there to have
modulus one. Conversely the inverse image of each vertex is connected
and has that span of directions at a general point. The sum of the
central weights over vertices is the chamber count by the
[compact Euler argument](RHO_ESCAPE_AND_DEGREE.md).
The facet polytopes used in projection are integral after translating
by a vertex. Their bundles pull back along the finite toric angular cover.
If the primitive actual normal is \(c_i\omega_i^\vee\), the angular
cover has degree \([M:Q]/c_i\) by comparing the radial images of the
lattices. It is étale on the open orbit, so the summed projected
intersections acquire exactly that factor by the projection formula,
including on the closures. The primitive height restores \(c_i\).

**Exact periods.** For pure \(\lambda=(s-1)\rho\), each
\(a_j/[M:Q]\) is a degree \(r\) quasipolynomial in \(s\).
For \(0\le j\le n\) its least period is the product of the primes in
the highest-root marks of connected components of rank \(n-j\)
parabolic subsystems of the retained diagrams. Here one takes
components of **all** such subsystems, including disconnected ones.
The last volume entry \(a_r/[M:Q]\) is polynomial. Equivalently put
\(k=n-j\) and use these factors, multiplying all that apply.

| Prime | When it occurs |
|---|---|
| 2 | \(k\ge2\) in \(B,C,F_4\) |
| 2 | \(k\ge4\) in \(D,E\) |
| 3 | \(k\ge6\) in \(E\) |

To see this, all these projected \(j\)-volumes scale as
\((s-1)^j\) with positive coefficients. Each \(A_\Psi\) has leading
degree \(k\), with the affine diagram terms and gcd deletions in
[the period proof](RHO_ESCAPE_AUDIT.md). The same proof applies to
our positive sum over actual spans. At one candidate prime compare
the coprime pattern with divisibility by just this prime. At least one
term disappears since that mark occurs. The highest degree among
the deleted terms has common sign, determined by how many nodes were
selected in the product of affine sums. Thus the two constituent
polynomials differ. Both patterns occur infinitely often in one
residue class of any proposed period omitting the prime. Conversely
the affine formula gives the asserted upper period. For the table,
any subset of \(k\) simple nodes with \(k\le n\) occurs within some
deletion and all parabolic systems are conjugate to such subsets.
Use the marks in \(B_2,D_4,E_6\) and the remaining standard diagrams.
Multiplication by a varying effective index adds a factor two if
absent, since this index for \((s-1)\rho\) can only distinguish parity
and already changes the leading coefficient. For the pure dual-scaled
family all root-normalized entries are polynomial by the same alcove
result and multilinearity of projected zonotope volume.

## 6. In particular, the exact first loss

For \(j=r-3\), the difference \(a_r-a_j\) for a pure ordinary stretch
uses just the rank-two \(U\)'s. In the root-coordinate prescription
above, replace \(A_\Psi(s)\) by the following weights to get that
difference directly.

| \(\Psi\) | Weight |
|---|---:|
| \(A_1^2\) | \((s-1)^2\) |
| \(A_2\) | \((s-1)(4s-5)\) |
| \(B_2\) | \(10s^2-22s+12+[2\mid s]\) |

Indeed write the volume as the sum of heights times facet volumes
by pyramids from zero. In each facet expand two of the \(n\) factors
of the zonotope divisor as sums of segment classes. A pair from one
direction has zero intersection. Each ordered independent pair
contributes the determinant in its saturated rank-two subsystem times
the projected intersection, with string lengths accounted for. This
follows either by cutting with two generic binomials or by the zonotope
determinant formula. Thus at each span the volume coefficient is the
rank-two normalized zonotope volume. Subtract the corresponding chamber
count in (1). For the three rows the volumes are respectively \(2,6,14\)
times \((s-1)^2\), and the chamber counts are
\((s-1)^2,(s-1)(2s-1),4s^2-6s+2-[2\mid s]\).

There is a local check. At an angular rank-two flat with \(b\) passing
walls, the volume expansion counts \(b(b-1)\) ordered wall pairs there,
and the pole formula counts \(b-1\). Their difference is \((b-1)^2\).
In the generic completed local ring of the flat on the ambient toric
variety, the actual normalized scalar is a unit times the product \(P_b\)
of \(b\) distinct linear forms in two transverse logarithms \(u,v\).
The radial derivative of the scalar before normalization supplies a
unit times \(P_b\), as the pole height is nonzero. The base ideal is
therefore exactly
\[
              (x^{h_\nu},\partial_uP_b,\partial_vP_b)
\]
by Euler's identity. Its multiplicity is \(h_\nu(b-1)^2\), since
the two homogeneous derivatives are coprime. This also shows directly
that the table gives a **lower bound** for the first loss at arbitrary
common shifts, using the actual \(H\) and heights. There the localized
base ideal is contained in this same parameter ideal even if the
residual factor vanishes. One can further add the disjoint contribution
in (4), or directly use (3) and (4).

## 7. Independent checks, including a sharp nonpure bound

Run [the check file](tools/check_pure_stretch_first_loss.py) with
ordinary Python for local intersections, or with

```
sage -python tools/check_pure_stretch_first_loss.py --graphs
```

for the direct graph tests too. It first enumerates rank-two angular
intersections for every \(2\le s\le37\) on the \(2s\)-torsion grid.
This sees every crossing since the pair determinants divide two.
It compares polar weights and local length weights separately to the
volume and loss formulas.

The graph tests work at the prime 65,537. They compute the actual
quotient lengths in the torus and check the full Jacobian has no zero
there. Thus each reported simple solution count is also a
characteristic-zero generic lower bound, by lifting and varying the
coefficients. The theoretical upper counts come from the argument above.

* Take the product of
  \(f_b(x,y)=(1-x)(1-y)(1-bxy)/(xy)\) with \(f_1(z,t)\).
  For \(b=1,2\) the entire graph-degree sequences found are respectively
  \((24,96,216,216,216)\) and \((30,102,216,216,216)\).
  Indeed the polytope is a product of hexagons. Its twelve height-one
  facets each have an independent one-wall segment times three angular
  lines. The latter meet either in one triple or in three distinct double
  intersections, giving polar totals two or three. Their contributions
  to \(a_1\) have projected segment length one. Three further rank-two
  flats pair the independent wall with one angular line, each contributing
  projected length two. This gives exactly those entries by (1).
* For a genuine nonpure character use \(A_3\), labels \((3,1,1)\) on
  the effective torus, here the root torus. In inverse simple letters
  the shifted factor has \(s=2\), and the translated residual is
  \(1+x^2+(xy)^2+(xyz)^2\). In order of omitted node, the numbers of
  facets are \(4,6,4\), with heights \(3,3,2\).
  The respective angular intersections \(H_R^2\) are \(0,0,4\) and
  \(H_R H_0\) are \(0,2,6\), by the point, doubled segment and doubled
  unit simplex polytopes. The common rank-two polar weights are
  \(3,1,3\). Formula (3) therefore gives \(\widetilde a_0=278\),
  while (4) gives \(a_0\le278-84=194\). The two independent torus
  systems attain **both** numbers. For the enlarged system even just
  the four residual vertices suffice as multipliers. Thus (4) can be
  sharp beyond the pure family.

These formulas concern graph degrees. They give no automatic conclusion
about the permutation group on the sheets or the remaining net
translations in a central cover.
