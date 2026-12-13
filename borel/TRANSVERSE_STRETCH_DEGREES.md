# Exact degrees and inertia with a transverse residual character

The [mixed degree formula for products](PURE_STRETCH_FIRST_LOSS.md)
extends to nonproduct families. Here we obtain a stronger **universal**
upper bound for all common shifts, and equality together with the
affine escape orders whenever the residual passes a smoothness test.
This includes every shifted stretch of the symmetric or exterior
powers of the defining representation of \(SL_N\). For the symmetric
powers it gives a short classification of total central translations.
Moving centers of affine escape change some actual cycle lengths.

We use the same toric graph and arrangement arguments as in the linked
note, including the cited standard inputs there, along with Bertini and
the [meridian formula](GENERAL_ROTATION_FORMULA.md). The criteria,
calculations and applications below are project deductions.

## 1. The condition and the improved bound

Keep rank \(r\ge3\), \(n=r-1\), a common shift \(s\ge2\), and a scalar
\(P R\) as in §3 of the linked note. Thus \(P\) is the product of common
root strings and \(R\) is the translated powered residual character.
The same rules work if \(R\) is any Laurent polynomial on its polytope
with nonzero vertex coefficients. The full polytope has the Weyl fan.
Use the actual angular lattice for each oriented facet \(\nu\), its
primitive height \(h=h_\nu\) and the common angular flats \(S\) with
weights \(\mu_S\). Include the whole torus with weight one. Write \(H_R\)
for the residual polytope bundle, \(H\) for the full one, and integrate
over the closures of the indicated flats.

**Condition T.** On each proper face take the residual face polynomial
up to translation. Use the parallel common binomials as the arrangement
on that open orbit. On every flat there, including the whole orbit,
the residual restriction is either nowhere zero or cuts a smooth
proper divisor with its actual equation. Thus on a point flat it must
be nonzero. No condition on the residual hypersurface in the big
open torus is needed.

For actual character seeds this condition has a short equivalent.
Either the seed is zero or its own map has **full polytope degree**,
in the sense of the
[face criterion](FACE_NONDEGENERACY_CLASSIFICATION.md). Indeed
nonzero seed polytopes have full rank. Each proper seed face occurs
on some proper Weyl face, and pulling back by powering and discarding
a monomial preserves smoothness of its zero. Conversely smoothness
there before imposing the walls already suffices. At a passing
root wall the powered root value is one. Its reflection preserves
the seed face. After translation the reflection equation can acquire
a monomial multiplier, whose exponent is a multiple of this root,
so the multiplier equals one there. At a zero, differentiation shows
the residual log derivative is fixed by each passing reflection,
exactly as in [stretched vertex separation](STRETCHED_VERTEX_SEPARATION.md).
It is therefore perpendicular to the real common root span. A nonzero
such vector stays nonzero on restriction to the flat. Thus, for
example, the [E6 list](E6_FULL_VOLUME.md) and
[E7 and E8 lists](E78_FULL_VOLUME.md) give all the transverse seeds
in those types. The same argument and degree proof work for dual-scaled
stretches with the transformed powers and their own angular arrangements.

For \(0\le j\le n\), the graph mixed degree \(a_j=H^jD^{r-j}\) of the
original additive gradient satisfies
\[
 \boxed{\displaystyle
 a_j\ \le\ \sum_\nu h_\nu\sum_{k=0}^{n-j}
       \sum_{\operatorname{codim} S=k}\mu_S
                   \int_S H^j H_R^{\,n-j-k}.}                       \tag{1}
\]
Under T this is equality. In comparison with the enlarged graph
bound, **all binomial coefficients disappear**. The same grouped
root-lattice projection rule in §5 of the linked note evaluates (1).
In particular \(a_0\) is the number of sheets. As always \(a_r\)
is the normalized volume.

### Proof under T

Use the two successive sections at infinity in the product proof.
At a generic orbit point belonging to a flat of codimension \(k\) and
to the residual divisor if \(\delta=1\), put \(c=k+\delta\).
Take the minimal flat and use \(\delta=0\) off the residual. These
\(c\) normal coordinates are independent by T, using local logarithms
of \(k\) independent common factors and, when needed, the **whole**
normalized residual for the last coordinate. The same applies on any
boundary orbit. In detail at a nonclosed orbit use a vertex monomial
to normalize, so that differentiation of regular terms in radial log
directions restricts to zero there. At a singular toric point one can
equivalently work with monomials along a parametrized arc. Each
nonparallel remaining monomial has strictly positive relative order
and its log derivatives still do. The residual conormal in the
orbit is its log derivative on its zero, nonzero modulo the common
span. Hence all the active log differentials at the limit are the
common linear forms and possibly this additional independent one.

The maximal-order argument still applies. When factors vanish, the
target direction at a pole belongs to the projective span of the
maximal-order conormals. In their leading sum the common terms cannot
cancel by pairing with their common displacement vector, and an
additional maximal residual term is independent. The span now varies
with the source. The dimension bound is unchanged, since over a
given point its dimension is \(c-1\), and the point ranges over
dimension at most \(\dim(\text{orbit})-c\). Thus the first pole
section consists of facets with multiplicities \(h\) and gives the
angular graph of \(D_{\log}(P_\nu R_\nu)/(P_\nu R_\nu)\) there,
with \(P_\nu,R_\nu\) the respective face functions.

On that angular graph the same argument excludes pole components
over the toric boundary. Over the open angular torus the pole cycle
again pushes to the projective spaces of normal target directions
with multiplicity \(\mu_S\). Indeed for an absolutely general point
of such a projective fiber all \(c\) normal orders must agree, by
the dimension bound for smaller spans. Blowing up the smooth center
at its generic point gives the simple pole and the normal polar map,
exactly as in the product case. Including an independent residual
coordinate in the linear arrangement preserves the absolute
characteristic constant. For \(\delta=0\) this is the original
product with a fixed projective space. For \(\delta=1\) the center
runs over the divisor \(R_\nu|_S=0\).

Here is the compactification detail for that moving projective
family. The section \(R_\nu\) on \(\bar S\) has no boundary divisor
in its zero. Indeed after normalization of \(\bar S\) the boundary
orbits map onto translates of subtori in the corresponding smaller
toric orbits, there given by the same parallel active equations
up to connected component. To see the dimension assertion directly,
each equation defining \(S\) has fixed nonzero finite monomial value
on it. The ambient fan refines the fan of its segment, so a limiting
orbit must keep that segment parallel. Its cone is contained in
the annihilator of the common span. Orbit intersection is then
exactly a connected component of these retained equations, as follows
by restricting the orbit characters to the subtorus of \(S\).
Equivalently the normalizations of the translates have the restricted
fan. Condition T on the smaller face excludes identical vanishing
on such a component. It also gives a log derivative nonzero modulo
the \(k\) fixed conormals at every residual zero on the closure.
For this last assertion use face polynomials in a local monomial
trivialization. On the zero, changing a trivialization only scales
the derivative, and the tangent log derivatives are the smaller
orbit derivatives. At a point of further common walls, independence
modulo their larger span suffices.

Consequently on the closure of the residual divisor the conormals
form the subbundle
\[
                   \mathcal O^k\oplus\mathcal O(-H_R)
\]
of the constant target bundle. The last line comes from the vector
of log derivatives, which are sections of \(H_R\). Its projective
bundle of **lines** therefore gives exactly the closure of the
moving family, also taking components separately or normalizing if
necessary. With \(\xi\) its hyperplane class, the push of
\(\xi^{k+\ell}\) is \(H_R^\ell\) for \(\ell\ge0\), and smaller
powers push to zero. This follows immediately from the projective
bundle relation.

Set \(p=n-j\). For \(p>0\) we are intersecting that angular pole with
\(p-1\) more target hyperplanes and \(j\) source hyperplanes.
The fixed family contributes only for \(k=p\). The moving family
contributes for \(k<p\), giving \(H^j H_R^{p-k}\) on \(\bar S\),
including the one copy of \(H_R\) for the residual divisor.
The case \(p=0\) is simply the facet volume. This proves (1)
under T.

Finally vary the coefficients of the residual, keeping its polytope.
Generic coefficients satisfy T by Bertini on the finite list of
smooth flats in all open proper orbits. The restricted systems are
basepoint free since each has a vertex monomial. For a special
residual, general mixed sections meet the graph in simple points
of the open torus if there are any, by general position and
characteristic zero. The graph boundary has smaller dimension
and is avoided. Each such solution persists when varying the
residual and the sections. The special count is thus bounded by
the generic one. This proves (1) in full generality.

## 2. Which points escape under T

Assume the gradient is dominant. This holds for the nontrivial
irreducibles here by the trace form, or from (1) with equality.
Only facet-normal affine walls occur. For each orientation and flat
on its facet, form the following entries. Each entry has a center
\(Z\), count \(M_Z\), number \(b\) of passing factors including
any residual factor, normal rank \(c\), and positive integer or
infinite order \(\ell\).

* For a common vertex take \(Z=S\), \(M_Z=\mu_S\),
  \(c=n\), \(\ell=\infty\). Count all passing binomials for \(b\).
* For \(1\le k=\operatorname{codim}S<n\), use each irreducible
  component \(Z\) of the residual divisor on \(S\).
  Set \(M_Z=\mu_S\int_Z H_R^{\dim Z}\), using the closure.
  Put \(c=k+1\), and \(b=1+\#\{\text{common walls containing }S\}\).
  In a facet chart with primitive radial parameter \(x\) tending to
  zero, normalize \(R\) by a vertex monomial and restrict the
  angular letters to \(Z\). Take \(\ell\) to be the order of this
  expression in \(x\) at a generic point of \(Z\), possibly infinity.
  Fix a torus splitting for this chart. The restriction uses the
  same angular letters throughout the calculation.

Zero counts are discarded. Put \(g=\gcd(h,b-1)\). Above a generic
wall value each entry contributes
\[
 \boxed{\displaystyle
   M_Z g\ \text{cycles of length }\
     e=\frac{\min(h,(b-1)\ell)}{g},
   \qquad \operatorname{ord}(t)=-\frac{b-1}{g}\nu
       \quad\text{on each cycle}.}                                   \tag{2}
\]
These are normalized torus order vectors for one return around the
cycle. At a shared hyperplane include both orientations. In particular
the total positive order in this orientation is
\[
                      E(-\nu)=\sum_Z (b-1)M_Z.                        \tag{3}
\]
It is independent of the radial motion. Formula (3) with the
[translation test](GENERAL_ROTATION_FORMULA.md) determines all
ordered totals over effective sheets. The coordinate \(x\) can be
changed by a unit in the splitting. A different angular splitting
at the same radial ray differs only by monomial changes of basis
on the intrinsic lattice of angular characters. Thus \(\ell\)
as used here is well defined.

### Proof of necessity and the branch count

At a generic affine divisorial escape take arcs from general inverse
points. If no factor vanishes, the radial gradient diverges. Otherwise
the nonzero target limit lies in the **linear** span of the maximal
normal directions by the same leading log argument. The possible
source and target pairs now have dimension at most the orbit dimension.
Thus the orbit must be a facet, the target is in its angular hyperplane,
the center must be general on its stratum, and the maximal directions
must span all \(c\) normals. All passing factors then have the same
positive order. Additional factors at the center are already counted
by taking the minimal flat. If the number \(b\) of passing factors
were one, a nonzero angular derivative would still diverge. Hence
\(b\ge2\).

Only two possibilities remain. With no residual zero the fixed
angular span must be the full one, giving a common vertex. With
a residual zero but no common wall we would have \(b=1\).
With both we get the moving case above. Its projective normal
family has dimension \(n-1\), and by the projective bundle argument
its degree over the angular projective target equals
\(\int_Z H_R^{\dim Z}\), possibly zero. This counts center points
for a general direction, each simple by separability. At each
there are \(\mu_S\) projective normal inverse points, also simple.
Thus \(M_Z\) counts the relevant projective choices. Every facet
has common vertices, so every indicated wall really occurs.

Fix a general angular target vector \(v\) and solve along the radial
parameter. Use coordinates consisting of the \(c\) normal variables
\(u\) as above and the tangential coordinates \(p\) along the
center. The normal variables include the whole moving residual
when present. The scalar has the exact expression
\(x^{-h} U(x,u,p)P_b(u)\), with \(U\) a unit and \(P_b\) homogeneous
of degree \(b\), including the last linear factor in the moving
case. The nonzero finite angular target forces the scaling
\[
             x=w^{(b-1)/g},\qquad u=w^{h/g}z.
\]
The angular gradient equations become regular after substitution.
At \(w=0\) they prescribe the projective normal map at \(p,z\)
followed by the affine scale of a degree \(b-1\) derivative, with
a nonzero unit multiplier. Hence there are \(b-1\) simple affine
scales per projective choice. The equations solve uniquely in
\(p,z\) near each by the implicit function theorem. Replacing \(w\)
by a \((b-1)/g\)-th root-of-unity multiple acts freely on the scales
since the exponents are relatively prime. This gives exactly \(g\)
normalized branches of the angular equations per projective choice.
The parameter is primitive since the orders of \(x\) and the
nonzero normal displacements are relatively prime. Their torus
order vector is as in (2).

To find the actual wall return one must take the radial derivative
at **fixed original angular letters**. In the unmoving common vertex
case its leading term is \(-h\) times the scalar of order \(h/g\).
In the moving case write the scalar as the product of a unit,
\(x^{-h}\), the common linear factors and the normalized residual
\(B(x,t)\). In the radial target the factor multiplying the unit,
the power and the common factors is
\[
                    (-h+O(x))B+x\partial_x B .
\]
All preceding factors together have order zero. With \(B_0=B(0,t)\)
and angular common displacements \(u'\), all coefficients
\(B_j,\ 0<j<\ell\), belong locally to \((u',B_0)\).
Consequently \(B_0\) along the branch has order at least
\(\min(h,(b-1)\ell)/g\), by solving for it from
\(B=B_0+O(x)(B_0,u')+O(x^\ell)\).
The leading candidates for the displayed factor are therefore
\(-hB\) and \(\ell x^\ell B_\ell|_Z\) when the latter is present.
At equal orders they do not cancel for a general angular target.
Scaling that target changes the affine normal scale and the leading
value of \(B\), leaving the center and \(B_\ell|_Z\) unchanged.
This proves the asserted order \(e\), which is the ramification
index on the transverse disk. In particular simply using \(h/g\)
at moving centers could overcount escaping sheets.

### A derivative check

On a general affine line the interior ramification with multiplicities
has degree
\[
             r a_0+\sum_{\nu,Z}
                      M_Z\big(c h-\min(h,(b-1)\ell)\big).             \tag{4}
\]
Indeed compute the norm of the logarithmic gradient Jacobian as in the
[product argument](RHO_ESCAPE_AND_DEGREE.md). At general infinity
all contributions are ordinary facets by the first section proof.
There the angular ratio inverse is simple, the radial leading power
is nonzero, and the Jacobian has pole order \(r\) in target units.
At affine escape, with \(x\) fixed the angular Jacobian has pole
order \(ch/g\) in \(w\). This follows by changing its columns to
the \(c\) scaled normal variables \(z\) and the free \(p\) above,
where the limiting matrix is invertible. The remaining determinant
factor by elimination is the derivative of the radial target in
\(\log x\) at fixed angular target, of order \(e\). The pole order
is their difference. The remaining divisorial contributions come
from torus points, where the Jacobian measures ordinary ramification
by local finiteness and characteristic zero at a generic divisor.
Balancing poles and zeros gives (4). This is a count with
multiplicity, independent of any simple-branch theorem.

## 3. Two infinite type A families satisfying T

For \(SL_N\), take \(s\ge2\) and
\[
 \lambda=s(\eta+\rho)-\rho,\qquad
 \eta=d\omega_1,\ d\omega_{N-1}\quad(d>0),\qquad
       \text{or}\qquad \eta=\omega_a\quad(1\le a<N).
\]
Then **all** the equalities and cycle counts apply. For a symmetric
power the residual face uses the complete homogeneous function \(h_d\)
in the highest tied block, up to a monomial. The dual follows by
inversion. For an exterior power the residual face uses an elementary
function \(e_j\) in the possibly partially filled block, with a
monomial if there is no such block. This follows by maximizing the
ordinary monomial weights. On any common angular flat, powering
identifies letters in classes since type A roots are ratios of
letters. No other constraints arise in a block, up to a common
scalar and finite torus covers. One may for instance use a vertex
translation and pass to independent letters before taking homogeneous
quotients. The torus maps used here are smooth in characteristic
zero. It suffices to check that the homogeneous functions have no
critical zero on repeated nonzero letters with arbitrary positive
multiplicities.

Here is a direct proof. At the proposed zero let \(z_1,\dots,z_q\)
be the distinct letters and \(m_i\) their total multiplicities.
It suffices to differentiate even along simultaneous changes in
each equal group. Up to nonzero scalars the partial derivatives of
the coefficient of \(t^j\) in \(F(t)\) below are
\([t^{j-1}]F(t)/(1-\alpha_i t)\), where
\[
 \begin{array}{c|c|c}
  &\alpha_i&F(t)\\ \hline
  h_j& z_i&\prod_i(1-\alpha_i t)^{-m_i}\\
  e_j&-z_i&\prod_i(1-\alpha_i t)^{m_i}
 \end{array}
\]
by the elementary generating functions. Vanishing makes the
coefficients of \(B=F/\prod_i(1-\alpha_i t)\) at positions
\(j-q,\ldots,j-1\) all zero, since the complementary degree
\(q-1\) products form a polynomial basis by evaluation at the
reciprocal roots. If this includes position zero we are done.
Otherwise put \(D_0=\prod_i(1-\alpha_i t)\) and write \(d_0\)
for the sum of the exponents in \(B\), possibly negative.
Use
\(D_0 B'=(D_0 B'/B)B\), with the parenthetic polynomial of
degree at most \(q-1\). In degree \(m+q-1\) the coefficient
multiplying \(B_m\) after subtraction is
\((m-d_0)[t^q]D_0\), and only the next \(q\) coefficients can
also occur. In the complete case \(d_0<0\), so backward recursion
contradicts \(B_0=1\). In the elementary case take
\(j\le\sum_i m_i\). Then \(j-q\le d_0\) and the same backward
recursion from the zero block never encounters \(m=d_0\).
Constant or monomial faces pose no restriction. This proves T,
including every smaller orbit.

For the resulting central translation groups, including an
unbounded family, see [the separate total theorem](UNBOUNDED_CENTRAL_TOTAL.md),
the [odd realization result](ODD_CYCLIC_REALIZATION.md) and
[two-primary examples](TWO_PRIMARY_TOTAL.md).

**The moving order here is explicit.** In these type A families
every moving entry of positive count has
\(\ell=s c_i\), where \(c_i\omega_i^\vee\) is the primitive facet
normal for deletion \(i\). Indeed the projected residual polytope
must have full dimension on the underlying flat, since otherwise
the top power of \(H_R\) there is zero. Hence the passive block
must be a single cell. All its powered letters are then equal.
The first radial layer of the powered residual appears at order
\(s c_i\). Moving one box from the upper block to the lower block
shows its coefficient, up to a monomial and a nonzero scalar, is
the adjacent function on the active letters. For a row this is
\(h_{d-1}\) adjacent to \(h_d\). For an exterior block it is
\(e_{d-1}\) if the active block comes first, and \(e_{d+1}\)
if the active block comes second. In the latter case interchange
the two consecutive functions with the reversed indices on
inverse letters by complementation. The passive sum or inverse
sum giving the scalar is nonzero by the powered equality.

Two such consecutive functions on repeated letters have no common
torus divisor. For decreasing the index, the derivative
\(\sum\partial_{z_j}\) translating all letters together sends
the higher function to a positive integer multiple of the lower
one. This follows before identifying repeated letters by counting
monomials. The higher function is squarefree on the torus as just
proved. A shared nonmonomial irreducible factor would therefore
divide its own translation derivative and so be killed by it.
But that homogeneous factor would then vanish at all equal letters,
impossible by positivity at one. Passing to powers and smooth
torus covers preserves absence of common divisors. Thus the first
radial coefficient is nonzero at a generic point of each contributing
center. Dual rows follow by inversion. This supplies the order in
(2) even for high-dimensional moving centers.

## 4. A check where radial motion really changes the count

Take \(A_3\) with labels \((3,1,1)\), \(s=2\) and
\(\eta=\omega_1\). Use the root lattice, which is effective.
The actual degree 194 was independently checked in
[the mixed degree tests](PURE_STRETCH_FIRST_LOSS.md).
For the three deletions respectively the facet numbers are
\(4,6,4\) and the heights \(3,3,2\). Their common vertices
all have two passing walls, contributing \(3,1,3\) ordinary
vertices per facet. For moving centers there can only be one
passing common wall. Its intersections with the residual face
give \(0,2,6\) moving centers respectively by the same facet
intersections used in the degree check. For the middle deletion
the residual expression in inverse root letters is
\(1+x_1^2+(x_1x_2)^2+(x_1x_2x_3)^2\), with radial letter \(x_2\).
The centers satisfy \(x_1^2=-1,\ x_3=-1\), so \(\ell=2\)
and their cycles have length two instead of three. For the last
deletion the last term gives \(\ell=2\) and cycle length two.

Thus the sums of positive orders per facet are \(3,3,9\). The
number of escaping sheets summed over walls is
\(4\cdot9+6\cdot7+4\cdot18=150\). Equation (4) gives
\(3\cdot194+2\cdot162-150=756\) for interior ramification.
The [independent derivative test](tools/check_transverse_stretch_degrees.py)
intersects the actual logarithmic Jacobian with two target
hyperplanes in the source torus over the prime 65,537. It obtains
length 756 and verifies simplicity, giving the matching lower bound
by lifting. Ignoring radial motion would have predicted only 744.
