# Alternative derivation of the wall generators in the cyclic realization

The arithmetic in [the odd cyclic realization](ODD_CYCLIC_REALIZATION.md)
depends on the **weighted** affine orders of stretched columns.
Here is another route to those integers. It computes an intersection
length before splitting branches and uses the projected residual
hypersurface directly for the moving directions. In particular the
realization proof need not assume any proposed formula for lengths
of the inertia cycles, nor any of the mixed degree bounds.

This is an internal alternative argument. It shares the usual
projective normal count for a central real arrangement, the
residue principle for escape, and the previous project inputs on
the effective group and lifting. For those references see
[the transverse note](TRANSVERSE_STRETCH_DEGREES.md) and
[the total theorem](UNBOUNDED_CENTRAL_TOTAL.md).

## 1. What has to be counted

A general torus inverse moving to an affine divisor with nonzero
source order has a limiting proper exposed face. At a fixed orbit
point normalize the scalar by a leading monomial. For a stretched
column its zeros there consist of common root walls, possibly with
one additional equation coming from the powered column.
The latter is independent of all the passing common walls.
Indeed powered common letters agree, and by reflection the
derivative of a vanishing residual is perpendicular to every
passing root. It is nonzero. One direct check for the elementary
symmetric polynomial \(e_d\) is as follows. At a point with
distinct nonzero letter values \(z_j\) of multiplicities \(m_j\),
vanishing of its ordinary derivatives would force
\[
          \prod_{j=1}^q(1+z_j x)^{m_j-1}
\]
to have \(q\) consecutive zero coefficients from \(d-q\) to \(d-1\),
by taking linear combinations of the derivatives deleting each
distinct letter in turn. The complementary products of \(q-1\)
distinct linear factors are a basis. This is impossible for
\(1\le d\le\sum m_j\), by the order-\(q\) coefficient recursion
from the logarithmic derivative as detailed in the transverse note.
The elementary function and monomials exhaust the proper column
faces. This reasoning also handles every smaller exposed face.
The same argument applies to a stretched row with its corresponding
smoothness proof.

Suppose the passing factors, counted with this one extra factor
if present, have normal rank \(c\). Without passing factors,
pairing the target with the exposing order gives a pole. With
them the possible nonzero limiting affine targets are in their
linear normal span. In fact the terms of \(D_{\log}\chi/\chi\)
of largest pole order are inverse linear logarithms times their
normals and possibly one inverse residual times its independent
normal. For common terms the leading coefficients are evaluations
of the linear forms on one angular displacement, and pairing back
with this displacement gives the number of those terms. Thus
cancellation does not erase the leading vector. These orders
may be taken on a general inverse arc, away from the scalar zero.

Dimension now forces three conclusions. The maximum dimension
of source point plus target is \(\dim(\text{orbit})-c+c\).
To cover a divisor one must be on a facet. The center must be
generic in its stratum of passing equations, and the leading
normals must span the full normal rank. Consequently all passing
factors have the **same** order. Indeed the largest common terms
must span every passing common form and the independent residual
must also be leading when present. The source order is along
the primitive facet normal with the sign of escape. The limiting
target is angular, in its perpendicular hyperplane.

## 2. Length at a facet without normalizing separate branches

Let \(x\) be a primitive toric radial parameter, \(h\) the height,
and \(\beta\) an absolutely general angular vector. We fix the
angular gradient equal to \(\beta\). This is a general line
transverse to the affine wall. At a generic possible center,
use angular normal coordinates \(u\) of size \(c\), together with
position coordinates \(p\) along the center. Independent common
logarithms give the first normal coordinates. Include as the last
one the full normalized residual if it vanishes. This change is
regular in a formal or analytic chart, using \(x\) as well.
The scalar is exactly
\[
                         x^{-h} U P_b(u)
\]
where \(U\) is a unit, \(P_b\) is a degree-\(b\) product of linear
forms, and \(b\) counts all passing equations. The case \(b=1\)
is excluded by the nonzero angular derivative. Blow up \(u=0\),
writing \(u=\tau z\) with one component of \(z\) fixed to one.
By the common-order conclusion every contributing center is on
a chart with \(P_b(z)\ne0\).

After clearing \(x^h\), the fixed angular equations are
\[
                    \tau^{b-1} L(z,p,x,\tau)=x^h\beta.
\]
The projective equations \([L]=[\beta]\) at \(x=\tau=0\)
are the ordinary polar map on the normal coordinates embedded
in the angular cotangent space at \(p\). They have only simple
inverse points for general \(\beta\), or none. Indeed the
source of this projective map has the target dimension, and
characteristic zero gives generic separability. We count these
choices below. Thus the projective equations eliminate all
of \(z,p\), by the implicit function theorem. The actual remaining
curve equation is
\[
                     x^h=\tau^{b-1} V(x,\tau)
\]
with \(V\) a unit. This germ is reduced, for instance by taking
a root of the unit and changing \(\tau\). It has no component in
either axis.

The radial target extends on this curve and tends to zero.
Indeed \(x^{-h}\tau^{b-1}\) is now a unit, the undifferentiated
product contributes one more \(\tau\), and differentiating the
moving residual radially contributes a term divisible by \(x\).
A whole branch cannot map to that single limiting value for
general \(\beta\), since a dominant generically finite map has
positive-dimensional fibers only over a set of codimension at
least two by dimension of inverse images. Thus the local equation
counts genuine inverse points. Its intersection length with
\(x=0\) is \(b-1\). This length equals the sum of the orders of
\(x\) on the normalized curve, counting all the geometric points
over a general wall value. By the usual transverse-line
interpretation this includes residue degrees. There is **no**
extra multiplier for ramification of the radial target. The
derivation tracks neither the first radial deformation order
nor the individual return lengths.

## 3. Counting projective choices directly

Without residual vanishing the normal span is fixed, so it can
contain a general angular direction only at a common vertex.
There are \(\mu\) projective choices by the
[central arrangement computation](RHO_ESCAPE_AND_DEGREE.md).
It counts the projective polar degree with the actual multiplicities.

With residual vanishing let \(S\) be the underlying common flat,
of dimension \(j>0\), taken at first on the root angular torus.
On \(S\) consider the residual restriction \(f\) and its
projected polytope \(K\) in cell coordinates. The component of
\(\beta\) on this flat must be proportional to \(D_{\log}f\)
on \(f=0\). If \(K\) has smaller dimension than \(j\) the
derivative there belongs to a fixed proper subspace and there
are no choices. Otherwise impose \(f=0\) together with its
\(j-1\) log derivatives in a basis of the kernel of
\(\beta|_S\). Add general multiples of \(f\) to these derivatives
to keep every vertex term. This is a system of \(j\) sections
of the polytope bundle.

There are no roots on the smaller toric orbits in this system.
Indeed each proper face of the projected residual is obtained
by exposing with a functional on the flat, which may be lifted
constant on the cells. On an exterior column this fills whole
cells of higher priority and uses an elementary function in
the possibly partly filled tied group. Equal powered letters
in its cells give positive multiplicities and no coefficient
cancellation after monomial translation. Thus its zero has
nonzero log derivative as above, also on restriction to the
cells, and that derivative is parallel to the face span on
the zero. A general \(\beta|_S\) belongs to none of those proper
spans. The same check works for the row simplex. This is also
the standard Newton nondegeneracy test for the displayed system.

It follows by toric intersection that the number of centers is
the normalized volume of \(K\). Indeed the intersection is proper
by genericity of the direction on a smooth hypersurface of
dimension \(j-1\), and has that degree, including when \(j=1\).
No center lies on a further common wall. Its occurrence would
require a general direction in the image of a smaller-dimensional
proper subvariety of this hypersurface. The properness here uses
the same noncancellation on any further flat. For each center
the extra independent linear factor in \(P_b\) leaves the
normal polar degree \(\mu\) unchanged. This proves the projected
volume times \(\mu\) rule directly.

On the actual angular cover each base choice lifts with its full
angular index. In fact all the normalized residual and common
equations just used descend up to monomial units. Multiplying
by the primitive normal gives precisely the single lattice
factor \([M:Q]\) after passage to root coordinates. This recovers
formula (1) of [the total theorem](UNBOUNDED_CENTRAL_TOTAL.md)
and then its generators (2) by the norm formula.

## 4. Arithmetic safeguards

The [integer checker](tools/check_unbounded_central_total.py)
crosses between direct connected-edge sums, section volumes by
lattice-point differences, and Stirling calculations. The
[modular checker](tools/check_odd_cyclic_realization.py) goes
through every proposed prime of a prescribed kernel with full
orientation sums evaluated directly modulo prime powers.
Containment for **every** wall comes from the exact integral
stretch factor, separately from the sampled wall attaining each
prescribed valuation.

Two possible mistakes would change the group. A factor from the
effective lattice must not be inserted twice after passing to
root coordinates. Also a reduction to polynomial functions on
a finite field would lose the linear coefficient used for
positive valuations. The congruence in §2 of the odd realization
is in the polynomial ring before any evaluation or derivative
period reduction. The proof uses period reduction only for unit
values later. I find both steps consistent. This audit establishes
the orientation calculation independently of the radial
cycle-length analysis. It does not reprove all prior determinant
irreducibility and conical inertia results used for the rest of
the group.
