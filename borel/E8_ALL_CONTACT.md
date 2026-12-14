# No tangent competing limit at mixed E8 vertices

## A restriction on any second actual critical inverse

Use [the mixed E8 vertex branch](E8_ALL_BRANCH.md), §1, over
the complex numbers, with all the notation there. The potential
is the irreducible character by the [Springer torus formula](https://arxiv.org/abs/1701.01538).
All comparisons below are project deductions. We use the
[critical prime](E8_ALL_VERTEX.md) before imposing a radial
level. Its leading factor is \(K_0\). On the chosen level
\(x^\lambda=1\) write
\[
 U=\sum_{\gamma\in\Gamma}x^\gamma,\quad W=DU,\quad M=D^2U,
 \qquad v=M^{-1}\lambda,\qquad
 \lambda(v)=0,\quad W(v)=H .
\]
Here and below \(D\) is logarithmic. The last identity follows
from \(M\ell=W\). The projective direction of \(v\) is general
in \(\mathbb P(\lambda^\perp)\), as also follows from §2 below.

Move the selected fold out to the vertex in its positive
chart. Compare any other actual critical inverse on the same
branch, allowing any generic ramification index. Over a finite
extension of the branch parameter field write
\[
 \epsilon^H F=\lambda-\epsilon Y+O(\epsilon^2),\qquad
 Y=W\bmod\lambda,\qquad t'=\epsilon^{-p}(u+o(1)).
 \tag{1}
\]
Choose a fixed complement to specify \(Y\). The six angular
parameters are general on the leading branch. The vector
\(p\) is in the original frame, and \(u\) consists of
nonzero leading units. Write \(T_u\) for the log tangent of
the image of \(u\), at its generic point.

**Theorem.** For every mixed support, with no size or gap
condition on the positive integral labels, such a competitor
must satisfy
\[
                         v\notin T_u .
\]
In fact the signed basis argument of §§2–3 excludes a
positive-dimensional constant projected gradient fiber on
any limiting linear subspace of the indicated kind, except
for support \(78\). There closedness of the actual logarithmic
differentials gives the obstruction in §4. The other 224
mixed supports do not need that last argument.

Section 6 deduces that the projected leading branch has no
line through a general point and forces the full angular
Hessian conditions on any competitor. Section 7 excludes
all competing vertices. The [strict arrival theorem](E8_ALL_CONTACT_GAP.md)
uses the same arguments with an independent plane obstruction
to exclude every competing face with a gap and every last
arrival at the maximal allowable cost. The [second derivation](E8_ALL_CONTACT_REVIEW.md)
gives independent root and inverse-series checks.
The [triple-zero theorem](E8_ALL_CONTACT_TRIPLE.md) further
bounds the competing angular rank at either height by four.

The theorem excludes one of the alternatives in the
[E7 contact comparison](E7_ALL_LOCAL.md), §8, here in E8.
It does **not** exclude all other critical inverses. In
particular the condition \(v\notin T_u\) still allows a
constant leading unit. The distinction between one fold
of the leading map and one actual critical inverse remains.

## 1. The differential and the dimension

The common moving normal \(v_\epsilon=v+O(\epsilon)\)
is killed by the Hessian at the competitor. Indeed the
differential on each dominating critical divisor has rank
seven there at its generic point by separability. The full
differential has the same rank and image. This is the
tangent hyperplane to the common branch. The normal
specializes as stated by the simple vertex fold, or directly
by expanding its Hessian in (1). The comparison can be made
over a finite extension in (1) since we are over the generic
branch and the moving parameters are dominant.

Write \(d\) for differentiation in the six parameters with
\(\epsilon\) fixed. We have
\[
 \lambda\cdot d\log u=0,\qquad
                  \sum_j dW_j\wedge d\log u_j=0 .                 \tag{2}
\]
Use a lattice basis for the paired coordinates. For the first
identity put \(G=\epsilon^H\chi_\lambda(t')\), use a dot for
\(\epsilon\partial_\epsilon\), and apply the chain rule
\[
                 \dot G-HG=(\epsilon^HF)\cdot(-p+o(1)).
\]
There are no negative powers in \(G\), and its constant
coefficient is \(\lambda(p)/H\), independent of the six
parameters. Comparing \(dG=(\epsilon^HF)\cdot d\log t'\)
in degree zero gives the first identity. Taking the exterior
derivative and comparing in degree one gives the second,
using the first identity to discard the lift ambiguity
of \(Y\). Rational powers cause no change after a finite
parameter extension.

Write \(d_0=\dim T_u\). Under the proposed tangency we
always have \(d_0\le5\).

* Let \(h'\ge H\) be the exposed height at \(p\). If
  \(h'>H\), the exposed polynomial \(\psi\) has
  \(\psi(u)=D\psi(u)=0\) by the gradient equation and Euler
  homogeneity. It is reduced since every edge string has
  simple zeros. Indeed a repeated factor would contribute a
  repeated factor on some edge. Thus \(d_0\le6\).
  If equality holds, \(u^\lambda\) is constant by (2), and
  restricting \(\psi\) to the corresponding connected
  monomial level gives a hypersurface of singular zeros.
  The root-plane argument below excludes this under
  tangency.
* If \(h'=H\) and the exposed face has positive dimension,
  the condition \(D\psi\in\mathbb C^\times\lambda\) has
  codimension at least two for faces of dimension at least
  two. This is the [face lemma](ONE_WALL_SINGLE_FOLD.md),
  §3. Its proof there uses only complete edge strings, a
  single height, a non-root-parallel direction, and the
  first-step cut at a weight vertex. All hold for our
  character. An edge is impossible by the same lemma since
  its rational logarithmic slope would have vanishing
  curvature by the common normal, which kills no root.
  Homogeneity removes one further dimension when
  \(D\psi=\lambda\) is imposed. Hence \(d_0\le5\).
* At an equal-height vertex orient by inversion if needed
  and take a dominant cost by the stabilizer, as in
  [the top-form test](E8_ALL_BRANCH.md), §5. If every
  active cost is at least one, the orders are precisely
  those of the selected charts. The leading systems have
  just one critical inverse on the chosen branch, and it
  lifts uniquely. Otherwise the earliest active cost is
  \(s<1\). The first correction \(U_s\) consists of terms of
  \(U\) at cost \(s\), so its projected gradient vanishes.
  Some inactive node has positive cost by height equality,
  and is absent from all these terms. Consequently the
  whole gradient vanishes since all simple-root coefficients
  of \(\lambda\) are positive. Also \(U_s=0\) by its total
  active degree one. This polynomial is reduced. Each
  active letter occurs linearly, and its coefficient is a
  product in disjoint sets of variables of normalized
  minuscule characters on zero-cost inactive components
  (the [first-root description](E8_ALL_VERTEX.md), §1).
  Each such character is reduced by the simple-edge rule.
  Any repeated factor of \(U_s\) would be independent of
  active letters and repeat in every nonzero coefficient.
  The singular-zero condition therefore has codimension at
  least two and is stable under \(p\)-scaling. Fixing the
  leading vertex monomial removes one further dimension.

Here is the root-plane check in the higher case. A weight
with at least two positive labels in E8 belongs to at most
one plane spanned by two roots. Two such distinct planes
through the weight would span a rank-three root subsystem.
In \(A_1^3\) and \(A_2+A_1\) their intersections are root
directions. In \(A_3\) the planes in sum-zero coordinates
are either coordinate triples or partitions into two
opposite pairs. The only other intersection direction is
\((1,1,-1,-1)\) up to permutation, an equal sum of two
orthogonal roots. In E8 every such sum has dominant
representative \(\omega_1\), checked by the root enumeration
below. A root itself has dominant representative \(\omega_8\).

Project the face polytope along \(\lambda\). A vertex
lifts to a single vertex, since no edge is parallel to
\(\lambda\). Thus the restricted polynomial is nonzero.
A projected edge lifts either to a single simple string
(possibly in a powered variable, still simple) or to a
two-face in the one possible root plane containing
\(\lambda\). An irreducible repeated factor of the restriction
must have all its edges in this single projected direction,
by the edge rule. It is therefore binomial on the torus.
Its vanishing imposes a second constant monomial independent
of \(\lambda\) on the image of \(u\), so tangency would put
the general \(v\in\lambda^\perp\) in a further fixed
hyperplane. This proves the dimension assertion.

Suppose now \(v\in T_u\). Over fixed general \(u\) the
fiber has dimension \(6-d_0\ge1\). On that fiber \(T=T_u\)
is fixed and \(W|_T\) is constant. Indeed apply the second
identity of (2) to a fiber tangent and an arbitrary tangent,
then use separability. Constancy here and below is on the
chosen irreducible fiber component. The map \(x\mapsto v\)
is locally invertible on the unrestricted torus at general
points of the selected leading prime, as verified in §2.
Hence a positive-dimensional family of \(v\)'s occurs in
\(T\), all with \(W|_T\) fixed. This is the property we
test by degeneration.

## 2. Degeneration of the linear subspaces and the dual map

Choose a basis \(\gamma_i\) from \(\Gamma\), put
\[
 \lambda=\sum_i A_i\gamma_i,\qquad
 \gamma=\sum_i m_i(\gamma)\gamma_i ,
\]
and choose integral costs \(b_i\le0\) with maximum zero
attained on a set \(J\) of at least two indices. Require
each \(A_i\ne0\), the sum of the two tied coefficients to
be nonzero when \(|J|=2\), and
\[
           \sum m_i(\gamma)b_i >
             \max\{ b_i:m_i(\gamma)\ne0\}
                 \qquad(\gamma\text{ outside the basis}).       \tag{3}
\]
These conditions are checked in §5. All bases used here
are unimodular. As in the [E7 dual computation](E7_ALL_DUAL.md),
introduce a new small parameter \(t\) and coordinates
\[
          x^{\gamma_i}=t^{b_i}X_i,\qquad
          \gamma_i(v)=t^{-b_i} L_i,\qquad
          \sum A_i t^{-b_i} L_i=0.
\]
For the moment work before fixing the radial level. The
equation \(Mv=\lambda\) reduces at \(t=0\) to
\(X_i L_i=A_i\). Indeed the contribution at coordinate \(i\)
of any further root is
\(m_i t^{\sum m_j b_j}X^m\sum_j m_j t^{-b_j}L_j\), which
vanishes by (3). For general \(L\) on the limiting hyperplane
\(\sum_{j\in J}A_j L_j=0\), all entries are nonzero. The
solution is simple in \(X\) and also simple in \(L\) before
imposing this last linear constraint. Thus \(X=X(t,L)\)
is a holomorphic algebraic function locally, with invertible
derivative in \(L\), and \(M\) is invertible at nonzero
small \(t\). This proves the claimed rank of the normal map
once we check the component.

On the slice \(x^\lambda=\mathrm{constant}\) the kernel of
the projected gradient differential is the one line \(v\).
Its cubic fold test is nonzero since
\[
          \sum_\gamma x^\gamma\gamma(v)^3
                \longrightarrow \sum_{j\in J} A_j L_j^2 .
\]
For further roots the estimate (3) suffices as all \(b_i\le0\).
The last quadratic does not vanish identically on our
hyperplane, by diagonal rank for three or more ties and the
two-index condition otherwise. Also \(W(v)=H\ne0\).
Thus the fold belongs to \(K_0\), since the other initial
factors cannot have such nonconical image. These charts reach
general points of the selected prime. Scaling the active
letters by \(c\) multiplies \(W,M\) by \(c\) and \(v\) by
\(c^{-1}\), and changes \(x^\lambda\) by \(c^H\). It reaches
the required radial slice after a finite root choice.
A slice component sweeps a dense set by scaling, so a
property assumed at its general point can be tested with
the corresponding root choice here. The restricted
differential of \(x\mapsto v\) on the radial slice keeps
full projective rank because the radial scaling direction
is transverse to that slice.

Modify the subspace \(T\) by the same diagonal change as
\(v\), obtaining \(T(t)=\operatorname{diag}(t^{b_i})T\)
in the \(\gamma_i\)-frame. At fixed \(u\) and fixed \(t\)
use a common scaling to pass from the normalized radial
slice back to the displayed coordinates. A family as in
§1 lies on the equations
\[
 \begin{split}
  &L\in T(t)\subseteq \ker\left(\sum_i A_i t^{-b_i}dL_i\right),
   \qquad \widehat W(t,L)|_{T(t)}=\mathrm{constant},\\
  &\widehat W_i=t^{-b_i} W_i(X(t,L),t),\qquad
                     \widehat W_i(0,L)=A_i/L_i .                  \tag{4}
 \end{split}
\]
Here \(W_i(X,t)\) denotes the \(i\)th output after inserting
\(x^{\gamma_j}=t^{b_j}X_j\). The second limit follows again
from (3). For a family through a moving basepoint, the
constant in (4) is the value at that basepoint.

Pass to a limit \(T_0\) in the Grassmannian, keeping a
general limiting \(L^*\) on the tie hyperplane. The fiber
of (4) at \(t=0\) through that point has dimension at least
\(6-d_0\). To justify the use of general points and of this
lower bound, one may vary the free \(L\)'s algebraically and
solve the linear constraint for one tied entry. Take the
graph of the chosen local algebraic solution in the étale
chart given by the nonsingular \(X\) equations. For the
basepoint, adjoin the chosen subspace and any further
algebraic functions after a finite extension, and take the
limit over the parameter valuation. The subspace has a limit
by properness. Locally its basis can be lifted by one
Grassmannian chart. In (4) the **variable** solution is in
the same étale chart at the basepoint, and \(T(t)\) is now
a specified parameter. The locus of a lower bound on
local fiber dimension is closed for a morphism of finite
type. This also follows analytically by cutting a supposed
smaller limiting germ to an isolated point by fewer than
\(6-d_0\) linear equations and using persistence of local
finiteness. Thus specializing with the other parameters
general retains the lower bound. This step concerns the
entire local fiber and does not require a chosen curve to
stay in a fixed parameter neighborhood.

## 3. An elementary pole and zero test

Work on a nonconstant algebraic curve through \(L^*\) in
the limiting fiber, shrinking to nonzero entries and then
using a smooth complete curve model. For every \(w\in T_0\),
\[
                     \sum_i A_i w_i/L_i
                     \quad\text{is constant}.                   \tag{5}
\]
In particular if \(I\) is the set of entries having a given
nonzero order \(e\) at any place, then
\[
                          \sum_{i\in I}A_i=0.                    \tag{6}
\]
Take \(w\) to be the vector coefficient at power \(e\) of
the local Laurent series of \(L\). This vector belongs to
\(T_0\). Entries of order greater than \(e\) have \(w_i=0\).
Those of smaller order contribute only higher powers than
\(-e\) in (5). Its coefficient at \(-e\) gives (6).
This argument works over an algebraically closed constant
field of characteristic zero.

Let \(\mathcal I\) be the possible nonempty zero sums.
The following tests exclude the curve.

1. The family \(\mathcal I\) is empty.
2. Each member meets \(J\) in exactly one index. At a pole,
   use the group of maximal pole order. Its one tied index
   is inconsistent with \(\sum_{j\in J} A_j L_j=0\).
3. Every member meets \(J\) in exactly \(|J|-1\) indices,
   and there are no two disjoint members. At a zero of a
   varying coordinate its group must be the only nonzero
   order group, by (6). The single remaining tied entry is
   then nonzero and finite, again impossible.

A nonconstant coordinate has both a zero and a pole. The
three tests therefore prove the assertion on the indicated
supports. This also gives a direct obstruction for the
strictly dominant first layer, where all \(A_i\) are
positive.

## 4. The extra condition at support 78

The degeneration for \(78\) uses \(J=\{1,2,3\}\), \(b_j=0\)
there and \(b_i=-1\) for \(i=4,\ldots,8\). These indices
now refer to the path basis. Divide \(A\) by
\(c=2d_7+d_8\) to get
\[
               (2,3,2,-1,-1,-1,-1,\kappa),\qquad
      \kappa=(3d_7+2d_8)/(2d_7+d_8)\in(3/2,2).
\]
Among nonempty zero sums the only one meeting \(J\) in
other than a single index is
\(I=\{1,3,4,5,6,7\}\). Thus on any limiting curve the
maximal pole group must be \(I\). No further nonzero order
group can occur there by (6). In particular \(L_2,L_8\)
are constant, and \(L_1\) varies. The limiting fiber
dimension is at most one. Otherwise a nonconstant curve
with \(L_1\) fixed could be cut in it. Consequently
\(d_0=5\) and \(\dim T_0=5\).

### Determining the limiting subspace

On this curve \(1/L_1,1/L_3,1\) are independent since
\(2L_1+2L_3=-3L_2\ne0\). The differences of the vectors
\((A_i/L_i)_i\) belong to \(T_0^\perp\), which has dimension
three. Their span has dimension at most two. Indeed they
vanish at coordinate 2, unlike the tied relation in
\(T_0^\perp\). Thus every \(1/L_i\) with \(4\le i\le7\)
is a linear combination of \(1/L_1,1/L_3,1\). Its constant
term vanishes at a pole of the group \(I\). It must be a
multiple of one of the two reciprocals. To see this, write
the numerator as \(a L_3+b L_1\). If both coefficients are
nonzero and \(a\ne b\), its zero at a finite nonzero value
of \(L_1\) with \(L_3\ne0\) would give a pole of \(L_i\)
away from any pole of \(L_1\). When \(a=b\ne0\), \(L_i\)
would instead have twice the pole order of \(L_1\).
Both alternatives contradict the pole test.

Each of \(L_1,L_3\) therefore has a pair \(P_j\) of
proportional entries among \(4,\ldots,7\). There are exactly
two for each, by applying (6) at a zero of \(L_1\) or
\(L_3\). Separating the two varying reciprocals in (5)
now determines \(T_0\) by the tied relation together with
\[
             \frac{2 w_j}{L_j^*}=
                 \sum_{i\in P_j}\frac{w_i}{L_i^*}
                       \qquad(j=1,3).                             \tag{7}
\]
These are three independent equations. They express the
three top entries in terms of the five low ones. A spurious
linear family can indeed persist in this limiting calculation
alone. The use of the actual differential in (2) is essential
in the next step.

### Testing closedness before taking the limit

Choose leading coordinates \(Z_i=A_i/L_i^*\) for
\(4\le i\le8\), and \(z=L_1^*/L_3^*\). Normalize the
overall scale by
\(\prod_i(A_i/L_i^*)^{A_i}=1\). This is possible after
a finite choice of a root and leaves the six displayed
parameters independent. In particular at fixed \(Z\),
both \(L_1^*,L_3^*\) are nonconstant in \(z\). Their
seventh powers are proportional at fixed \(Z\) to
\(z^5/(1+z)^3\) and \(1/(z^2(1+z)^3)\), respectively,
by the tied relation. Lift these parameters by solving the
linear constraint in §2 for \(L_2\) and keeping the other
\(L_i\)'s fixed at their chosen values. The unrestricted
solution \(X\) has \(\prod X_i^{A_i}=1+o(1)\). The
normalization \(x^\lambda=1\) thus involves scaling all
the basis monomials by a power of \(t\) times a unit
with constant leading coefficient. These choices reach
general points after normalization, since the omitted
common scale is exactly the homothety already discussed.

For the rest of the argument differentiate over the six
parameters, keeping \(t\) fixed. One may work in Puiseux
series with coefficients algebraic over \(\mathbb C(Z,z)\).
The choice of \(T_0\) above is made over that algebraic
closure, so one fixed partition into pairs occurs. In the
chosen basis write \(\eta_i=d\log u_i\). These are closed
one-forms and their joint rank is five over the parameter
field, by the generality of the basepoint and separability.
Use (7) to express the rows for indices \(1,2,3\) as
linear combinations of the five other rows **before**
specialization. Indeed \(T(t)\) is a graph over those
rows since \(T_0\) is, and the entries of that graph have
the limits (7) and the tied relation. The low entries of
the scaled differential are \(t^{-1}\eta_i\).
Let \(a\) be the smallest order among the five unscaled low
forms and \(\omega_i\) their coefficients at \(t^a\), some
nonzero. Each high form has order at least \(a+1\).
In particular its coefficient at that order for \(j=1,3\)
is
\[
            \omega_j=\frac{L_j^*}{2}
                         \sum_{i\in P_j}\omega_i/L_i^* .            \tag{8}
\]
All coefficient forms here are closed.

The two equations in (2) have the following leading terms,
using (4) for \(W\) and removing the common scalar power
and constant in the radial normalization:
\[
       -\sum_{i=4}^7\omega_i+\kappa\omega_8=0,\qquad
                     \sum_{i=4}^8 dZ_i\wedge\omega_i=0.            \tag{9}
\]
For the second identity, the five low outputs have leading
terms proportional to \(t^{-1}Z_i\) after removing that
common radial factor. The high outputs are bounded in this
scale. The common normalizing unit has constant initial and
hence gives no other leading derivative.

The second identity of (9) kills all \(dz\)-components
of the low forms by independence of the \(dZ_i\)'s.
Their closedness also kills the \(z\)-derivative of each
of their coefficients. But the \(L_j^*\) in (8) vary in
\(z\). Since \(\omega_j\) is closed, for each pair
\(\{i,k\}\) this gives
\[
                         Z_i\omega_i+Z_k\omega_k=0 .
\]
Differentiation shows \(d(Z_i/Z_k)\wedge\omega_i=0\).
Hence each pair contributes zero to the second identity
of (9), and \(dZ_8\wedge\omega_8=0\). In the first identity
of (9) the contribution of a pair is now in the direction
\(d(Z_i/Z_k)\), with scalar multiplier \(1-Z_i/Z_k\)
on \(\omega_i\). These two directions and \(dZ_8\) are
independent. Thus every low form vanishes, a contradiction.
This excludes \(78\).

## 5. Reproduction and limits

Run the [exact checker](tools/check_e8_all_contact.py)
using ordinary Python with assertions enabled. It constructs
the E8 positive roots by reflections and checks the inverse
Cartan matrix. A parent for each inactive node gives paths
from active nodes and hence a triangular unimodular basis.
For a vector of simple coefficients \(r\) its basis
coordinates are \(r_i-\sum_{j:\mathrm{parent}(j)=i}r_j\).
The checker verifies inclusion of the whole basis and (3)
on every other first root directly. A possible zero sum
includes every subset whose coefficient row in the
positive labels is zero or has both signs. Thus the tests
are uniform even where signed coefficients can cancel.
For \(78\) the single exceptional pole group and all eight
rows are checked explicitly.

| Supports | No zero sum | Pole test | Zero test | Closedness |
|---|---:|---:|---:|---:|
| All with at least two labels | 181 | 63 | 2 | 1 |
| Mixed | 159 | 63 | 2 | 1 |

The classification of the inverse permutation group uses
none of this further tangency test. To prove uniqueness of
a critical inverse on the marked branch one must still
exclude the nontangent systems, notably high-order zeros of
exposed faces with intervening lower-weight layers.

## 6. Consequences for all growth orders

**No covering lines.** The same proof shows that the
leading branch \(\mathcal Y\subset V/\mathbb C\lambda\)
contains no line through a general point. A germ of any such
line lifts locally through the ordinary critical restriction
of the leading map. For its constant direction \(a\) take
\(T=\ker(a)\) in \(\lambda^\perp\). All normals along the
line lie in \(T\) and \(W|_T\) is constant. This gives
(4) with fiber dimension at least one. One may choose a
line over a finite extension of the generic point field,
by the algebraic incidence of lines on a hypersurface.
Section 3 excludes this on every support except \(78\).
On \(78\) the dimension of \(T_0\) is six, so its
annihilator cannot contain the tied relation and the two
independent reciprocal differences found in §4. This argument
does not need closedness of the forms.

**The common normal spans the remaining directions.** At fixed
general \(u\), the normals \(v\), together with \(T_u\),
span \(\lambda^\perp\). When \(d_0=6\) this follows immediately
from nontangency. Otherwise the dimension bound from §1
and nontangency realize the fixed-\(u\) fiber locally as a
hypersurface in the affine space given by fixing \(W|_{T_u}\)
in the quotient by \(\lambda\). Indeed its dimension is
\(6-d_0\) by separability and the ambient dimension is
\(7-d_0\). Its projective Gauss map consists of the
restrictions of the normals to this affine direction space.
The Gauss image must be dense, since otherwise there are
lines through general points. To recall the argument, choose
local normal representatives \(n\) on the image. The support
value \(n(y)\) is constant along a local fiber since \(n\)
kills its tangent. Write it locally as \(b(n)\). Then
\(n(y)=b(n)\) and \(dn(y)=db(n)\) give \(1+\dim\mathrm{im}\)
independent affine equations for each fixed \(n\). Their
solution space has exactly the fiber dimension, so lies in
its closure. This contradicts the preceding result if the
dimension is positive.

Let \(\psi\) again denote the exposed character at the
competitor, in the original weights. Its gradient is fixed
on the image of \(u\), being zero at larger height and
\(\lambda\) at equal height. Therefore \(D^2\psi\) kills
\(T_u\). It also kills every corresponding \(v\) by the
moving Hessian equation. Consequently
\[
                            D^2\psi(u)=b\lambda\lambda^t .          \tag{10}
\]

* At higher height \(h'>H\) the **entire** Hessian in
  (10) is zero. Use the [Casimir argument](CROSS_HESSIAN_SEPARATION.md)
  on the angular face character. To spell out its use,
  the face character up to a monomial is a Levi character,
  by the lowering description at zero cost. At a singular
  zero the shift does not affect the Hessian except for a
  scalar. It has no rows outside the angular span. On that
  span the radial Casimir equation implies
  \[
           \operatorname{tr} D^2\psi+
             \sum_{\alpha>0,\ u^\alpha=1}
                     2D^2\psi(\alpha,\alpha)/\|\alpha\|^2=0 ,
  \]
  with positive roots of the retained Levi. This follows by
  applying the ordinary Laplacian to the Weyl alternants and
  retaining the removable radial first-derivative terms on
  pinned roots (reflection invariance makes the transverse
  derivative vanish there). The displayed trace is positive
  on a nonzero real rank-one square, so (10), a complex
  scalar times such a square if nonzero, must vanish.
* At equal height \(h'=H\), Euler differentiation gives
  \(b\,\lambda(p)=H\), hence \(\lambda(p)\ne0\). Also
  \(\psi(u)=\lambda(p)/H\). Thus the entire log Hessian
  \(D^2\log\psi(u)\) vanishes, at the prescribed logarithmic
  gradient \(H\lambda/\lambda(p)\).
* At an equal-height vertex with minimum active cost \(s<1\),
  \(D^2 U_s(u)=0\). Its gradient is identically zero on the
  leading unit image in §1, and the Hessian equation at
  order \(s\) shows \(D^2 U_s\,v=0\). Indeed division by the
  highest monomial leaves, besides \(D^2 U_s\), only terms
  involving \(U_s\), \(DU_s\), or the normal correction of
  order at least one. The same span argument makes the
  Hessian a multiple of \(\lambda\lambda^t\). A missing
  simple coordinate forces that multiple to be zero.

## 7. The last possibility with a monomial exposed face

**Every competing vertex is excluded.** The only question
left for vertices in §1 was \(s<1\). We give the details
because the critical-inverse problem cannot be decided
solely from the exposed height on a wall.

As in [the E7 normal budget](E7_ALL_LOCAL.md), §1, the
chosen fold satisfies
\(\lambda(v_\epsilon)=\epsilon(H-1)+O(\epsilon^2)\) and
\(F(v_\epsilon)=\epsilon^{1-H}(-1+O(\epsilon))\). Indeed its
Hessian divided by the highest monomial starts with
\[
  (1+\epsilon U)\lambda\lambda^t
       -\epsilon(\lambda W^t+W\lambda^t)+\epsilon M .
\]
Use \(Mv=\lambda\) and \(W(v)=H\) in the kernel equation
and then in the target. At an oriented competing vertex let
\(a_i\) be the simple-root coefficients of \(\lambda\) and
\(p_i\ge0\) the simple costs. The polynomial
\(P=t'^{-\lambda}D_{v_\epsilon}\chi_\lambda(t')\) in the
lowering variables has order exactly one. Stationarity gives
\(x_i\partial_iP=a_iP\) there with \(v_\epsilon\) held
fixed. Thus some lowering using \(i\) has cost at most one
for each \(i\). In particular the shortest inclusive path
from any active node to \(i\) has cost at most one, since
each connected component of a lowering support meets some
active node.

Write \(M_0\) for the minimizing active nodes, \(B\) for
the positive-cost inactive nodes and \(C\) for the zero-cost
nodes. Every active cost is at most one, and an inactive
cost is at most \(1-s\). By height equality
\[
      \sum_{i\in B}a_i p_i=\sum_{j\in S}a_j(1-p_j),
          \qquad \sum_{i\in B}a_i\ge\sum_{j\in M_0}a_j .          \tag{11}
\]
In particular \(B\ne\varnothing\) and \(|C|\le5\).

Each minimizing parent contributes its letter times a product
of the adjacent minuscule characters on components of \(C\).
By the active rows of \(DU_s=D^2U_s=0\) the product and
its first derivatives vanish. For an A-chain each factor
is an elementary symmetric function up to a monomial on a
finite cover, with smooth torus zeros. At a stationary zero
of \(e_k\) the radial derivative also vanishes, so all
deletions of \(e_{k-1}\) vanish. Their sum forces
\(e_{k-1}=0\) and subtraction forces the corresponding
deletions in the next degree to vanish, down to \(e_0=1\).
Two smooth zero factors and no others are impossible. Their
mixed Hessian is a nonzero tensor in the two angular blocks
and no other parent meets both blocks in a tree. Thus each
minimizer either meets a branched component or has at least
three attachments in \(C\).

The [second checker](tools/check_e8_all_contact_vertex.py)
assigns each node to \(M_0,S-M_0,B,C\) and applies these
necessary conditions and (11), rejecting a cost budget only
when the inequality fails coefficientwise and at least one
positive label makes it strict. Of 45,612 placements before
the budget it leaves the following.

* Eleven have a branched factor. In each there is a single
  minimizing parent with only one adjacent component, of
  type D4 or D5. A minuscule vector character is
  \(\sum(z_i+z_i^{-1})\), with diagonal nonsingular Hessian
  at every stationary point. Either half-spin character is
  proportional to
  \(\prod(z_i^{1/2}+z_i^{-1/2})\ \pm\
       \prod(z_i^{1/2}-z_i^{-1/2})\).
  Away from pins a zero is smooth by the nonzero
  logarithmic derivative of the quotient of the two factors
  in each position. Otherwise both products vanish and at
  a stationary zero each has at least two pinned factors.
  In rank at most five one has exactly two, with a nonzero
  mixed second derivative there. The opposite product has
  its pins in disjoint positions and cannot cancel it.
  Hence in every case the zero Hessian is impossible.
* The six others have \(M_0=\{4\}\), with three angular
  attachments, and the following possibilities.

| \(S\) | \(C\) | \(B\) |
|---|---|---|
| 14 | 235 or 2358 | 678 or 67, respectively |
| 47 | 235 | 168 |
| 48 | 235 or 1235 | 167 or 67, respectively |
| 148 | 235 | 67 |

For \(S=14\) the farthest node in \(B\) requires a path
through all of \(B\). Thus \(\sum_B p_i\le1-s\), impossible
in (11) since \(a_6\) is the largest coefficient there and
\(a_6<a_4\).

For \(47\) node 8 requires \(p_7+p_8\le1\), so \(p_7<1\).
The first lowering at node 7 is its single letter since
both neighbors have positive cost. In the projection of
the target, the vector of log lowering derivatives of the
highest-normalized character must be parallel to \(\lambda\)
at every cost less than one. More precisely its coefficients
of all Puiseux orders less than one are on that line. This
follows from (1) after division by the vertex monomial.
But at \(p_7\) its seventh entry is nonzero and the eighth
entry vanishes, impossible.

For \(48\) or \(148\), any route to node 7 either includes
node 8 or goes through 6 and 7. If \(p_8=1\) the shortest
path bound forces \(p_6+p_7\le1-s\). If \(p_8<1\), the
eighth entry at \(p_8\) is nonzero since its only neighbor
has positive cost. Thus the seventh entry must also occur
by \(p_8\). A route through 8 is too expensive, so again
\(p_6+p_7\le1-s\). Here \(a_6\ge a_7\) on these supports
and \(\sum_{B-\{7\}}a_i<a_4\), as also checked directly
from inverse Cartan rows. This contradicts (11).

Consequently only proper positive-dimensional exposed faces
remain, with the restrictions in (10) and §6. In particular
the large-height, zero-Hessian problem has not been decided
by these arguments.
