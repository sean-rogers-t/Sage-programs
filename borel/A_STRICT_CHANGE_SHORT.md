# Tangent conormal at a larger adjusted scale

This project deduction shortens the tangent rows of the
[angular audit](A_STRICT_CHANGE_INTERFACES.md). Use the
[real adjusted chart](A_STRICT_CONTACT_ADJUSTED.md), with
\[
 n\ge7,\quad c=1+\rho>1,\quad j=0,\quad \lambda(w)=0,\quad
 0<\rho\le p<C<\beta=\rho+q,\quad q<1 .
\]
Set \(\delta=C-p,\ \Delta=\beta-C,\ K=\lambda^\perp\)
in the sum-zero space, \(x=L/\|\lambda\|\) with
\(L=\lambda\cdot X\), and \(\pi=\operatorname{pr}_K\).
The span \(U\subset K\) of the normalized angular residues
has codimension one there.

**Claim.** When the initial marked conormal \(v\) belongs
to \(U\), the first three Taylor degrees of
\(\epsilon^{-p}(g(\epsilon^p X)-g(0))\) are integral with
residue
\[
          L+\frac k2 L^2+\frac12 L^2 L_1
                                                               \tag{1}
\]
for a linear \(L_1\). Moreover the potential at order
\(\delta\) in the scale \(C\), after the analogous
subtraction and division, is at most quadratic. This gives
the [weighted isolation](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md),
§5, and the general isolated-jet argument can be used.
No case split by Hessian rank or order is needed here.

## 1. Which orders must be tested

For displacement order \(b\) write
\[
     P_b=\pi G(\epsilon^b X),\qquad
      H_b=\epsilon^{-b}(g(\epsilon^b X)-g(0)).
\]
Orders are taken in all spatial coefficients. By the
[early bound](A_STRICT_SECOND_EARLY.md) the nonconstant
gradient terms of \(H_C\) cost at least \(\delta\).
Write \(m=\nu P_C,\ s=\nu P_\beta\).

Use §1 and the first paragraph of §2 of the
[tangent calculation](A_STRICT_CHANGE_TANGENT.md).
Their inputs hold for every Hessian order here. Indeed
\(\beta>C_i\) strictly for all angular columns, so
the corrected motion in the frozen plane \(U^\perp\)
has fixed angular span \(U\), nonzero displacement
derivative and rank-one first angular target, as in
§2 of the audit. In coordinates \(x,y\) on that plane
with second direction \(b_0\in K\), the first projected
coefficient has the form \(F_0(x)+b_0 Q(x,y)\) by
angular invariance and symmetry. When \(s=1\) the
target is polynomial modulo the fixed direction \(b_0\)
killed by the moving conormal. This contradicts the
[bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md),
§3. Even if a varying \(x\) has zero first derivative,
the stationary equations uniquely lift from the initial
values in the variable \(x\). Substitution of a nonconstant
formal series in \(x\)'s place is injective, so the
constant product identity still holds before substitution.
For constant \(x\) the same uniqueness alone suffices.

Thus \(s<1\). An affine leading projected coefficient
would vanish on the reduced motion, giving a line.
Lifting by its constant nonzero transverse derivative
gives the same chamber contradiction by the cited
calculation. This only uses that the full scaled Hessian
has positive order, so the radial component removed
from the actual conormal costs strictly more than one
in that pairing. Hence some nonlinear term occurs, giving
\[
          m\le s-2\Delta<1,\qquad
       \nu(\epsilon^C\pi DG(0))\ge s-\Delta>m.               \tag{2}
\]

If \(m>2\delta\), all potential coefficients through
\(2\delta\) are univariate in \(x\). Their Laplacians
are constant below \(2\delta\) and affine at \(2\delta\)
by §1 of the [augmented proof](A_STRICT_SECOND_AUGMENT.md).
Indeed at order \(\delta\) the coefficient is quadratic
if nonzero, so its product with the first drift in
the trace equation gives at most a linear term.
Consequently (1) follows with \(L_1\) proportional to
\(L\), since gradient degree \(i\) loses \(i\delta\)
in going from \(C\) to \(p\).

Assume now \(\delta\le m\le2\delta\). The same
calculation makes every coefficient of \(H_C\) in
positive orders below \(m\) a multiple of \(x^2\).
Write \(H=[\epsilon^m]H_C\), \(P=\pi\nabla H\ne0\).

## 2. Vanishing forces either a square or degree at least six

On the fixed-radial angular motions at scale \(C\),
\(P=DP=0\) by (2) at the moved centers. Their
reductions have rank \(n-3\) in \(K\) with affine
span \(K\). Indeed the tangent spaces are the moved
angular spans by transporting the normalized frame.
If the family filled an affine hyperplane, a fixed
normal in \(K\) would be killed by every marked normal
since \(v\in U\) identically. It belongs to the space
perpendicular to the slow columns, contradicting strict
curvature on the fastest angular motions, as in §2 of
the early bound.

When \(\deg H\le3\) the affine matrix \(DP\) therefore
vanishes on \(K\), so \(P=x^2 D_0\) with a nonzero
constant vector \(D_0\). This requires \(m=2\delta\)
since \(\Delta_X P=0\) below that order.
Integrating in \(K\) gives (1) after regrading, the
only undetermined cubic being radial.

Suppose \(\ell=\deg H\ge4\), with top form \(F\).
The degree rule in §1 of the augmented proof applies
with stopping order \(m\). Thus \(F\) is harmonic,
\(L\nmid F\) and \(\gamma=\nu g(0)\le p\).
In particular \(H|_K\) is nonconstant. On the reduced
angular family it vanishes, since all its first
derivatives there vanish and the family starts at zero.
Its second derivatives there vanish as well.
The rank forces the closure to be an irreducible
hypersurface in \(K\), and the cube of its equation
divides \(H|_K\) by characteristic zero. Nonaffinity
gives \(\ell\ge6\).

Adjoin the common translation line, working in all
\(n\) independent coordinates. On any component \(V_0\)
of the highest part of the hypersurface equation inside
\(L=0\), one has
\[
                     F=\nabla F=D^2F=0 .                     \tag{3}
\]
Indeed all second derivatives of \(H\) with at least
one direction in \(\ker L\) vanish on the angular family
by \(DP=0\). Their top parts vanish on \(V_0\) by
divisibility. Harmonicity supplies the remaining second
derivative and homogeneity supplies the lower orders.
One can work over the algebraic closure. No real point
of this component is required.

## 3. Separating the quadratic discrepancy

Decrease the displacement order by a sufficiently small
positive rational \(\eta\), and put
\[
 b=C-\eta,\quad d=b-p,\quad t=b-\gamma\ge d,\quad
 u=m-(\ell-1)\eta,\quad D=t+u .
\]
Thus \(0<u<2d\), strictly even at \(m=2\delta\).
The nonlinear log ratio takes the form
\[
     \log(g(\epsilon^b X)/g(0))_{\ge2}
               =c_2 L^2+\epsilon^D F/\Gamma+o(\epsilon^D),
                       \qquad \nu c_2\ge t+d ,
                                                               \tag{4}
\]
with \(\Gamma=\operatorname{res}(\epsilon^{-\gamma}g(0))\).

Indeed below \(m\) only radial quadratics occur
in positive orders in the potential, and the
degree-\(i\) gradient loses \(i\eta\). The finite
character sum gives orders increasing at least linearly
in high degree, so only finitely many comparisons
are needed. In the log, the correction to the first
gradient at the center has order at least one, later
than \(u\), and products producing degree at least
three cost at least \(t+2d>D\). Take \(c_2=0\) if
no quadratic occurs through \(D\). By distinct slopes
one may avoid equality \(\nu c_2=D\), \(u=d\)
and every equality of reference pair cost with \(D\).

Two bounds used below are
\[
          \min(\nu c_2,D)<2b,\qquad
              c_2=0\ \Longrightarrow\ D<2b .
\]
For \(m\le C\) this follows from \(u<b\). For \(m>C\)
one has \(u>b\) and \(\pi DG(0)=o(1)\) by (2).
Write \(h=-\nu DG(0)>0\), so by symmetry
\(DG(0)=\epsilon^{-h}\tau_\epsilon\lambda\lambda^t+o(1)\)
with \(\tau=\bar\tau_\epsilon\ne0\).
The quadratic scalar and the square of the linear part
in the log have orders \(t+b-h,2t<2b\), both below \(D\).
Cancellation requires \(h=\gamma,\ \tau\Gamma=1\).
But \(h<C<m<1\), so the two radial identities with
\(v_r=\dot{\log s}\) give
\[
 \lambda\cdot v_r=\epsilon^h((h-A)\Gamma+o(1)),\qquad
 DG(0)v_r=-A\lambda+o(1).
\]
This would imply \(\tau(h-A)\Gamma=-A\), impossible.

Use the numerator and reference evaluation matrices at \(b\).
For \(u>d\), apply §2 of the
[chord comparison](A_STRICT_ALTERNATE_CHORDS.md) with its
\(C,\delta,a,m\) set to \(b,d,d,u\).
For \(u<d\) use the
[large scalar comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md)
with first gradient order \(u\), since no earlier radial
quadratic remains at this scale. In both cases \(F\)
is supported on simple cycles of length \(\ell\) and
cost \(D\), without low chords for the reference pair
threshold \(\min(t+d,D)\).
Every chord of such a cycle has actual pair cost at
least \(D\). Indeed it splits the cycle into two cycles
of length at least three crossing low cliques, each
of cost at least \(D\). For \(u>d\) this uses
\(t+d+d>D\) and the individual comparisons on the
two shorter cycles. The product gives the bound,
which holds also if the pair is zero.

Suppose \(c_2\ne0\). Every chord with active endpoints
has reference pair cost exactly \(\nu c_2<2b\) by (4).
Thus its endpoints are in the same pin clique at cutoff
\(b-\nu c_2/2>0\). On any cycle these chords connect
all its active slots, since their graph is the complement
of a cycle or of a path after removing one omitted slot.
The [disjoint block argument](A_STRICT_ROUTE_PROJECTED.md),
§6, contradicts (3). Indeed after setting an omitted slot
to zero if present, \(F\) splits as a sum on disjoint
active blocks. Each nonzero summand is squarefree by
harmonicity in the induced positive definite metric.
Two such summands impose at least four codimensions on
a common critical locus. With only one summand, \(L\)
imposes one more codimension beyond its two, since some
active slot lies outside that block by the exposed-face
test. This cannot contain \(V_0\), of codimension two.

## 4. A binary obstruction with three active cliques

Now \(c_2=0\). The reference pair cost on every chord
is at least \(D\) by (4) and the actual pair bound.
Use the cliques of reference pair cost **below \(D\)**,
possible since \(D<2b\). No cycle uses three slots
of one clique, so
\(F_{,ijk}=0\) on distinct slots of the same clique.
Every contributing cycle uses at least five active slots
since \(\ell\ge6\), hence the active set meets at least
three cliques.

At the generic point of \(V_0\), take the first nonzero
Taylor form \(J_*\) of \(F\), in degree \(j\ge3\)
by (3). It is harmonic on the conormal plane \(N\)
in the sense of the ambient Laplacian, by differentiating
the lower vanishing orders and harmonicity.
The plane contains \(\lambda\) and kills translation.
Use consequences 2 and 3 of the
[complex normal test](A_STRICT_ROUTE_CONE.md). Here
are the inputs for this use.

* In a further scaled translation the order-\(D\)
  nonlinear log is precisely the translate of
  \(F/\Gamma\) after removing its affine terms, by (4).
  On a crossing pair the reference cost is strictly
  above \(D\), so the [Cramer identity](A_STRICT_CHANGE_PAIR.md)
  gives \(P P_{,ij}=P_{,i}P_{,j}\) for
  \(P=(J_*)_{,ij}\) by taking first the leading order
  and then the lowest Taylor degree. If \(P\ne0\),
  every linear factor is killed by one of these
  derivatives, by the double pole of the mixed log
  derivative.

* At \(V_0\) all pair products agree with the reference
  strictly past \(D\) by (3). Loops have positive
  order, and every crossing triangle has cost at
  least \(D\), in at most one direction at equality.
  Thus §5 of the [early comparison](A_STRICT_SECOND_EARLY.md)
  precludes opposite directions on a crossing edge
  among cost-\(D\) triangles. Two such triangles would
  give a crossing four-cycle of cost below \(D\).
  A low diagonal rules that out by splitting.
  With both diagonals crossing, every triangle on
  the support crosses, so such a four-cycle would
  be unique at lowest order, impossible by the
  squarefree log coefficient. In degree three a
  nonzero \((J_*)_{,iij}\) therefore marks \(i\to j\).
  Every nonzero distinct triple crossing cliques
  must admit a cyclic orientation respecting the marks.

The binary part of the complex normal test now gives
the contradiction without a single-letter estimate.
For precision, in a nondegenerate plane one has
\(J_* = A_1 z^j+A_2(z')^j\) for independent null forms.
A pure power would have support in one clique by Cramer,
impossible since a null form killing translation has at
least three nonzero slots. The two supports coincide.
Indeed a slot present in just one form would force its
entire support into that clique by Cramer, giving a
forbidden third derivative through that slot. On a
supported crossing pair the mixed derivative now has
\(j-2\) distinct factors, each killed by one of two
directions. Thus \(j\le4\). For \(j=4\) the two
factors are perpendicular, so projections on every
supported crossing pair are perpendicular. Three
pairwise perpendicular nonisotropic directions in this
plane are impossible.

In a degenerate plane \(J_*=z^{j-1}z'\), with \(z\)
null in the radical and \(z'\) independent by the
pure-power exclusion. If \(j\ge4\), on two slots
supporting \(z\) the mixed derivative is nonzero
with factor \(z\). Thus again its support lies in
one clique and any three such slots give a forbidden
third derivative. If \(j=3\) and a slot supports only
\(z'\), all but at most one slot supporting \(z\)
lie in that clique. Otherwise two incoming marks would
violate the distinct triple condition. All such
\(z'\)-only slots must therefore lie in the same
clique, leaving at most two cliques meeting the support,
impossible since \(N\) contains \(\lambda\).

Finally at \(j=3\), in either plane let \(\theta_i\)
be the group coordinates on the supported slots as in
the complex normal test. In the nondegenerate case use
\(z_i/z'_i\) times a cube root of \(-A_1/A_2\) in the
multiplicative group written additively. In the
degenerate case use \(z'_i/z_i\) in the additive group.
A third derivative vanishes precisely at zero sum.
On different crossing directions \(i\to j\) means
\(\theta_i=-2\theta_j\). Equal crossing directions must
satisfy \(3\theta_i=0\). Each vertex has at most one
incoming neighbor and all outgoing neighbors have one
direction, since two incoming or two different outgoing
directions would give a forbidden nonzero triple.

Choose a crossing arrow \(i\to j\), possible by
independence of the two forms. A supported vertex \(k\)
in a third clique must satisfy \(j\to k\), since \(j\)
has its incoming neighbor and \(3\theta_j\ne0\).
The three directions are distinct since
\((-2)^2\theta_j=\theta_j\) would give \(3\theta_j=0\).
Thus \(k\to i\) by the rule on outgoing directions.
All three directions are now nonfixed under multiplication
by \(-2\), and each slot already has an incoming neighbor.
A fourth supported vertex crosses at least two of these
three, so would receive two arrows. This is impossible.
The contradiction finishes (1).

The proof borrows the chord and Cramer identities, the
low-clique orientation rule and the chamber obstruction
from the linked arguments. It only tests orders through
\(2\delta\) at the angular scale. In particular the
later cubic log term and the upper bound \(m\le3\delta\)
are unnecessary here.
