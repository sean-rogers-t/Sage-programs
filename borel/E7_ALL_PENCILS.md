# Polynomial selections from the moving-zero pencils

## Statement

Work in the [path setting](E7_ALL_PATH.md) over \(\mathbb C\).
In particular \(B\) denotes the retained component, \(E\) the
exterior active positions, \(R\) their residual angular diagram
and \(s_j\) the first cost of position \(j\). This proof also
works when \(B\) is a single free node. It is a deduction about
the actual critical determinant of an irreducible character.

We prove three assertions.

1. An edge zero of the complementary factor forces a polynomial
   selection at one of the costs, as specified below.
2. At any cost before the last there is no such selection.
3. At the last cost with at least two positions there is no
   selection if any position has an outgoing angular component.

This leaves [several scalars](E7_ALL_SCALARS.md) and
[one final position](E7_ALL_TAILS.md). The new argument for
several positions uses a pole of a constrained eigenvalue
equation and includes different mass powers in a tie. It
requires no compatibility between the phases of the different
blocks. The angular moment tests used here are in
[the angular calculation](E7_ALL_ANGLES.md).

## 1. What a normalized factor forces

Write \(b=|B|,\ k=7-b\). At degree \(k-1\) in the exterior
masses the initial of the normalized determinant is, up to
a constant and monomials,
\[
 G_B f_B^{k-1}\det_{\ker a}
                 D^2\left(\sum_{j\in E}y_j L_j P_j\right),
 \qquad G_B=f_B^{b+1}\det D_B^2\log f_B .
 \tag{1}
\]
Here \(a\) has entry \(a_j\) on exterior masses and zero on
angles, and \(D\) in the last determinant uses just exterior
mass and angular coordinates. For (1), the squared-volume
expansion needs \(b+1\) weights on the retained face and
\(k-1\) first layers. The omitted row is the exterior height.
Taking differences in the face gives its affine volume,
accounting for the bordered determinant \(G_B\), and each
remaining row contributes its first character layer.
At positive arguments the angular and mass directions are
spanned by their first-layer weights, proving the indicated
order. The first layers and \(G_B\) can also be computed with
the log Hessian and the outer square of the gradient.

For \(l\in B-\{i\}\) use the path monomials \(Z_l\) of
[§2](E7_ALL_PATH.md). After division by \(\prod Z_l\),
\(G_B\) is a unit at \((\zeta,0)\). In the path basis for
face deficits each nonzero row \(l\) requires all its path
letters. At the minimum there are two weights on the edge
and one for each other row, giving \(W T^{b-1}\) in the
[edge notation](E7_ALL_EDGES.md), nonzero there.
In each exterior mass multidegree (1) separates as a retained
and a residual angular coefficient. Setting the exterior masses
to zero in \(A\) therefore gives a product of those two kinds
of factors since the restriction divides all nonzero coefficients.
At least one residual coefficient is nonzero at identity, by
positivity after absorbing the units \(L_j\) in the masses.
On the retained side the only possible vanishing at the corner
is \(f_B\), since the \(L_j\)'s are units and \(A\) has nonzero
constant coefficient. This also shows \(k=1\) is impossible.

Consequently the edge zero persists along the retained branch
with positive multiplicity for general small retained angles.
Work in its germ field. The residual angular part of \(A\) can
be read at zero original active letters and is bounded by the
[vertex theorem](E7_ALL_VERTEX.md). In the coordinate \(w=f\)
one has a monic prepared factor with positive degree and
coefficients formal power series in exterior masses, Laurent
in residual angles after inverting just those allowed angular
factors. Indeed the implicit derivative \(B_*\) is a unit
independent of the residual angles, and formal preparation
only divides by the leading unit at \(w=0,y=0\).
One can equivalently work with analytic germs at general
angles. The coefficient claim follows by solving the successive
homogeneous preparation equations at \(y=0\).
In particular **all mass-direction coefficients are polynomial**,
and angular specialization to the identity is allowed.

## 2. The actual scaled determinants

Give every exterior mass the form \(\epsilon Y_j\). At cost
\(s\) put \(w=\epsilon^{s-1}Z\). Retain only positions with
cost at least \(s\), including the angular coordinates first
reached there. Let \(D_s\) be the restricted log Hessian of
\(\sum L_jY_jP_j\). Set
\[
 M_s=B_*D^2[X_0]_s,\qquad
                   \det_{\ker a}(Z D_s-M_s)=0 .                 \tag{2}
\]
The derivatives in \(M_s\) also use just the remaining variables.
Here \([X_0]_s\) means the degree-\(s\) part evaluated on \(Y\).
This is a block diagonal form on the new positions, zero
on later ones, by the path calculation. In each new block
it is the log Hessian of \(C Y_j^{e_j}Q_j\), where \(C\ne0\)
uses earlier variables only, \(e_j\ge2\), and \(Q_j\) is the
outgoing angular character of §6 there.

For clarity we derive (2) from the whole seven-dimensional
determinant. Write \(\mathcal B=\partial_{\log x}f\) at the
implicit point, use primes for all other log directions holding
\(w\) fixed and write
\(v=a_{\rm all}+a_i X'\), \(g=(\log\mathcal B)'\).
Here \(a_{\rm all}\) includes the retained tangential heights.
In the frame of the log edge and the directions adjusted to
keep \(w\) fixed, the normalized Hessian of the unstripped
character has transverse block \(-\mathcal B X''+w vv^t\)
and mixed column \(-\mathcal B(v-g)+a_i w v\), by the chain
rule. If \(H\) is its edge entry, add \(\eta w v\) copies
of that direction to the others using the regular solution of
\[
              1+2\eta(-\mathcal B+a_i w)+\eta^2 w H=0 .
\]
The mixed column is now
\(-\mathcal B(\gamma v-g)\) with
\(\gamma=1-(a_i+\eta H)w/\mathcal B\).
On its kernel the transverse form becomes
\[
             -\mathcal B X''+
                    (2\eta\mathcal B/\gamma)w gg^t .
\]
Since \(X_w=1/\mathcal B\), its expansion there is
\(-\mathcal B X_0''+w(\log\mathcal B)''|_{w=0}+O(w^2)\).
Remainder entries with an exterior index have an additional
factor \(\epsilon\) before restricting, by independence from
exterior log directions at zero exterior masses in this formula.
At \(w=0\) the linear exterior term of \(\log\mathcal B\)
is \(\sum y_j L_jP_j\), since \(X_0-X_B\) has cost at least two.

Use one remaining mass of nonzero height to adjust all other
directions onto that kernel. This is a unit two-dimensional
pivot with the edge. Its change to the restricted matrix is a
bounded multiple of the outer square of the chosen mass row
paired with the adjusted directions. Before restriction the
sheared transverse block is exactly
\(-\mathcal B X''+\eta w\mathcal B(vg^t+gv^t)\).
The term with \(v_{\rm mass}g_{\rm retained}\) needs care.
On adjusted remaining directions the contraction is
\(O(\epsilon^s)\), since there \(g=O(\epsilon)\).
On adjusted retained directions the bound is instead
\(O(\epsilon^{s-1})\). This weaker bound suffices. Thus the
pivot changes remaining pairs by \(O(\epsilon^{2s})\), mixed
retained and remaining entries by \(O(\epsilon^{2s-1})\) and
the retained block by \(O(\epsilon^{2s-2})\).

The retained tangential Hessian is invertible at order zero by
the path formula for \(X_B\). Previously reached exterior
blocks are invertible at their own orders \(t<s\), on the full
block including the mass, since up to nonzero scalars the
individual forms are positive at positive angles by spanning.
An entry with indices of two different costs is of order at
least their maximum, through cost \(s\). This uses the first
appearance of each variable in the displacement and the same
estimate for any new angular coordinate. The height adjustments
use only the chosen mass of cost at least \(s\). Thus removing
the retained and earlier blocks does not change the coefficient
at \(s\) on remaining directions. This proves (2). At the
last cost the restricted equation can be empty if its space
has dimension zero.

At any earlier cost project the remaining height kernel onto
the arriving blocks. This is onto since a later mass still
has positive height. After phases are absorbed into the masses,
\(D_s\) is positive definite for positive real directions and
angles. Eliminate the kernel of projection by this form. The
nonzero part has degree the number of arriving directions, and
constant term nonzero generically, since \(M_s\) is nonsingular
on those blocks. At the last cost the degree is the dimension
of the arrivals minus one. The restricted \(M_s\) there is
generically invertible too, by choosing phases of the independent
last masses to make its blocks positive. The two generic
nonvanishings need not use the same specialization. The degrees
add to \(k-1\), all the nearby roots of (1).

By continuity of polynomial roots at these scales, the first
cost with any selected nonzero root gives a nonconstant monic
factor of the nonzero part of (2), over the direction field.
Its coefficients are polynomial in every \(Y_j\) by the
preparation in §1. In fact substitute \(w=\epsilon^{s-1}Z\)
in the prepared monic polynomial, divide by the leading power
and drop the zero roots representing later scales. All selected
roots are bounded on this scale. This argument also shows that
if the selection has reached the last cost with just one simple
root there, each succeeding coefficient of that root obeys
the same restrictions.

## 3. Exclusion before the final cost

Multiply all later masses by a common real \(\tau>0\).
Absorb the first ratio constants in the directions so all
first-layer weights are positive. The earlier elimination of
the kernel of projection changes \(D_s\) on arrivals to
\(D_0+\tau B_0\) with \(D_0>0,\ B_0\ge0\). Indeed minimize
the later sum of positive squares subject to the height
constraint. The arriving terms depend on no later coordinate.
The kernel of \(B_0\) is given by zero arriving height and
zero angles on the outgoing components touched also by a later
mass. This follows by spanning of each attached representation
by weight differences, with the mass supplied by one weight.
These positive real specializations, after the fixed scalar
changes, are Zariski dense.

All nonzero eigenvalues are bounded as \(\tau\to+\infty\)
by the norm of the inverse of the first form. A monic selection
would have bounded polynomial coefficients in \(\tau\), thus
constant ones. At \(\tau=0\) different blocks have disjoint
spectra generically, since each scales by its own independent
mass to power \(e_j-1\). Within a block \(M_s\) is a complex
scalar times a positive real symmetric matrix and \(D_0\) is
positive real. The constant eigenvalue therefore has a limiting
eigenvector \(v\) in one block whose conjugate transpose is
a left kernel vector at zero. To see \(B_0v=0\), take unit
eigenvectors along a sequence \(\tau\downarrow0\) converging
to \(v\). Multiply their equations by \(v^*\) and cancel the
nonzero eigenvalue and \(\tau\). The limit gives \(v^*B_0v=0\).
This works without taking the different block scalars real
simultaneously.

It follows that the mass coordinate and all shared angular
coordinates of \(v\) vanish. This is impossible if there are
no private angles. Otherwise set the shared angles at identity.
The required projective eigenvector condition specializes there
by properness, and one may first fix general private angles.
The [private moment tests](E7_ALL_ANGLES.md) exclude exactly
such an eigenvector, using the first variation of the mixed
mass row. In the ordinary case the varying module is the
multiple of the outgoing highest weight. In (4) of the path
proof use the corrected sum. Its frozen shared factors contribute
their dimensions, including when the correction was at the
shared attachment. For one ordinary private \(T_4\) without a frozen component
use the red test for \((4,2)\), removing the constant factors
from the second alphabet at identity. This only rescales the
spectral variable. The test concerns the private angular
submatrix before using the omitted mass equation, so coincidence
with a mass eigenvalue at identity is harmless.

## 4. Several final masses, at least one with an angle

All outgoing components at this step are private. Choose one
such simple component in position \(j\) and specialize every
other final angle to identity. Keep the earlier angles general.
In each frozen component its contrast directions separate as a
scalar block by symmetry. The remaining matrix has just one
angular block at \(j\) and one scalar coordinate for each other
position. The first and second forms there are direct sums
of the following logarithmic Hessians before imposing the height.
\[
                L Y P,\qquad C Y^e Q .
\]
Here \(P,Q\) are angular characters with the frozen factors
evaluated at identity, \(L,C\) use earlier coordinates only,
\(Y\) is the corresponding mass, and \(e\ge2\).
For scalar positions take \(P,Q\) constant and absorb them
into \(L,C\). The full unrestricted block at \(j\) has simple
spectrum with all eigenvectors pairing nontrivially with the
mass coordinate for general angles. This follows from the
[one-component moment test](E7_ALL_ANGLES.md). Explicitly the
pure angular spectrum is simple by variation of the compressed
diagonal, and a purely angular eigenvector violates the mixed
row. At positive arguments the full pencil is symmetric definite
up to scalars, so a repeated eigenvalue would allow just such
a vector. This gives both assertions over the function field.

### Irreducibility of the part that includes the masses

When two positions are present, eliminate the other mass
coordinate using the height. For its mass variable \(Y'\)
the determinant is
\[
              F(Z)+\beta(Z L'Y'-C'(Y')^{e'})G(Z).
\]
Here \(\beta\ne0,\ C'\ne0\) includes the derivative factor,
\(F\) is the full determinant at \(j\) and \(G\) its angular
minor. The latter is nonconstant, has simple roots, and has
no common root with \(F\), by the preceding tests or by the
partial fractions of the mass resolvent. At a simple zero of
\(G\) the equation in \(1/Y'\), obtained by clearing the power
\((Y')^{e'}\), is Eisenstein. Its constant term has valuation
one, its leading term is a unit and all intermediate terms
have positive valuation. Primitivity follows from coprimeness.
It is therefore irreducible also as a polynomial in \(Z\)
over the mass field by Gauss's lemma.

For at least three positions eliminate any scalar direction
and specialize its mass \(Y'\) to zero. All the other
unrestricted spectra are simple and disjoint generically.
The leading coefficient in \(Z\) is nonzero there. Over the
field of angles the individual roots from different blocks
can be followed as nonzero constants times independent mass
powers, allowing a fixed algebraic extension in the angles.
Bring any root from one block into equality with any root from
another. The common eigenvalue is nonzero and simple in
each block. The difference of the two roots is a local
coordinate. Other coincident pairs at other eigenvalues do
not affect this local quadratic. In the two-dimensional
eigenspace the first \(Y'\) perturbation is the rank-one
height form times \(Z L'\) up to scalar since \(e'\ge2\).
Its off-diagonal is nonzero by the height couplings. In
normalized eigenvectors for the first form, the discriminant
therefore starts with the square of a linear form involving
the difference coordinate plus a nonzero multiple of
\((Y')^2\). It cannot be a square. A rational splitting
separating the two roots would extend to monic local factors
at this point by integral closedness after dividing by the
leading unit. This contradicts the local quadratic. At
\(Y'=0\) the root labels in each block vary by a common
power as its mass varies, so the comparisons connect the
entire spectrum. This proves irreducibility in this case also.

### The trace obstruction

Write \(D,M\) for the two unrestricted forms and \(a\) for
the mass heights with zero angular entries. The sum of the
roots of the constrained pencil is
\[
    \operatorname{tr}(D^{-1}M)-
       \frac{a^tD^{-1}MD^{-1}a}{a^tD^{-1}a}.
 \tag{3}
\]
This follows by a bordered determinant. Each position contributes
\(a_j^2/(L_jY_jP_{*,j})\) to the denominator, where
\[
               P_*=P-(DP)^t(D^2P)^{-1}DP .
\]
In this formula \(D\) on a character denotes angular
differentiation only, and for a scalar position \(P_*=1\).
Fix independent effective masses \(u_l=L_lY_lP_{*,l}\)
on \(\sum a_l^2/u_l=0\), all nonzero. The contribution of
the varying block to the numerator, apart from a nonzero
factor independent of its angles, is
\[
   \frac{v^t D^2_{Y,\mathrm{ang}}(Y^e Q)|_{Y=1}v}{P_*^e},
                \qquad v=(1,-(D^2P)^{-1}DP).
 \tag{4}
\]
Every other contribution is independent of these angles.

Expression (4) is nonconstant. Along a nonzero real log
direction let \(p_2,q_2>0\) be the normalized second moments
of \(P,Q\). Up to \(Q(1)/P(1)^e\) its constant term is \(e^2\)
and its quadratic coefficient is
\[
           (e^2/2-2e+1)q_2+e^3p_2/2 .
\]
Indeed the vector in the angular entries starts at minus the
log displacement, and \(P_*/P(1)\) starts at \(1-p_2 t^2/2\).
The coefficient is positive for \(e\ge4\). For \(e=2,3\)
the case is ordinary since the corrected case begins at four.
Then \(q_2<e^2p_2\), by the quadratic Casimir ratio
\((e\nu,e\nu+2\rho)/(\nu,\nu+2\rho)\) of the two irreducibles
on this component. This ratio follows by taking the trace
of the Casimir and using proportionality of invariant forms.
Again the coefficient is positive. Thus (3) has a genuine
pole at general nonzero masses on the denominator. No polynomial
selection can contain this irreducible part. Adding any of
the separated angular scalar roots does not remove that pole.

### Removing the frozen directions

At full angular identity a selection can therefore involve only
frozen angular roots. The chosen component's angular roots
are excluded as well as the part involving the masses.
To justify specialization, the first form on the height kernel
is invertible for general masses at identity. Factorizations
by a monic selection therefore specialize, and along the
preceding variation a selected factor divides the separated
angular polynomial by the irreducibility and pole argument.
At identity the angular constants at distinct positions are
separated by independent mass powers. Those within a single
position with two components differ by the [tensor moment
test](E7_ALL_ANGLES.md). The mass-only compressed part also
misses those constants for general masses. Indeed on the
height kernel of the diagonal mass forms the secular equation
is \(\sum a_l^2/(Z D_l-M_l)=0\) away from the unrestricted
mass eigenvalues. Fixing an angular root of position \(j\),
vary another mass. The rational function cannot vanish
identically. If the root equals the unrestricted mass root
at \(j\), the corresponding single omitted term of the
bordered determinant is nonzero instead. Repeating with
each simple component leaves no possible selected root.

This finishes the several-position assertion. With no angular
block and at least three scalar positions, the same crossing
proof gives irreducibility and (3) is still the trace. Its
special scalar cancellations are treated in the
[scalar argument](E7_ALL_SCALARS.md).
