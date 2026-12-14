# Review of E8 edge and angular tests

## Result and dependencies

For the [mixed E8 supports](E8_ALL_SESSION.md) the review found
no counterexample to the [curvature or shorter-edge tests](E8_ALL_EDGES.md),
the [outgoing angular tests](E8_ALL_ANGLES.md) or the
[terminal E6 pencil](E8_ALL_MINUSCULE.md). The independent
calculation below uses a single minuscule-character identity in
types A, D and E. It works with polynomials in the unbounded
mass exponent, including the entire corrected character. The
representation-theoretic inputs are the Weyl character and dimension
formulas, the Casimir eigenvalue and the usual invariant degrees.
The exclusions and certificates are project deductions.

Here is precisely how these tests enter the width bound.

1. By the [vertex result](E8_ALL_VERTEX.md), one simple full
   prime \(K\) receives the unique seven-dimensional prime of
   the active initial, together with all shared factors. The
   complementary product \(A\) can be normalized in lowering
   letters to constant term one. It has rational coefficients.
   Indeed absolute factors can be taken over \(\overline{\mathbb Q}\).
   Galois preserves dimension, the active initial, and hence the
   unique full prime \(K\) up to Laurent units. It preserves the
   normalized complementary product exactly. Weyl stability up to
   a unit is proved separately in the vertex result.
2. Setting all active letters to zero now leaves factors only of
   the specified angular product. In particular the only possible
   angular inversions on any final private component are those in
   §1 below. The curvature calculation uses the same restriction
   in its one-mass cases. No irreducibility assumption is needed
   for the pullback of \(K\) to an angular isogeny.
3. The shorter tests leave \(-1\) and the nonreal zeros of
   \(S_{d_i}\). The angular tests here supply part of the
   [longer-edge argument](E8_ALL_PATH.md), which removes the latter.
   This gives precisely the active-edge hypothesis of the
   [sevenfold width bound](E8_ALL_SIEVE.md). This review does
   not reprove the path expansions, scalar and two-letter
   exceptions, or the finite face sieve. In particular a single
   final \(T_2\) needs the next coefficient of the original
   determinant, and \(-1\) stays allowed.

## 1. Reconstructing the diagrams

In simple-root coordinates generate the 120 positive E8 roots
by starting from each simple root and adding a simple root at a
pairing of minus one. Height descent proves completeness.
With at least two active nodes, the number having active grade
one is the sum, over active parents, of the products of
attachment dimensions. All these attachments are minuscule,
also checked by the coefficients of roots of each connected
subsystem. Their dimension at rank \(r\) is at least \(r+1\),
with equality just for a defining chain or dual. Thus this
sum equals eight just for the simple supports. A shared
component or two components at one parent give strict excess.
This reproduces 225 mixed supports and 903 pointed edges.

For the longer tests assign every residual component to the
incident active vertex of least distance from the pointed
vertex in the tree. A parent with other active descendants
cannot be a last arrival. Its possible nonempty private lists
are \(T_2,T_3,T_5\). In a corrected list with a private
and a frozen shared component the possible size pairs are
\[
               (2,2),(2,3),(2,4),(3,2),(3,3),(3,4),(5,2).
\]
In particular the size ties here never require separating two
*private* eigenspaces. The second component is frozen. Ordinary
shared companions simply rescale the two forms at identity.
The remaining terminal shapes, counted by the parent with no
active descendant, are as follows.

| Shape | Occurrences | Possible inversions depending on these angles |
|---|---:|---|
| \(T_2\) | 326 | none |
| \(T_3\) | 61 | none |
| \(T_4\) | 18 | none |
| \(T_2T_3\) | 32 | \(T_2\) |
| \(T_2T_5\) | 4 | \(T_2\) |
| \(T_3T_5\) | 1 | both |
| Exterior square in size five or dual | 12 | none |
| Exterior square in size seven or dual | 1 | none |
| D5 half-spin | 4 | none |
| E6 minuscule | 1 | none |

A private component has \(|I|=1\) in the vertex exponents.
Thus the cap on its defining factor is the sum of ranks of
*other* private components of this parent minus one, truncated
at zero. The sole E6 occurrence is \(78\) pointed at 8. The
terminal \(T_4\) never needs a corrected term. The checker uses
tree distances to obtain these counts independently of the
costs of the shifted labels.

## 2. Minuscule character formula for the independent test

In a simply laced angular system let \(\omega=\omega_i\) be
minuscule. For the actual mass exponent \(N\), use
\(\delta=0\) for ordinary \(N=n\ge2\), and \(\delta=1\)
for corrected \(N=n+1\ge4\). The following identity also
applies to \(N=1,\delta=0\). For each \(\eta\in W\omega\)
put \(S_\eta=\{\beta\in\Phi:(\beta,\eta)=1\}\), of common
size \(h\). Then
\[
 \chi_{N\omega-\delta\alpha_i}
    = \sum_{\eta\in W\omega}
       e^{N\eta}
       \frac{C_{\eta,\delta}}{\prod_{\beta\in S_\eta}(1-e^{-\beta})},
 \qquad
 C_{\eta,0}=1,\qquad C_{\eta,1}=\sum_{\beta\in S_\eta}e^{-\beta}.
 \tag{1}
\]

Indeed group the Weyl numerator by right cosets of the
stabilizer of \(\omega\). The positive roots outside that
Levi are \(S_\omega\) by the minuscule hypothesis. Cancel the
Levi denominator in each coset. The residual sign and
\(\rho\)-shift cancel by Weyl alternation of the full
denominator. In the corrected case the Levi character with
highest weight \(-\alpha_i\), keeping its central character,
is minuscule. Every positive Levi root pairs with it as zero
or one by simple lacing and the choice of the Levi. Its orbit
is exactly \(-S_\omega\). To see transitivity, a member of
\(S_\omega\) other than \(\alpha_i\) must have a positive
pairing at a retained simple node, by expanding its squared
norm. Reflect there to decrease height. This proves (1).

For a tensor product apply (1) on each component and in the
corrected case sum the terms correcting exactly one component.
An alphabet frozen at identity contributes its true dimension
in each term. The formula calculates even the size-two
components and both exterior squares without Jacobi–Trudi
or interlacing.

### Exact jets

For a regular log direction \(X\), let \(u=(\eta,X)\),
\(r_\beta=(\beta,X)\), \(t\) a scalar, and let \(C\) be the
corresponding numerator in (1) evaluated on \(tX\). The
contribution to the \(j\)th moment is
\[
         j!\,[t^{h+j}]\
              e^{Nu t} C\prod_{\beta\in S_\eta}
                    \frac{t}{1-e^{-r_\beta t}} .
\]
Every coefficient is obtained exactly as a polynomial in \(N\)
of degree at most \(h+j\). Use \(X=4\rho^\vee+\alpha_i^\vee\).
For A of vector size at least three the invariant cubic is unique
up to scale, and its base value is nonzero on this direction.
The test is \(M_3(Q)M_2(P)-M_2(Q)M_3(P)\ne0\).
The same second moments separate the components on all three
private tensors. In E6 use degrees four and five in place of
three. The corresponding differences are strictly positive
for both colors, so the fourth- and fifth-degree coefficients
needed at the local determinant are nonzero. This comparison
uses the invariant spaces of the specified degrees in the
[local calculation](E8_ALL_MINUSCULE.md). They can also be
checked independently. On monomials of degree \(j=2,3,4,5\)
in six log coordinates the equations
\(f(x-e_i(Cx)_i)=f(x)\) for all six simple reflections
have joint ranks \(20,56,125,251\) over \(\mathbb F_{43}\).
Hence their rational invariant dimensions are at most
\(1,0,1,1\) respectively. The quadratic, its square and
the nonzero fifth moment attain the three upper bounds.

For D5 take the two regular directions \((5,4,3,2,1)\) and
\((6,4,3,2,1)\) in doubled spin coordinates. Recover \(a,b,e\)
from \(M_2=a\sum v_i^2\) and
\(M_4=b\sum v_i^4+6e\sum_{i<j} v_i^2v_j^2\).
The polynomials
\[
                 \alpha=b-3e+2a,\quad \beta=e-a,\quad
                 \alpha+10\beta
\]
are nonzero throughout both ranges. This includes the private
simple-spectrum test and all three conditions of the
[spin determinant proof](E7_ALL_BRANCH_SPIN.md). The ordinary
moments at \(N=2\) are \((280,1120,640)\), hence
\(\alpha=-240\) in the shorter test.

### Independent pole calculation

Superimpose a radial line on \(tX\) and take the constant
coefficient in \(t\) after the two radial derivatives. For a
type A module \(\bigwedge^a\mathbb C^m\), \(a=1,2\), take
\(v=(m-1,-1,\ldots,-1)\), \(y=-a/(m-a)\).
Remove the common radial factor \(b^{-aN}\), \(b^m=y\),
*after* differentiating. For E6 and D5 take \(v\) the
highest root and \(y=\sqrt{-1}\). Define
\[
 \begin{split}
 s&=(\eta,v),\qquad w_\beta=(\beta,v),\\
 p&=(s+a)/m,\quad q_\beta=w_\beta/m \quad\text{in A},\\
 p&=s,\quad q_\beta=w_\beta\quad\text{in D5 and E6},\\
 c_\beta&=y^{-q_\beta}e^{-r_\beta t},\quad
 D_\beta=\frac{t}{1-c_\beta},\quad D=\prod D_\beta,\\
 L&=\sum w_\beta(t-D_\beta),\qquad
 J=\sum w_\beta^2 D_\beta(D_\beta-t).
 \end{split}
\]
Thus \(L,J\) are the first and second radial log derivatives
of the denominator reciprocal, multiplied by \(t,t^2\).
Put \(C_j=\sum(-w_\beta)^j c_\beta\) in the corrected
case and \((C_0,C_1,C_2)=(1,0,0)\) otherwise.
The contribution is exactly
\[
 y^{Np}[t^{h+2}]\ e^{Nut}D
    \big\{C_0((Nst+L)^2+J)+2t C_1(Nst+L)+t^2 C_2\big\}.
 \tag{2}
\]
Each \(D_\beta\) is regular in \(t\) since \(X\) is regular.
This termwise constant coefficient gives the true specialization
because the full sum is a Laurent character, including on the
otherwise singular radial line.

In A, \(p=0,1\). Write the total as \(f(N)+y^N g(N)\),
also including any frozen companion dimensions. The two
polynomials \(f\pm g\) have common strict sign in the required
range. Since \(|y|<1\), the pole numerator never vanishes.
In E6 and D5, separate the four residues of \(N\) modulo four
in (2). The resulting rational polynomials are nonzero at
every allowed integer. The base radial second derivative
vanishes at each of the prescribed poles. At that point
all factors whose inversion is allowed in §1 are units.

In these checks a polynomial \(p\) is proved nonvanishing on
the integers \(j\ge j_0\) by checking successive values to
some \(j_1\) and verifying that every coefficient of
\(p(j_1+N)\) times \(p(j_1)\) is nonnegative. For the A
tangent comparison the only need to start this bound later
than the first allowed value is the corrected \(T_3\) alone,
whose \(N=4\) case is then separately nonzero. This is an
all-label certificate, irrespective of how many terms occur
in the actual irreducible characters.

## 3. Local selection and continuation

For the unrestricted **mass plus private** tests, the first
angular variation at a simple component of rank at least two
in A is the compression of a nonzero diagonal variation to
the trace-zero hyperplane. A vector orthogonal to the varying
entries would already be an ordinary eigenvector of a diagonal
matrix with distinct entries, impossible with coordinate sum
zero. This also proves simplicity, since any two-dimensional
eigenspace would contain such a vector. Rank one is immediate.
In D5 use the quadratic variation
\(\alpha\operatorname{diag}(\xi_j^2)+2\beta\xi\xi^t\)
up to a scalar and scalar shift. A vector orthogonal to
\(\xi\) gives the same contradiction at distinct nonzero
squares. The omitted mass row of a mass-zero eigenvector
would require precisely that forbidden orthogonality to
first order, with factor \((N-1)\rho\) times the base second
moment and angular ratio \(\rho>0\). Thus the one-component
pure angular minor has simple spectrum and is coprime to
the full block by expanding the border at each simple root.
There is no need to impose a gap between a mass root and
the angular spectrum at identity.

For the **pure angular** terminal test, a selected local factor
in A through a component eigenvalue must take the full block,
by the irreducible compressed-diagonal initial of the
[angular proof](E8_ALL_ANGLES.md). In the size-two tensor
case the smaller root at identity is distinct from that of the
other component, as checked in §2. For that smaller root the
pole is instead on the companion's trace-zero divisor.
There the companion complete function does not vanish
identically, by its generating series after setting \(e_1=0\).
In particular \(T_3T_5\), where both defining sums could be
inverted, never uses this size-two argument. The spin
irreducibility after adjoining square roots of letters is
valid because its spectral degree five is odd and the field
extension has degree a power of two.

For E6 we checked the [weighted determinant](E8_ALL_MINUSCULE.md)
using a third prime. With its notation \(B(u,x)\) is the
difference
\[
        \det(uC-T-(Cx)(Cx)^t)-\det(uC-T)
\]
by the rank-one determinant identity. In characteristic 43 the
following checks hold.

* \(x=(36,39,0,40,31,3)\) gives degree four with leading
  coefficient 14. This gives primitivity because the general
  quintic coefficient is \(-\det(C)q\) with \(q\) of rank six.
* \(x=(41,18,34,15,18,13)\) gives the irreducible quintic
  \(18u^5+41u^4+8u^3+10u^2+23u+42\).
* \(x=(6,30,23,39,2,41)\) gives a simple root \(u=35\).

The first two checks give irreducibility over the prime
field. A conjugate splitting over its algebraic closure
would force the rational point of the third check to be
singular. The lift of absolute irreducibility uses positive
weighted homogeneity of the factors to avoid a constant
reduction of a nonconstant factor. Despite its spectral
degree five this initial excludes a local factorization
of the **sixth-degree** determinant. Indeed the initial of
each local nonunit has positive weight, and their product
would factor \(B\). The pencil at identity has a single
spectral value of multiplicity six and nonzero leading
coefficient. A monic selection of smaller positive degree
and its complementary factor would both be nonunits there.

In each radial continuation one needs the selected factor
to contain the indicated root first on the germ and then over
the line. On a selected whole block the other factor is a
unit near the root, or its first term stays nonzero along
the simple radial branch. The line root is rational by the
fixed-line symmetry, so the germ identity extends rationally
on the line. Pulling back to a connected finite cover through
identity preserves both the local coordinates and the pole.
A monic equation regular at that pole cannot contain this
root.

## 4. Curvature and shorter strings

At a curvature zero the angular restriction of a normalized
factor cannot absorb its first displacement. Indeed the
displacement is linear in the masses after dividing by
the angular leading factor. This factor is nonzero at
identity by the separated initial, and away from the angular
restrictions it is a unit. The shear gives the reciprocal
of the height contraction. With at least two masses the
denominator \(\sum a_l^2/m_l\) vanishes somewhere on the
mass torus. With one mass the angular factor in the reciprocal
becomes
\[
             P-(DP)^t(D^2P)^{-1}DP .
\]
The checker finds exactly \(13@1,\ 24@2,\ 78@8\).
The three cocharacters of the [shorter-edge note](E8_ALL_EDGES.md)
split off a radial line by symmetry. After clearing common
monomials the radial second polynomial has positive degree,
nonzero constant and is coprime to the product of the base
character and its first derivative. In \(24@2\) only the
first alphabet varies, keeping the other at identity. Thus
every case forces vanishing of the scalar \(\Delta\) there.

As a check put \(v=S_d/n,\ n=d+1\). The curvature equation
gives \(v^2=x^{n-1}\),
\(x=(1-nv)/(v^2-nv)\), and
\(\partial\log S_d=(nv-1)/(v+1)\). The numerator of
\(\Delta\) on clearing \((v+1)(v^2-2nv+1)\) is
\[
       -(v-1)v\big((a_i-n)(v+1/v)+2a_i-(n+1)c_0+n^2+1\big).
\]
There is no nonzero curvature root on the unit circle, by
strictness of the triangle inequality there except at one,
where the variance is positive. In particular none of the
cancellations uses a zero divisor at a candidate root.
Since \(a_i>n\), \(v+1/v\) is rational. A nonreal \(v\)
would have modulus one, so \(v\) and \(x\) are real. Now the
[negative-real calculation](E7_ALL_EDGES_REVIEW.md) gives
only \(n=3,5\) and \(3a_i-2c_0=d-1\), impossible as stated
in the shorter-edge note.

At a nonreal shorter root, the pivot proof uses the six
residual directions and a later active mass. The projection
onto the first masses and all their incident angles is onto
by that later height entry. Positivity on this projection
and on its kernel respectively gives the orders \(12-e,12\)
with no assumption of positivity at the original complex
edge. The first layers can absorb their nonzero phases
into the independent masses. Additivity then forces the
maximum order increase on the normalized factor separately.
The selected roots grow at most as the square root of the
common later-mass scale \(\tau\) by the weighted coefficient
degrees. Min-max for the real symmetric pencil leaves them
bounded as \(\tau\to+\infty\). Thus its monic selection
has constant coefficients in \(\tau\). The constant root
is real at positive \(\tau\), so taking the Hermitian
pairing at \(\tau=\mathrm i\) forces a vector in the
kernel of the positive semidefinite correction. At shared
angles equal to identity this leaves only the private
angles and the vanishing first height, by projective
specialization. In particular a single first mass loses
its coordinate before any eigenvalue-coincidence argument.

Here are the independent height checks. With
\(k_s=4Q_s(1)/P_s(1)^2\), Weyl dimensions give
\(\sum 1/k_s<1\) in every case. This ensures the center
irreducibility criterion. For a private component at \(s\)
of fundamental weight \(\nu\), Casimir comparison gives the
normalized ratio
\[
              r=k_s\,\frac{(\nu,\nu)+(\nu,\rho)}
                              {(\nu,\nu)+2(\nu,\rho)} .
\]
Counting private occurrences gives \(115,40,5,6\) defining
alphabets in sizes \(2,3,4,5\), three exterior squares in
size five and one half-spin. There is no equality between
two of these ratios on a single mass. In the one-mass case
\(r\ge1\), including \(35/32\) for half-spin. The mixed
mass equation would require \(r=c=d/(d+2)<1\).
Here the extra outer square contributes only to a term in
\(\xi\xi^t\) for the spin variation, so the preceding
orthogonality argument still works.

With multiple masses, center irreducibility excludes a generic
coincidence with an angular root. It also forces the center
eigenvectors to couple to the height, by conjugacy of all the
simple roots. The first mass correction at an angular root
uses the two necessary equalities of the
[height calculation](E7_ALL_EDGES_REVIEW.md), §4.
Only the following occurrences have
\(1/r+\sum_{b\ne s}1/k_b>1\). The last columns give, for
one offending other mass, the forced ratio and its actual
upper bound over all positive labels on the given support.
A comma in the support column combines equal tests.

| Support | \(i,s,b\) | Private shape | Forced \(d_i\) | Forced \(a_b/a_s\) | Upper bound |
|---|---|---|---:|---:|---:|
| 14 | 4,5,2 | \(T_4\) | 12 | 9/8 | 5/8 |
| 15 | 5,4,6 | \(T_2\) | 48 | 9/8 | 5/8 |
| 15 | 5,6,4 | \(T_3\) | 45 | 50/27 | 5/3 |
| 38 | 3,4,1 | \(T_2\) | 40 | 5/8 | 7/20 |
| 47,478 | 4,3,2 | \(T_2\) | 24 | 1 | 3/4 |
| 48 | 4,3,2 | \(T_2\) | 16 | 1 | 3/4 |
| 57,578 | 5,4,6 | \(T_3\) | 40 | 25/32 | 2/3 |
| 58 | 5,4,6 | \(T_2\) | 24 | 8/9 | 2/3 |
| 58 | 5,4,6 | \(T_3\) | 15 | 25/24 | 2/3 |
| 68 | 6,5,7 | exterior square | 56/3 | 49/48 | 3/5 |

In the last case even the forced label is impossible. The
ratio test alone gives a strict contradiction on every row.

## Reproduction

Run the self-contained [checker](tools/check_e8_all_angles_review.py)
from the borel directory.

~~~sh
sage -python tools/check_e8_all_angles_review.py
~~~

The checker implements exact moment, arithmetic and diagram
tests. The selection implications above are arguments in
characteristic zero, independent of the finite examples used
for the irreducibility certificate.
