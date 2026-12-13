# A single transposition for every irreducible Springer–Cayley map in F4

This is the second proof route in the [classification](F4_CLASSIFICATION_SESSION.md).
It answers a question left open by the permutation proof. An
irreducible critical divisor can map several-to-one onto an
irreducible branch divisor. Even odd sign would allow three or
five simultaneous folds. Here the degree on that divisor is one.

## 1. Statement

Work over the complex numbers. Use the simply connected simple
group of type F4, a maximal torus \(T\), Bourbaki numbering from
the long end, and a nonzero dominant integral weight
\(\lambda=\sum d_i\omega_i=\sum a_i\alpha_i\).
Write \(N=N_\lambda\) for the generic degree, \(D\) for torus
logarithmic differentiation and
\[
       \Phi=\chi_\lambda,\qquad F=D\Phi,\qquad J=\det D^2\Phi.
\]
The trace form is nondegenerate. Identifying the dual Cartan
with the Cartan using that form gives exactly the torus map of
[Kostant–Michor, §3](https://arxiv.org/pdf/math/0109066) in
[Rogers's coordinates](https://arxiv.org/pdf/1701.01538).
This change of frame is invertible. All degrees and permutations
below count actual inverses on the original torus.

**Theorem (project deduction).** Write \(J=\Theta^2 K\) up to
Laurent units as in [the determinant theorem](F4_CLASSIFICATION_SESSION.md),
§2. Let \(C=V(K)\) and \(B_\lambda=\overline{F(C)}\).
Then
\[
                   \mathbb C(B_\lambda)=\mathbb C(C)
                     \quad\text{under pullback by }F .
\]
The ordered branch \(B_\lambda\) is irreducible and nonconical.
At its general point there is a finite neighborhood with exactly
one ramified inverse. Its local analytic map is the square map
in one coordinate times the identity in the other three.
The geometric fiber there has one point of length two and
\(N-2\) points of length one. In particular a meridian acts
as one transposition. These conclusions hold for all fifteen
nonempty supports, with no bound on the labels.

Here and below **general** means on a dense Zariski open. This
statement concerns the nonconical branch. It neither asserts
finiteness at every target nor describes exceptional values on
this branch or the sheets lost at infinity over other divisors.

## 2. Why the comparison is decisive

The [determinant proof](F4_CLASSIFICATION_SESSION.md), §2,
gives a single remaining prime of multiplicity one. The factors
of \(\Theta\) map into root lines. The local vertex fold below
makes the image of \(C\) a hypersurface, with normal pairing
nontrivially with position. In particular this branch is
nonconical. [Divisorial escape](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
lies in homogeneous hyperplanes, by taking the residue of
\(d\Phi=F\cdot d\log t\) along a boundary divisor. Equivalently
one may take the graph closure in a complete toric compactification
and remove the image of its boundary. This gives a finite
neighborhood of the generic point of \(B_\lambda\).

The restriction \(C\to B_\lambda\) is generically finite and
separable. Shrink to the open of smooth points and full tangent
rank for this restriction. At every critical point there the
full derivative has corank one, its kernel transverse to \(C\).
The determinant has a simple zero. In three local coordinates
given by submersion and one remaining coordinate, the first
derivative of the remaining output in that coordinate therefore
has a simple zero in the fiber direction. The implicit function
theorem and a local square root of a unit give the stated fold.

If the degree on \(C\) were greater than one, follow a general
moving fold in a vertex chart. Its target would have another
critical inverse even after passing to Puiseux series in the
vertex parameter, over the algebraic closure of the parameter
field. Indeed the scaled fold persists by the implicit function
theorem. A relatively open part of this critical divisor maps
to a relatively open part of the branch, so this construction
sees its generic point. The second inverse need not stay in
that chart. Both must, however, have **the same target normal**.
The symmetric log Hessian kills this normal at each. This gives
an extra system of equations beyond equality of the target values.

The next sections exclude all such second points. They also give
a reading order for the proof. The arguments about the permutation
group in §6 are consequences and are not used to count folds.

## 3. The vertex comparison

For a single positive label use [the four-ray proof](F4_SINGLE_RAYS.md).
The outer rays are §§1–6 and the inner ones §§7–12.
The inactive first-layer torus may be described on a cover.
The radial and angular identifications there must be made
simultaneously. That proof includes these identifications,
the vertices of opposite sign and the higher poles.

For at least two positive labels put
\[
  S=\{i:d_i>0\},\qquad
  A=\sum_{i\in S} a_i,\qquad
  (a_i)=
  \begin{pmatrix}2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2\end{pmatrix}(d_i).
\]
Use \(x_i=t^{-\alpha_i}=\epsilon^{1_{i\in S}}z_i\).
After extracting the leading monomial, the character starts
\(1+\epsilon U+\cdots\). Use the distinguished critical component
of the transverse first layer from [the mixed proof](F4_MIXED_GEOMETRY.md),
§§1–3 and 7, including its extra-factor check on 13.
The limiting projective normal is general in \(\ker\lambda\).
After a Weyl transformation into a competitor's chamber,
write \(m\) for the transformed leading weight. With \(v\)
the moving normal the target satisfies
\[
  y=\epsilon^{-A}(m+\epsilon Y+\cdots),\quad
  v\to v_0\in\ker m,\quad
  v\cdot y\sim\epsilon^{1-A}P(v_0)/A,\quad
  P(v_0)=v_0\cdot Y\ne0 .
\]
The last formula follows by differentiating along the branch.
It also proves nonconicality.

Let \(c_i\ge0\) be the new simple gap orders and \(h=\sum a_i c_i\).
The [height theorem](F4_HEIGHT_REDUCTION.md) excludes \(h\le A\).
At equality, differentiating the scalar normal pairing forces
the shortest path from each node to any active node to cost at
most one. Integral vertices in the resulting difference inequalities
reduce nonmonomial faces to strings and complete homogeneous
rows. The curvature tests exclude them. For a monomial the
remaining two charts are separated on **all** radial slices and
the selected fold is locally injective on its critical divisor.

If \(h>A\), the face and its full gradient must vanish, by
pairing with the order vector. Angular dimension zero or one
is impossible. In dimension two or on a disconnected facet use
[the mixed face proof](F4_MIXED_FACES.md), with
[the signed B2 check](F4_CLASSIFICATION_AUDIT.md), §5.
This includes trivial factors. For the disconnected strict case
read [the original face calculation](F4_SINGLE_FACE_REVIEW.md)
together with [the first-change audit](F4_POLAR_REVIEW.md), §1.
In particular one must allow a later linear change when the
first change preserves a triple. The [cubic test](F4_CUBIC_POLAR.md)
uses the full character equation, including the removable drift
on denominator walls. Only connected facets remain.

## 4. Two different degree tests for an escaping point

Let \(e\) denote the radial vector normalized to have omitted
simple gap one, \(a\) its height, \(E=e^\perp\). Write
\(t=u^{-e}t_*\exp Z\), with \(Z\) approaching zero at a
candidate angular center. Put \(p=\operatorname{ord}_\epsilon u\),
\(\delta=1/p,\ d=a-A\delta>0,\ \gamma=d+\delta\).
When the center is fixed as the normal varies, the competing
critical point gives a critical **value** of an angular polar
up to a controlled error. The degree of the leading coefficient
cannot exceed the number of polar solutions counted with length.
This can be proved even for a nonreduced polar algebra, using
its characteristic polynomial. The orders of the errors must
be checked on the entire deformation from the approximate
critical equations to the exact ones.

* **When \(m(e)\ne0\)** one can use \(\ker m\) for angular
  coordinates, and the leading radial coefficient is constant.
  Use [the polar comparison](F4_SINGLE_FACE_REVIEW.md), §5,
  with [the parameter justification](F4_POLAR_REVIEW.md), §2.
  The necessary coefficient degree is \(bA/g\) for
  \(g=\gcd d_i\), by [primitive slices](F4_SUPPORT_DEGREE.md)
  and [the Gauss count](F4_GAUSS_COUNT.md). Here \(b\) is the
  degree of the projective normal map after active scaling.
  The least possible \(bA/g\) is 14 over all these supports,
  and at least 38 with all three retained labels positive.
  One must use the correct entry for each length comparison.
* **When \(m(e)=0\)** that prescription is invalid.
  Write \(v_0=w+s e,\ w\in E\cap\ker m,\ f=P^A\).
  In this case the angular order is \(d\) and the radial order
  is \(\gamma\). With \(\epsilon\sim\beta u^\delta\) and
  displacement of order greater than \(\delta\), the constant
  is \(r=\beta^{1-A}P_s\), not necessarily \(\beta\).
  The perturbed normal coordinate
  \(\tau=-(A-1)\beta P/A\) obeys
  \(\tau^{A-1}=\mathrm{const}\cdot f_s\).
  The critical-value coefficient
  \(B_*=-\tau\beta^{-A}/(A-1)-rs\) has derivative
  \(\partial_\tau B_*=\beta^{-A}\). It recovers \(s\)
  and \(f\). By [the orthogonal proof](F4_ORTHOGONAL_SUPPORT.md)
  its degree over \(\mathbb C(w,\tau)\) is exactly
  \[
           D_e=[\mathbb C(w,s,f):\mathbb C(w,f_s)] .
  \]
  That proof gives \(D_e>8\) except possibly on 34 at
  \((d_3,d_4)=(1,1),(1,2)\). In those cases the relevant
  small frequencies must be tested directly. For fixed
  centers there is also [a first-shift obstruction](F4_CLASSIFICATION_AUDIT.md),
  §18, giving \(\gamma>1\) without assuming large displacement
  order.

For example, if the central angular jet has degree \(j\) and
its polar is a smooth projective curve, the local length is
\((j-2)^3\). In the second case the corresponding comparison
uses \(p>j-2\). A polar with a critical line cannot be treated
this way. Instead the [transverse count](F4_PARTIAL_BASES.md),
§§6–7 and 13, counts solutions by taking the norm of the
remaining derivative on the transverse algebra. In the
perpendicular case a shrinking cylinder controls the error
term. Moving centers have to be excluded or fixed before one
can use any degree bound for a fixed center.

## 5. Exhaustion of the two connected facets

Write \(n_i=d_i+1\). Omitting node 4 gives B3 and omitting
node 1 gives C3. On a finite angular coordinate cover the
leading numerator has three rows \(V(x)=(\sin k_jx)_{j=1}^3\)
at three angular arguments, with
\[
\begin{array}{c|c|c}
 & (k_1,k_2,k_3) & \text{first common shift}\\ \hline
 B_3 &(n_1+n_2+n_3/2,\ n_2+n_3/2,\ n_3/2)&n_4/2\\
 C_3 &(n_4+n_3+n_2,\ n_3+n_2,\ n_2)&n_1 .
\end{array}
\]
The first changed numerator occurs at radial order equal
to the omitted shifted label. Always divide by the vanishing
angular Weyl denominator factors, called pins in the proofs.
A base is an argument at which the whole sine row vanishes.
A nonzero row is stationary if its projective first derivative
vanishes. Three bases have at most two projective cosine sign
rows, by clearing the common frequency denominator and taking
the parity of the integer multiple of the primitive base period.
The following table places every possible angular limit.

| Angular condition | Required arguments |
|---|---|
| Three bases, two projective signs | [Two signs](F4_TWO_SIGNS.md), including all pins and both radial pairings |
| Three bases, one projective sign | [Polar analysis](F4_POLAR_REVIEW.md), §§4–10, 19, 21, 24, 26–27. At a tie with surviving gradient use [the two-term obstruction](F4_TIED_POLAR.md). |
| Three nonzero, proportional, stationary rows | [Three frequencies](THREE_SINE_RIGIDITY.md) and [polar analysis](F4_POLAR_REVIEW.md), §§12–15, 19, 21, 24–25 |
| Off the denominator, one or two bases | [Partial bases](F4_PARTIAL_BASES.md), §§1–9 and 10–13 |
| Off the denominator, no bases, excluding the stationary proportional triple | [Nonzero rows](F4_NONZERO_ROWS.md), §§1–10, and [independent extensions](F4_CLASSIFICATION_AUDIT.md), §§10, 12, 16 |
| On the denominator, zero to two bases, excluding the stationary proportional triple | [Row classification](F4_POLAR_REVIEW.md), §16. Use §§19–22 for the low-order jets. The one-wall pair of aligned bases is detailed below. |

For that last pair let \(j\) be the order of the remaining
coefficient on the third-angle axis after the transverse binary
cubic has been removed. The possibilities are \(0,1,2\).
For \(j=0\) even the limiting third angle might vary. Use
[the polar analysis](F4_POLAR_REVIEW.md), §§17, 20, 23.
For \(j=1,2\), use [the independent calculation](F4_CLASSIFICATION_AUDIT.md),
§15 for nonzero radial pairing and §§18–19 for zero radial pairing.
Both include the cases with omitted ordinary label zero.
These results finish the exhaustion. In particular there is no
assumption that an angular singularity is isolated, that the
highest weight is regular, or that the normalized volume counts
all inverses.

## 6. Consequences and independence of the two routes

The assumed second ramified point has now been excluded.
This proves the theorem. Over a regular semisimple target
a group inverse commutes with that target by equivariance,
so lies in its unique centralizing torus. The derivative
on orbit directions is invertible there. Equivalently one
can trivialize locally by a choice of conjugating frame.
The ordered branch meets the regular semisimple locus since
it is nonconical. The quotient by \(W\) is étale there,
and each inverse downstairs has a unique representative over
a chosen ordered target. Thus the generic transposition also
holds along the corresponding branch on the Weyl quotient
and on the Lie algebra. This argument gives no additional
claim on nonregular targets.

Here is the short group argument. Choose a finite étale open
in the ordered target. The full cover is connected, and the
identity gives a holomorphic inverse near zero by the trace
form. Kill the normal subgroup generated by the meridians of
nonconical deleted divisors and act on its orbits. Filling those
divisors makes this action factor through the complement of the
remaining cones. Every loop in that complement can be moved
near zero by scaling, then perturbed off the other deleted sets.
The section fixes a sheet there. Transitivity implies that
there is just one orbit. This is [the conical inertia lemma](CONICAL_INERTIA_THEOREM.md).

All nontrivial meridians used to generate this transitive
subgroup are conjugates of a single transposition. Join the two
letters of each by an edge. The graph is connected and its
edge transpositions generate \(S_N\). Pullback to the ordered
Cartan already realizes this group, so neither the Weyl
quotient nor the full Lie algebra can enlarge it. This proof
uses no finite doubly transitive group classification or parity
count. Conversely the [permutation proof](F4_CLASSIFICATION_SESSION.md),
§3, does not need a count of folds. Both use the determinant and
the geometry of a selected fold. They are not independent proofs
of those shared inputs.

## 7. Evidence and scope

[Independent geometric checks](F4_CLASSIFICATION_AUDIT.md)
cover the ray and mixed arguments, the precise support bounds,
the moving-center tests, and the first-shift calculation.
[The arithmetic check](F4_FREQUENCY_AUDIT.md) replaces the
height inequality in the three-frequency lemma by a resultant
argument. Additional exact checks include
[the nonzero-row and tied jets](tools/check_f4_nonzero_rows.py)
and [the degree equations](tools/check_f4_orthogonal_support.py).
See the [replay record](irreducible-monodromy-verification.json)
for the full list of executable checks. They test algebra,
finite lists, and local coefficients. They do not certify
the geometric deductions or resolve priority. This is a
research proof with internal cross-checks.
