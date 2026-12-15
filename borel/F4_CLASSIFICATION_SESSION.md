# Classification of Springer–Cayley inverse monodromy in F4

Research record for 11 December 2026, 7:49:10–10:49:10 pm
Chicago (12 December 01:49:10–04:49:10 UTC).
All results below concerning the permutation groups, determinant
refinement and branch recovery are project deductions. This is an
internal mathematical audit, with some separate implementation
checks. It is not a claim of priority or external verification.

## The answer

Let \(G\) be simple simply connected of type F4 over \(\mathbb C\),
\(T\subset G\) a maximal torus, \(\mathfrak t\subset\mathfrak g\)
their Lie algebras, and \(W\) the Weyl group. Take **any**
\[
              \lambda=d_1\omega_1+\cdots+d_4\omega_4,\qquad
              d_i\in\mathbb Z_{\ge0},\qquad \sum d_i>0
\]
in Bourbaki order, with long simple roots at 1 and 2. For the
irreducible \(\rho_\lambda\) with character \(\chi_\lambda\) put
\[
 \begin{split}
 b_\lambda(X,Z)&=\operatorname{tr}(d\rho_\lambda(X)d\rho_\lambda(Z)),\\
 b_\lambda(\theta_\lambda(g),Z)
       &=\operatorname{tr}(\rho_\lambda(g)d\rho_\lambda(Z)).
 \end{split}
\]
Let \(N_\lambda\) denote its generic degree.

**Classification theorem.** Each of
\[
 T\longrightarrow\mathfrak t,\qquad
 T/W\longrightarrow\mathfrak t/W,\qquad
 G\longrightarrow\mathfrak g
\]
induced by \(\theta_\lambda\) has geometric monodromy
\(\boxed{S_{N_\lambda}}\) on its **actual** generic inverse points.
For any finite list of distinct nonzero highest weights over the
same target, the joint group is the product of these symmetric
groups. There are no omitted weights and no lower bound on a
positive label. Repetition of the same map gives the same action
on its copies. The center of F4 is trivial, so no central
translation or inversion pairs need to be restored.

In everyday terms, start at a general target and label all its
solutions. Continuing the solutions along loops gives every
permutation. With several distinct representations one can
prescribe a permutation for each of them independently.

**Stronger branch conclusions.** The ordered inverse problem
has exactly one nonconical branch hypersurface \(B_\lambda\).
Over its general point there is **exactly one ordinary fold**.
The map from the residual critical divisor to that branch is
birational. A meridian exchanges two actual inverse points
and fixes every other one. The reduced
hypersurface determines \(\lambda\) even after a complex affine
change of coordinates. Its full affine symmetry group is \(W\).
In the Lie algebra the corresponding symmetry group is
\(\pm\operatorname{Ad}(G)\). See §§4–5 for the precise extension
to lists with changed targets.

**Two proof routes.** The permutation proof in §3 gives odd
sign. The separate [single-fold proof](F4_SINGLE_FOLD_GUIDE.md)
proves the exact ramification count by controlling all competing
critical points. Together with conical inertia it gives a second
proof of the permutation result without the finite doubly
transitive classification. The determinant and selected local
fold are shared inputs.

**Boundary of the claim.** We do not claim a universal closed
formula for \(N_\lambda\), properness,
a classification of special fibers, or the analogous assertion
in E6, E7 or E8. The general problem for all types remains open.

## 1. Published starting point, coordinates and degree

The construction and the restriction of the degree problem to
a maximal torus and its Weyl quotient are due to
[Kostant and Michor, §§2–3, in particular Corollary 3.3](https://arxiv.org/pdf/math/0109066).
The explicit coordinates are [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).
In an integral character basis, for weights \(\mu\) of multiplicity
\(m_\mu\), logarithmic differentiation gives
\[
 \Phi=\sum_\mu m_\mu t^\mu,\quad
 F=D\Phi=\sum_\mu m_\mu\mu t^\mu,\quad
 H=D^2\Phi=\sum_\mu m_\mu\mu\mu^t t^\mu .
\]
The restriction of \(\theta_\lambda\) is \(H(1)^{-1}F\) in
the dual tangent frame. The orbit of \(\lambda\) spans,
so \(H(1)\) is nonsingular. Thus the map is dominant with
finite reduced generic fiber. After choosing one invariant
inner product for all representations, the trace forms differ
by positive scalars, as required by the comparisons below.
The zero weight alone would give neither this form nor a
generically finite map.

The strongest ordered conclusion already gives the other two.
Equivariance makes \(g\) commute with \(\theta_\lambda(g)\),
so at a regular semisimple Cartan target all group inverses lie
in \(T\). Ordering that target recovers the inverse problem
on the simultaneous quotient as well because the Weyl action
there is free. Each larger base therefore realizes all the
ordered permutations on the same number of points.
See [the geometric audit, §3](F4_GEOMETRIC_AUDIT.md) and
[the Lie algebra argument, §1](F4_LIE_RIGIDITY.md).

For an exact specification using only input labels take four
independent target indeterminates \(y\). The answer is of degree
\[
 N_\lambda=\dim_{\mathbb Q(y)}
 \mathbb Q(y)[t_1^{\pm1},\ldots,t_4^{\pm1}]
                /(F_1-y_1,\ldots,F_4-y_4).
\]
To compute it in finitely many steps, obtain the finite character by
highest-weight recursion, adjoin an inverse of \(t_1t_2t_3t_4\),
compute a Gröbner basis and count standard monomials. The
generic finite algebra is separable in characteristic zero.
One may also use [weight moments](WEIGHT_MOMENT_ROTATIONS.md)
and the [face criterion](FACE_NONDEGENERACY_CLASSIFICATION.md).
The normalized volume bound used in the proof is only an
upper bound in general. The [earlier fundamental results](F4_FUNDAMENTAL_MONODROMY.md)
give the following checks.

| Highest weight | Representation dimension | Generic inverse action |
|---|---:|---:|
| \(\omega_1\) | 52 | \(S_{384}\) |
| \(\omega_2\) | 1274 | \(S_{4992}\) |
| \(\omega_3\) | 273 | \(S_{1128}\) |
| \(\omega_4\) | 26 | \(S_{96}\) |

The character, its coefficients and all equations are fixed.
The variable parameters are target values. A result about
independent generic coefficients in Laurent systems would not
give this conclusion.

## 2. The determinant theorem without label restrictions

For \(x_i=t^{-\alpha_i}\), write \(x^\beta=t^{-\beta}\).
Let \(n_i=d_i+1\), and set
\[
 m_L=\gcd(n_1,n_2,n_3,n_4),\qquad
 m_S=\gcd(2n_1,2n_2,n_3,n_4),\qquad
 \Theta=\prod_{\beta>0}\frac{1-x^{m_{\mathrm{length}(\beta)}\beta}}
                              {1-x^\beta}.
\]
Each ratio means the polynomial geometric sum, equal to one
when its length parameter is one.

**Theorem.** In \(\mathbb C[P]=\mathbb C[Q]\), up to a nonzero
constant and a Laurent monomial,
\[
                  \det H=\Theta^2 K,
\]
where \(K\) is a single reduced irreducible Laurent polynomial.
The prime \(K\) is Weyl stable up to units. The factors of
\(\Theta\) have images in root lines. On a chamber wall the
only nontrivial possibility is
\(\Theta=\prod_{\beta>0,\ {\rm short}}(1+x^\beta)\)
when \(d_3,d_4\) are both odd.

The binomials are forced by pairing terms of the Weyl numerator.
On such a hypersurface \(\Phi\) vanishes and \(D\Phi\) is normal
to it, hence in a fixed root line. The tangential three-by-three
block of the log Hessian vanishes there, forcing at least two
powers in its determinant. Exactness and irreducibility of the
rest are the substantive assertions. For the edge orders see the
[exact binomial proof](WALL_F4_BINOMIAL_EXACT.md) and
[strict review](F4_STRICT_REVIEW.md). On the walls one inactive
node gives \(m_L=1\) and \(m_S\mid2\), explaining the test
above.

### Where each support is proved

The support records positions with positive **ordinary** labels.
The earlier [wall report](EXCEPTIONAL_WALL_SESSION.md) gave
the individual monodromy theorem on eight supports, and elsewhere
up to one unspecified finite exceptional set. The new work
removes that qualification on \(12,34,13,24,14,124,134\).
It also sharpens determinant results on \(23,123,234\).

| Supports | Proof of the complete determinant statement | Independent route or audit |
|---|---|---|
| \(1,4\) | [End rays](WALL_FOLD_F4_END.md) | [Ray review](F4_RAY_REVIEW.md) |
| \(2,3\) | [Inner rays](WALL_FOLD_F4_INNER.md), with the [fundamentals](F4_FUNDAMENTAL_MONODROMY.md) for label one | [Ray review](F4_RAY_REVIEW.md), including direct smoothing for label one |
| \(14\) | [Vertex calculation](F4_MIXED_VERTEX.md) | [Mixed audit](F4_INDEPENDENT_REVIEW.md) |
| \(13,24\) | [Vertex](F4_MIXED_VERTEX.md) and [separated supports, §6](F4_MIXED_UPPER.md) | [Mixed audit, §6](F4_INDEPENDENT_REVIEW.md) |
| \(12,34,124,134\) | [Vertex](F4_MIXED_VERTEX.md), [upper strings](F4_MIXED_UPPER.md), [lower strings and moving faces, §§2–3](F4_MIXED_EDGES.md), [triangle](F4_MIXED_TRIANGLE.md) | [Alternative sign test](F4_MIXED_SIGN_ALTERNATIVE.md) and [mixed audit](F4_INDEPENDENT_REVIEW.md) |
| \(23\) | [Middle width proof](WALL_F4_MIDDLE.md) followed by [exact exclusion](F4_MIDDLE_EXACT.md) | [Independent audit, §7](F4_INDEPENDENT_REVIEW.md) |
| \(123,234\) | [One-end width proof](WALL_F4_ONE_END.md), [paired elimination, §1](F4_MIDDLE_EXACT.md), [one-end refinement](F4_ONE_END_EXACT.md) | [Independent audit, §8](F4_INDEPENDENT_REVIEW.md) |
| \(1234\) | [Strict proof](F4_UNRESTRICTED_DETERMINANT.md) | [Strict alternative](F4_STRICT_REVIEW.md) |

The common starting calculation is [Cauchy–Binet on root paths](WALL_DET_NEWTON.md).
It assigns the first nonmonomial layer to one simple prime,
with a smoothing calculation when that layer splits. This is
where interpreting a factorization on an auxiliary angular
cover as one on the original torus could lead to a wrong answer.
The remaining product has the orbit hull of a dominant weight.
Its labels are the degrees on the simple edges. Single-root
strings and two-variable faces constrain those degrees and
how any proposed edge zero would move with the other letters.
The final finite exclusions use the degree and leading-to-constant
ratio of a possible divisor, preserving its two extremal terms
under reduction. No step infers irreducibility of a multivariate
polynomial just from a short list of tested weights.

For \(23\) the remaining finite argument has 122 complementary
vectors over 78 weights. They are all excluded on two rank-three
facets, both by alternants and by a separately reconstructed
Demazure test. On \(123,234\) the GL3 factorization input is
[Rajan, Theorem 2](https://www.ams.org/tran/2014-366-12/S0002-9947-2014-06080-7/S0002-9947-2014-06080-7.pdf#page=3).
The independent review also gives a direct trinomial proof.
On \(13\), an audit corrected two intermediate signs in the
comparison of displacements. The corrected slopes still separate.

### A second route to the permutation conclusion

The proof of the seven new groups is independent of the final
exact determinant refinement. The [upper](F4_MIXED_UPPER.md)
and [lower](F4_MIXED_EDGES.md) bounds give a dichotomy. Either
the distinguished prime has width at least three times the
weight hull in some direction, or every other prime is
contracted. The only extra vectors to test after these bounds
are 31 over 13 weights. The additional weight \(1011\) has just
the forced complement. Three independent calculations give
the exclusion, using [alternant moments](tools/check_f4_mixed_finite.py),
[Freudenthal multiplicities](F4_FINITE_AUDIT.md) and
[a single Demazure line](F4_INDEPENDENT_REVIEW.md).
The width case uses [adjunction](WALL_ADJUNCTION.md), reviewed
in [the geometric audit](F4_GEOMETRIC_AUDIT.md). Using the
stronger determinant theorem allows one to skip this dichotomy
and adjunction entirely.

## 3. From the prime to the permutation group

The critical determinant theorem is a statement in the source.
To prove the group one needs more. Here is the common logic,
with explicit proof locations.

1. **Locate actual branches.** For a toric escape of a solution
   toward a general affine divisor, taking the residue of
   \(d\Phi=F\cdot d\log t\) gives \(\langle F,w\rangle=0\)
   for a nonzero order vector \(w\). Thus all divisorial
   [escape](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) occurs on
   hyperplanes through zero. The identity gives a local section
   at zero. The [conical inertia argument](CONICAL_INERTIA_THEOREM.md)
   shows that nonconical branch meridians normally generate a
   transitive subgroup. The inverse degree exceeds one by the
   specializations below. Only \(K\) can supply that branch.
   Its simple determinant multiplicity gives generic index two
   over its image, by separability and the local different in
   characteristic zero.
2. **Separate selected inverse sets at the highest weight and
   its opposite.** For all eleven supports with at least two
   positive labels use [the mixed geometry proof](F4_MIXED_GEOMETRY.md),
   §§1–4 and 7. Scale active lowering letters by \(\epsilon\).
   The first layer \(U\) is the sum over roots of active
   cost one. The radial equation fixes a level of the highest
   monomial, and the angular map is \(DU\bmod\mathbb C\lambda\).
   Its leading critical points on all radial levels are
   separated by their common conormal and a specialization at
   angular identity which explicitly tests escaping competitors.
   For \(g=\gcd d_i\) this gives \(2g\) disjoint sets of
   \(m\ge14\) actual inverse labels with independent \(S_m\)
   actions on those sets. The inequalities in §4 there
   also control the total degree. For the four rays use
   [outer](WALL_FOLD_F4_END_SYMMETRIC.md) and
   [inner](WALL_FOLD_F4_INNER_SYMMETRIC.md) angular covers
   with the [uniform ray audit](F4_RAY_REVIEW.md). The audit
   also gives a short independent separation test for the
   inner line and conic by differentiating the critical values.
   The changes to angular lattices are undone at the radial
   equation. Compact path lifting puts all these actions
   inside the actual permutation problem. The paths might
   simultaneously move other labels.
3. **Prove double transitivity.** An orbital is an orbit on
   ordered pairs of labels. For each orbital its incidence
   matrix takes the column of inverse pullbacks of the
   invariant logarithmic top form to a constant multiple of
   itself. A sum over mates descends to the marked source
   torus. Even when some mates escape above a torus prime, the
   leading angular units satisfy a nontrivial equation and
   cannot supply three independent angular differentials in
   the residue. On a coordinate compactification the result
   is therefore a constant multiple of the invariant volume.
   After scaling, all residues outside the selected sets
   vanish by the analogous angular dimension argument.
   A selected exchange gives a nonzero multiple of \(e_i-e_j\)
   by subtraction. Every orbital matrix and its transpose
   preserve this line. Hence the single swap \((i,j)\)
   preserves every orbital. Importantly this is not yet a
   claim that the swap alone is a meridian. The actual two
   labels meet at a fold on \(K\). Irreducibility of \(K\)
   propagates the property to every folded pair over its
   general image. By step 1 their graph is connected. Thus
   the whole symmetric group preserves the orbitals, giving
   double transitivity. See [§§5–6](F4_MIXED_GEOMETRY.md)
   and [the ray review](F4_RAY_REVIEW.md).
4. **Force alternating containment.** This step uses the
   published finite doubly transitive classification, including
   [Buekenhout and Van Maldeghem, Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
   Independent alternating actions on actual point subsets force
   a large dimension in an affine or projective realization.
   The resulting exponential lower bounds contradict polynomial
   toric degree bounds. Solvable stabilizers and the isolated
   groups are excluded separately. See the
   [configuration argument](REGULAR_ALTERNATING_THEOREM.md)
   and the [F4 numerical audit, §5](F4_GEOMETRIC_AUDIT.md),
   including the six-point angular set at the smallest end.
5. **Force odd sign.** The [compact maximum proof](WALL_FOLD_F4_PARITY.md)
   and [independent audit, §6](F4_GEOMETRIC_AUDIT.md) include
   the small-variance cases. Alternatively the
   [plane proof](F4_JOINT_REVIEW.md) supplies an odd meridian
   for every weight without uniform inequalities on compact
   maxima. Both count ramification with multiplicity and
   account for specialization and possible escape. Thus
   \(A_N\subseteq G_{\rm ord}\) upgrades to \(G_{\rm ord}=S_N\).

The reverse route now works as well. Use the
[single-fold theorem](F4_SINGLE_FOLD_GUIDE.md) in place of
steps 3–5. The transitive normal subgroup of step 2 is generated
by transpositions. The graph with an edge for each of these
transpositions is connected, so this subgroup already gives all
permutations. Neither the exact count nor this graph argument
uses the finite group classification.

## 4. Which representations can be confused?

For a finite list over one marked base the
[earlier comparison](WALL_F4_JOINT_ALL.md) gives independent
signs at the trace normalizations. The
[separate comparison](F4_JOINT_REVIEW.md) allows **any**
nonzero complex scales. Repeated weights at opposite scales
give the same cover via inversion. All other entries give
the direct product. In fact each independent sign gives the
corresponding distinction between nonconical branch divisors.
For symmetric groups, Goursat's lemma then excludes every
nontrivial common quotient by the independence of signs.

Two further conclusions make this a classification even when
the coordinates of the targets have been changed.

* [Cartan rigidity](F4_AFFINE_RIGIDITY.md). For the ordered
  maps \(A_i F_{\lambda_i}\) with invertible affine \(A_i\)
  the direct product has one factor for each distinct pair
  \((\lambda_i,A_i W)\). The key extra obstruction is that
  the reflection arrangement permits exchanging long and short
  root directions. An endpoint comparison, a curvature calculation
  and a reflection at a changing axial pin rule that out for
  the branch itself. See the [independent group argument](F4_LINEAR_GROUP_REVIEW.md)
  for a proof avoiding complex reflection classification, and
  the [dual comparison](F4_DUAL_REVIEW.md) for an independent
  change of frame and B3 elimination.
* [Lie algebra rigidity](F4_LIE_RIGIDITY.md). For
  \(A_i\theta_{\lambda_i}\) with affine changes in
  \(\mathfrak g\), use pairs
  \((\lambda_i,A_i(\pm\operatorname{Ad}G))\). The proof
  recovers the connected adjoint group from one hypersurface
  by infinitesimal projection on every Cartan. This step
  uses only finiteness of the Cartan symmetry group. The
  subsequent Lie algebra implication is standard and also
  proved directly by root spaces.

## 5. An optional torus extension

On **any** connected finite isogeny \(T'\to T\) with abelian
kernel \(D_0\), the pullback of \(K\) stays reduced irreducible.
The group on lifted inverses over the ordered target is
\[
        \ker(D_0^N\xrightarrow{\sum}D_0)\rtimes S_N .
\]
The [torus proof](F4_TORUS_LIFTS.md) gives the Weyl-return
version and the rule for joint lifts. A primitive Newton
difference and absence of a stable line modulo any prime
give the irreducibility. The group argument uses the
product of the inverse torus points and excludes common
translations in any residual Weyl quotient. These extra
isogenies concern tori only. The original F4 map already
acts on actual inverse points.

## 6. Degrees, generic lines and changes of parameter

The exact fold count gives a numerical comparison that concerns
the original fixed characters. Put \(V=4!\operatorname{vol}_Q
(\operatorname{conv} W\lambda)\) and \(\Delta=\deg B_\lambda\)
in the ordered affine Cartan. A general line meets the branch
at \(\Delta\) distinct parameters. The [graph calculation](F4_CLASSIFICATION_AUDIT.md),
§§21–23, gives
\[
         24\mid N_\lambda,\qquad 24\mid\Delta,\qquad
                        4N_\lambda\le\Delta\le N_\lambda+3V.
\]
The lower equality holds exactly when every proper face
polynomial has smooth zero set on its torus. The correction
formula uses divisors on the normalized graph and handles
positive-dimensional singular face loci. The
[degree gap](F4_DEGREE_GAP.md) gives a separate comparison.
Among all nontrivial irreducibles the two smallest degrees
are 96 and 384, attained only by the minimal and adjoint
representations respectively. All others have degree at least
408. This is a lower bound for the remainder, with no claim
it gives the third smallest degree.

For a smooth complete complex curve mapping nonconstantly
to the parameter line, when can monodromy first decrease?
The answer for a general line, uniformly over all lists, is

| What is followed | Least possible genus causing a loss | Field that realizes it |
|---|---:|---|
| Ordered Cartan inverses | 97 | One minimal inverse |
| Lie algebra inverses | 191 | The sign of the minimal inverse permutation |
| Lie algebra inverses together with Weyl marking | 10 | A cubic quotient of the Weyl marking |

The last row loses only marking information. The first two
bounds are attained exactly for lists containing the minimal
representation. The [ordered genus proof](F4_ORDERED_GENUS.md)
and [polynomial-path theorem](F4_PATH_GENUS.md) give exact tests
for specified lists, polynomial paths of every positive degree
and the comparison between an unmarked permutation loss and
dependence on a surviving marking. These are geometric
statements at the function field, not uniform assertions
about numerical specializations.

The two kinds of Lie loss genuinely differ. For
\(\lambda=\omega_3+\omega_4\) the
[short-root product](F4_SHORT_PRODUCT_DEGREE.md) has
\(N=1056\) and \(\Delta=6336\). On a general Lie line
one can first force the sign of the inverse permutation to
equal the Weyl determinant at genus 3167, with both full
groups still present as projections. The first loss of
inverse permutations is at genus 3191. See
[the inertia calculation](F4_SHORT_PRODUCT_INERTIA.md),
which also gives an ordered example where the minimizing
field switches from a one-point field to a sign field at
polynomial path degree seven. Its §5 proves a uniform sign
rule for both binomial character families in F4. When the
shifted labels are \((l,l,z,z)\) with \(z=l\) or \(z=2l\),
both Lie reflection meridians act oddly exactly for even
\(z\).

One ingredient of the fold proof has a separate arithmetic
consequence. The [integer polynomial calculation](F4_FREQUENCY_AUDIT.md)
gives a proposed proof of the disjointness statements in
[Gutkin's Conjectures 1 and 2](https://arxiv.org/pdf/1012.2448#page=24).
The individual irreducibility problem is stronger and unresolved
by this argument. No priority claim is made.

## 7. Evidence and boundaries

The proofs use highest-weight theory, Weyl's formula, exact
algebra, complex local geometry, covering theory and the finite
group classification. The linked scripts check polynomial
identities, inequalities, small cases and the finite lists left
by the symbolic arguments. They do not formally verify the
algebraic geometry or the deductions in prose.

For a replay from this directory use Sage and SymPy with
assertions enabled.

~~~sh
PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out /tmp/inverse-replay.json
PYTHONPATH=src:tools sage -python tools/verify_irreducible_notes.py
~~~

The [verification record](irreducible-monodromy-verification.json)
lists individual commands, hashes and result tails and the
[documentation record](irreducible-monodromy-documentation.json)
checks the proof links. The historical
[provisional argument](WALL_F4_REMAINING_PATH.md) is superseded
by the proof map in this guide.

## 8. Review priorities and resumption

**Completed within F4.** The single-map permutation theorem and
the joint theorem hold for every nonzero dominant integral label.
The count on the generic nonconical branch uses a second local
argument. No exceptional F4 weights remain conditional on a
future finite computation. The latest complete replay contains
269 successful commands across the broader monodromy program,
78 with F4 in the script name. The run used a fresh cache for
this session and reran changed inputs. The saved hashes refer
to the final versions. The [independent audit](F4_CLASSIFICATION_AUDIT.md),
§§21–25, checks the group argument without the doubly transitive
classification and records the graph and parameter calculations.

**Where to scrutinize this proof.** The most sensitive shared
input is the residual determinant on the seven newly closed
supports. For an independent reading, reconstruct the active
order of a factor on the original torus before passing to angular
coordinates. For the stronger one-fold assertion the most
delicate comparison is on the perpendicular chart in
[the support argument](F4_ORTHOGONAL_SUPPORT.md), §§2 and 4.
There the leading radial coefficient can vary and the competing
polar need not have isolated central critical point. The proof
checks displacement orders throughout the deformation. Replacing
them by an estimate on a single chosen solution would not suffice.

**What remains open.** This work gives a terminating degree
calculation, two exact smallest degrees, and explicit formulas
in special families. It does not give a closed four-label
formula for \(N_\lambda\), a description at every point of
the exceptional target divisors, or an all-type monodromy
theorem. The separate individual irreducibility problem for
the trigonometric polynomials also remains outside the result.

**Next research step.** The closest extension of the original
classification problem is to make [the E6 finite exception
argument](WALL_FIELD_E6_COMPLETE.md) effective. A useful first
test is whether the F4 comparison of a primitive critical
factor against edge widths can force explicit bounds on every
remaining E6 support. In E6 a root-lattice representation has
central triples of inverse points. The immediate target in
those cases is a single exchange of two triples, followed by
an independent calculation of their rotations. An individual
transposition of actual points would contradict the central
action. This is a proposal, with no additional E6 cases claimed.
