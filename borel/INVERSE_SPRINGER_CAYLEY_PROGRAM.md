# How do inverse branches of a Springer–Cayley map fit together?

**E8 update, 14 December 2026.** The [all-weights theorem](E8_ALL_CLASSIFICATION.md)
gives the full symmetric group on actual inverses, with
independence for distinct E8 entries. See the [proof guide](E8_ALL_GUIDE.md)
and the [classification for all five exceptional types](EXCEPTIONAL_ALL_CLASSIFICATION.md).
These supersede the earlier restrictions on supports and
joint lists in the exceptional monodromy problem. The
stronger local single-fold question retains its own hypotheses.

**E7 update, 13 December 2026.** The [all-weights theorem](E7_ALL_CLASSIFICATION.md)
and [proof guide](E7_ALL_GUIDE.md) supersede earlier finite
qualifications on the E7 **group**. All nonzero irreducible
highest weights are covered, including joint lists and lifts.
The local count of ramified packets remains a separate problem.

**E6 update, 13 December 2026.** The [all-weights theorem](E6_ALL_CLASSIFICATION.md)
and [proof guide](E6_ALL_GUIDE.md) supersede earlier finite
qualifications on the E6 **group**. All nontrivial irreducibles
are covered, including central triples and joint lists. A single
local packet exchange in every weight remains a separate question.

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

Fix a simple complex group \(G\), a maximal torus \(T\), and a locally faithful representation \(\rho\). The map \(\theta_\rho:G\to\mathfrak g\) is trace projection. On \(T\) it is the logarithmic derivative of the character \(\chi_\rho\), after identifying covectors with the Lie algebra by the trace form. The question is whether the weights of \(\rho\) determine the geometry of the whole family of inverse solutions as the target moves. A count over a single target gives its size. Analytic continuation around a loop tells us which solutions can turn into one another. [Kostant–Michor](https://arxiv.org/abs/math/0109066)

For the extension beyond adjoint representations see the [highest-weight classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md). It gives the present theorems and the distinctions among rational symmetry, actual inertia, joint monodromy and lifting. The [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md) and its [internal review](STRICT_EXCEPTIONAL_REVIEW.md) cover arbitrary finite lists in the open E chambers, including non-self-dual E6. See [one-variable restrictions](STRICT_LINE_MONODROMY.md) and [arithmetic descent](STRICT_ARITHMETIC_MONODROMY.md) for related questions. The adjoint program below remains a separate input.

## Adjoint monodromy classification

The [all-simple-type statement and exceptional proof map](EXCEPTIONAL_ADJOINT_MONODROMY.md) now determine how the inverse points permute in every simple type. All permutations occur on effective points. For any central form the lifts permit exactly the rotations with product one over the ordered Cartan. In rank at least two this also holds on the quotient and full Lie bases. The [positive-character lifting theorem](POSITIVE_CHARACTER_LIFT_THEOREM.md) extends the ordered formula to every connected finite torus isogeny. It also determines the extra unmarked action for Weyl-stable covers in rank at least two. The marked effective branch has one generic fold and is irreducible in rank at least two. The proof uses different ways to isolate that fold across types. These are internally audited deductions with earlier project degree results among their inputs.

## What has been established in the program

The [consolidated classical theorem](CLASSICAL_ADJOINT_INVERSE_BRANCH_THEOREM.md) now determines the effective permutations, all central lifts, and the number, degree and generic inertia of the effective branch divisors in every classical rank. The [wall theorem](CLASSICAL_ADJOINT_WEYL_WALLS.md) compares the marked cover, unmarked cover and actual points over the regular Jordan locus. The [all-type Jordan criterion](JORDAN_FIBERS_OVER_ETALE_TORUS_POINTS.md) covers every nilpotent part when all actual torus inverse points of the semisimple part are étale. The same permutation mechanism also determines the two fundamental \(G_2\) maps. [\(G_2\) geometric proof](G2_CAYLEY_MONODROMY.md) · [Independent permutation verification](G2_CAYLEY_MONODROMY_FROBENIUS.md)

1. The classification of generic, centralizer-exact semisimple targets gives the regular-source occupancy and excess in all simple types. In the classical families the matrix and character calculations also give class counts, orbit dimensions, residual nilpotents, and Jordan transport for arbitrary Jordan parts over generic semisimple parts. These constitute the starting point for the inverse-branch question. [All-type occupancy](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) · [Classical proof map and checks](CLASSICAL_ADJOINT_FIBER_PROGRAM.md)
2. For the torus, the locus where inverse points escape to infinity is a finite union of rational linear hyperplanes, for any dominant generically finite logarithmic gradient. The valuation of a torus character at infinity gives the normal to the hyperplane. For the adjoint representation the full group map also fails to be finite along every component of the Lie discriminant. Other representations have a rank-one Levi test. The table below gives the degrees and the maximal finite torus opens for the adjoint representation. [Proof and general rank-one criterion](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) · [Independent valuation argument](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md)
3. Changing the representation can change both the degree and the way sheets permute. For a character \(F(\operatorname{tr}g)\) on \(SL_N\), of degree \(d\), a single monic equation gives the degree \(Nd\). For \(d\ge2\) the full group nonproper locus is exactly \(\det H=0\). For the defining representations, \(SL_N\) has symmetric monodromy \(S_N\), whereas over the ordered symplectic Cartan the defining \(Sp_{2n}\) map has independently interchangeable pairs and monodromy \((\mathbb Z/2)^n\). Passing to the symplectic Weyl quotient adds permutations of the \(n\) pairs. [Reconstruction and monodromy comparisons](SL_TRACE_POLYNOMIAL_FINITE_LOCUS.md)

### Adjoint degree and loss at infinity

Degrees refer to the indicated simply connected group and to a generic target in the whole Lie algebra. By Kostant–Michor, Corollary 3.3, the degree agrees for the group, torus and simultaneous Weyl quotient. The third column concerns the labeled torus target. Removing the listed hyperplanes gives its maximal finite open. The fourth column counts missing geometric torus points at a generic point of one hyperplane. Put \(b_n=\binom{n-1}{(n-1)/2}\) for odd \(n\) and \(b_n=0\) for even \(n\).

| Group | Generic degree | Hyperplanes of torus escape | Loss on one hyperplane |
|---|---:|---|---:|
| \(SL_N\) | \(N(2^N-2)\) | \(\sum_{i\in S}c_i=0,\ 2\le |S|\le N-2\), up to complement | \(2N\) |
| \(\operatorname{Spin}_{2n+1}\) | \(2^{n+1}(2^n-n)\) | none | — |
| \(Sp_{2n}\) | \(4^n\) | none | — |
| \(\operatorname{Spin}_{2n}\) | \(2[2^n(2^n-n)-2n b_n]\) | \(c_i=0\) when \(n\) is odd | \(4b_n\) |
| \(G_2\) | \(18\) | none | — |
| \(F_4\) | \(384\) | none | — |
| \(E_6\) | \(2754\) | 27 opposite pairs of minuscule facet normals | \(60\) |
| \(E_7\) | \(33664\) | 28 opposite pairs of minuscule facet normals | \(320\) |
| \(E_8\) | \(328320\) | none | — |

For B the factor two passes from the odd orthogonal matrix torus to the Spin torus. For D the same degree-two cover adjoins a square root of \(\prod z_j\) in matrix torus coordinates. At each of the \(2b_n\) escaping matrix branches the product has valuation \(1\) or \(-1\), giving index two. In A the two escaping effective branches have multiplier orders \(N/\gcd(N,|S|)\) on the determinant-one cover. In \(E_6\) each of twenty effective branches has index three. In \(E_7\) the 160 height-one branches have primitive minuscule normal; its pairing with the minuscule weight is \(3/2\), so the degree-two central cover has index two on each. A finite branch divisor, at which inverse points meet in the torus, is a separate question. [A](SL_ADJOINT_NONPROPER_VALUES.md) · [B and C](BC_MIXTURE_DEGREES.md) · [D](D_ADJOINT_TORUS_DEGENERATION.md) · [\(G_2\)](SPRINGER_GEOMETRY.md) · [\(F_4\)](F4_MIXTURE_DEGREES.md) · [\(E_6\) and two modular checks](E6_ADJOINT_NONPROPER_VALUES.md) · [\(E_7\)](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) · [\(E_8\) and two lattice checks](E8_ADJOINT_TORUS_DEGREE.md)

## Permutations and rotations of the inverse solutions

Over the complement of the nonproper and finite branch loci the torus inverse is a finite covering. Its geometric monodromy is the group of permutations obtained by continuing all the points over a loop in that target. For adjoint \(SL_N\) the character is constant under the center. The inverse first chooses one of \(2^N-2\) solutions of the effective equations, then a determinant-one lift in a set of \(N\) elements. The corresponding monodromy permutes these blocks and can rotate the lifts within them. Which rotations can occur together? Does the branch divisor generate all permutations permitted by these constraints? The ordered Cartan, the Weyl quotient and a fixed conjugacy orbit give different choices of base.

For the adjoint map of \(SL_N\), put \(D=2^N-2\). Every permutation of the \(D\) effective sheets occurs. On their determinant-one lifts the ordered monodromy is the group of all these permutations together with all rotations whose sum is zero modulo \(N\). The unordered Cartan and full Lie algebra give the same group for \(N\ge3\). For \(N=2\) they give a dihedral group of order eight in place of the ordered Klein four group. Two proofs construct the group, one from all branch meridians and the other from explicitly labeled loops. For \(N\ge3\) the reduced effective branch hypersurface has degree \(N(2^N-4)\). A generic affine line meets it in this many simple folds. Its multiplicity at the origin and the count on lines through the origin are also known. [Monodromy theorem](SL_ADJOINT_CENTRAL_MONODROMY.md) · [Independent explicit loops](SL_ADJOINT_MONODROMY_ASYMPTOTIC.md) · [Branch geometry](SL_ADJOINT_BRANCH_DEGREE.md)

For a self-dual character of any rank the product of all effective inverse points is one fixed 2-torsion element. This gives a total-rotation constraint on every isogenous torus cover. For the adjoint root torus of every simple group of rank at least two the product equals the identity. To compare, take an actual character \(F(\operatorname{tr}g)\) on \(SL_N\), \(N\ge3\), and write \(q\) for the gcd of \(N\) and the positive exponents in \(F\), \(m=N\deg(F)/q\). Its group on all three bases is the full wreath product \((\mathbb Z/q)^m\rtimes S_m\): every block can rotate independently. Thus a genuine representation change can remove the single product constraint of the adjoint family. The proof uses sectional monodromy of projective curves and checks where the target and inverse discriminants meet. [Self-dual product theorem](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md) · [Trace-polynomial theorem and exact comparisons](SL_TRACE_POLYNOMIAL_MONODROMY.md)

## What changes along a stratum or under the Weyl quotient?

The original \(SL_N\) class count also has a monodromy theorem on its repeated-eigenvalue strata. With \(s,d>0\) singleton and double blocks and \(N=s+2d\), the \(N2^s\) regular conjugacy classes form \(2^s\) effective blocks with arbitrary permutations and all sum-zero central rotations on the labeled base. Forgetting the singleton labels enlarges the group precisely when \(s=2\). This describes classes of actual group elements up to conjugation by the moving target's centralizer. [Matrix count](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) · [Character count](SL_ADJOINT_COUNT_CHARACTERS.md) · [Monodromy on every occupied proper stratum](SL_ADJOINT_BLOCK_MONODROMY.md)

An all-rank comparison in a second simple family uses the tensor square of Spin in \(B_n\). Its \(2n\) effective sheets have symmetric monodromy. The \(4n\) Spin sheets allow all even sets of pair flips over ordered eigenvalues and every set of flips over invariant parameters or the full Lie algebra. For the full spinor tensor square in \(D_n\) only even flips occur over every one of these bases. This realizes the Weyl transfer character predicted by the general product theorem and also distinguishes two root systems with the same effective torus equations. [Spin theorem and audits](B_SPIN_SQUARE_MONODROMY.md)

## Next proof paths

* Determine the tangent cone of the type A adjoint branch divisor at the origin. The divisor is irreducible for \(N\ge3\); the two points at \(N=2\) furnish the exact exception. Its image on forgetting the labels is rational for \(N\ge4\) and elliptic for \(N=3\). The rationality of the labeled divisor remains a separate question. [Proof by ordered critical points and low-rank certificates](SL_ADJOINT_BRANCH_IRREDUCIBILITY.md)
* Identify a condition on the weights of an irreducible representation guaranteeing one ordinary branch and no additional divisorial inertia on its effective torus. The adjoint theorem supplies positive cases across the classification. A useful first test is to locate precisely which hypothesis fails for the defining symplectic representation, where independent pair flips occur.
* Determine which features persist when the representation changes. For orthogonal and symplectic trace-polynomial characters the [finite-open and wall-loss comparison](BCD_TRACE_POLYNOMIAL_FINITE_LOCUS.md) is established. The monodromy of these families remains to be worked out beyond the defining or separately proved examples.
* For nonregular targets with non-étale torus inverses, characterize exactly which translated nilpotent maps have excess or lose smoothness. The present criterion proves smoothness over every nilpotent part when the torus inverses are étale. A converse would need to distinguish genuinely singular points from smooth excess.

At each stage the question is chosen by a constraint not yet explained or by a conjecture for which the existing families distinguish competing answers. A distinct open problem is whether the special boundary and branch intersections admit uniform formulas of their own. These are independent directions to pursue if a proposed mechanism fails.

The degree comparison and construction of the map are published inputs. The fiber, escape and representation comparisons linked here are research deductions with internal checks. Their priority in the literature remains unassessed unless an individual note supplies a specific comparison. The program seeks a theorem on inverse branches across ranks and representations. A count for one more rank is useful when it distinguishes two proposed mechanisms.
