# Prescribing the cubic field of an E6 inverse problem

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

Here is an arithmetic consequence of the open-chamber theorem. One can prescribe the value **modulo cubes** of the determinant controlling the rotations, keep every other generic permutation allowed by that prescription and simultaneously have a centralizer with full Weyl splitting group. The targets can all be chosen in the Lie algebra over a number field. The proof yields existence. It places no small bound on their coordinates.

## The statement

Take the split simply connected E6 over a number field \(k\). Choose a finite list of distinct highest weights whose six ordinary labels are all positive and congruent to two modulo three. Use the original trace-normalized maps. Compute the vector \(j\) by the [27-height rule](E6_HEIGHT_RULE.md). Assume \(j\ne0\). Write
\[
          k'=k(\mu_3),\qquad \Delta(h)=\det(d\pi_{\omega_1}(h)).
\]

**Theorem.** For every \(a\in k^\times\) there are Zariski dense regular semisimple rational targets with
\[
                             \Delta(h)=a z^3,\qquad z\in k^\times,
\]
having the following simultaneous Galois action on the sets of actual inverse points.

* All permutations of the triples, with all independent sum-zero rotations, occur for every entry. If \(a\) is a noncube, allow in addition every vector of rotation sums in \(\mathbb F_3 j\). Over \(k'\) the common scalar is the Kummer character of \(a\), using the action of the center on the 27 for orientation.
* If \(k\) lacks the cube roots of unity, adjoin one simultaneous reversal of the orientations, after a choice of origins. This is the only further freedom.
* The splitting field of the centralizing torus has group \(W(E_6)\) and is linearly disjoint over \(k\) from the simultaneous inverse splitting field.

These are the **largest possible actions** compatible with the prescribed cube class on the common good open of the [arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md). In particular over the rationals one can force exactly the loss of the cyclic total while keeping the common reversal. Or one can keep the full generic arithmetic group and prescribe its common pure cubic splitting field. This refers to splitting fields and imposes no claim that individual inverses are rational.

One can take arbitrarily many such specializations, with the combined inverse and marking fields mutually linearly disjoint over their forced common field \(k_a=k'(\sqrt[3]a)\). The density claim on the Lie algebra is Zariski density. Prescribing the cube class can impose a thin condition.

## 1. A rational coordinate on the unmarked base

On the Cartan write \(p_d\) for the sum of the \(d\)-th powers of the 27 minuscule linear forms. Their product is \(\Delta\). By Chevalley restriction and the classical invariant degrees, the quotient has polynomial coordinate ring with generator degrees
\[
                         2,\ 5,\ 6,\ 8,\ 9,\ 12.
\]
In these degrees the \(p_d\) themselves are generators. Indeed their Jacobian is nonzero as verified below, so the polynomial subring has the entire Hilbert series. As a homogeneous polynomial of degree 27 in these generators, \(\Delta\) is **linear** in \(p_{12}\). A square of \(p_{12}\) would leave degree three, which is impossible. Its linear coefficient is nonzero since the Jacobian replacing the last moment by the product is nonzero too.

For a short exact check take the six cubic-surface coordinates \(y\) of the height rule, now arbitrary. Use the 27 forms
\[
           -3y_i,\qquad 3y_i+3y_j-\sum y_l,\qquad
                       \sum y_l-3y_i .
\]
These are three times the required forms. At \(y=(1,3,7,12,18,29)\) the two Jacobian determinants, with rows in the displayed degree order, are respectively \(66,54\bmod101\). See [integer check](tools/check_delta27_specialization.py). Nonvanishing transfers to the original scales in characteristic zero. This argument needs no particular choice of integral invariant generators.

Consequently the function field of the adjoint quotient is exactly
\[
                  K=k(p_2,p_5,p_6,p_8,p_9,\Delta).
\]
On removing the vanishing of the coefficient of \(p_{12}\), one simply solves for it. In particular replacing \(\Delta\) by \(a z^3\) gives a **rational** degree-three cover with field \(F=K(z)\). This step takes place after forgetting the Cartan marking. No rationality assertion on the corresponding marked cubic cover is needed.

## 2. The exact group on the cover

Let \(L/K\) be the simultaneous inverse splitting field on the unmarked base, and \(M/K\) the Weyl marking field. They are Galois and linearly disjoint. Indeed base change to the marked field leaves the inverse group unchanged, arithmetically and geometrically, by the arithmetic and strict geometric theorems. Thus \(LM\) has constants exactly \(k'\), from the indices of geometric in arithmetic degrees. Also \(L\) contains a cube root \(\delta\) of \(\Delta\), because the nonzero total character of at least one entry cuts out that cubic over \(Kk'\).

If \(a\) is a cube, \(F\) embeds as \(K(\delta)\). The group fixing this specified root retains the full sum-zero subgroup and packet permutations. When \(k'\ne k\) it contains an orientation-reversing element since a cubic field does not contain that constant quadratic field. The usual origin adjustment makes its shifts zero in total in all entries, allowing us to remove all its shifts and packet permutations. Explicitly, changing each sum of origins by \(b\) changes the reversing shift sum by \(-2b\), invertible as an operation modulo three. The Weyl factor is untouched.

If \(a\) is a noncube, \(Z^3-\Delta/a\) stays irreducible over \(LM\). Otherwise the cubic has a root there and division into \(\delta\) supplies a cube root of \(a\) in the constants \(k'\), impossible by the degree. Thus the entire group persists after adjoining \(z\). Over \(k'\) the common total character is that of \(\delta/z\), a cube root of \(a\). In both cases the combined group remains a direct product with the Weyl group. Over algebraically closed constants the base change always fixes a cube root of \(\Delta\) and loses exactly the factor three. Comparing orders shows that the constants of \(LMF/F\) are exactly \(k_a\), already present by construction.

## 3. Specialization and lifting to the Lie algebra

Work on a common open with finite étale covers, simple inverse points, nonzero determinant and regular semisimple targets, retaining the rational coordinate chart. Only proper subsets have been removed. The combined Galois cover is connected, even when its constants are nontrivial. Apply [Hilbert irreducibility, Serre, Chapter 3](https://indico.math.cnrs.fr/event/11410/attachments/4760/7351/SerreTopicsGaloisTheory.pdf) over the rational field of parameters \(F/k\). A dense Hilbert set of rational parameter values preserves connectedness. On the full splitting cover this forces the entire stated group, since it acts regularly on that cover. In particular both the inverse and marking factors survive, with trivial intersection over \(k\).

For independence from previous choices, include any finite Galois constant extension \(E/k\) containing \(k_a\) in the combined cover and apply the same theorem to the connected compositum. Its relative degree over \(EF\) is the original degree over \(k_a F\), by the constants calculation. Retaining the full compositum group therefore gives a specialized combined field disjoint from \(E\) over \(k_a\). Induct on the choices.

The split group admits the [Kostant section](https://doi.org/10.2307/2373130) of the adjoint quotient over \(k\). For example construct the principal triple from a split pinning. The isomorphism from its slice can be checked after extending scalars. See also [Riche on the Kostant section](https://arxiv.org/abs/1411.3112). Lift each chosen invariant target by this section. On the regular semisimple open the unmarked inverse sets identify Galois equivariantly with the actual inverse sets there by diagonalization, independently of the choice of marking. The Weyl cover parametrizes the diagonalizations modulo the torus. For the split group its Galois action on the markings gives exactly the splitting field of the centralizer, since the Weyl action on the character lattice is faithful.

Finally allow conjugation by \(G(k)\). These points are Zariski dense in \(G\) by the split big cell, and the corresponding conjugates of the section dominate the regular semisimple locus. This gives the asserted density, including after any finite list of earlier choices. Equivalently at each stage one may also avoid a prescribed proper closed subset of the Lie algebra. Over a number field one can enumerate such exclusions to obtain a dense independent sequence.

## Scope

The invariant degrees, section and specialization machinery are standard. The rotation computation, its use to bound the specialization group, and this application of the simple rational coordinate are deductions in this project. We do not claim originality of the invariant coordinate change. The theorem prescribes a cube **class**, leaves the numerical determinant free to vary, and uses split groups with generally nonsplit centralizers. The maximal ordinary generic group can also be obtained on split Cartan targets without a prescription by ordinary Hilbert irreducibility.


**Which fields can be prescribed?** If \(k'=k\), Kummer theory gives every cyclic cubic. If \(k'/k\) is quadratic, every \(S_3\)-extension with this quadratic subfield occurs. Indeed the Kummer line over \(k'\) is fixed pointwise by the quadratic involution. Under the Kummer pairing the involution negates both the cyclic group and the roots of unity. The norm of any representative of a generating class therefore represents twice that class and lies in \(k^\times\). The trivial cubic choice is always possible too. See the [independent audit](PRESCRIBED_CUBIC_AUDIT.md).

