# Low-genus subfields and almost all numerical targets on a Kostant line

There is a [second proof](HIGHEST_LINE_PULLBACK_AUDIT.md) through the genus of the Weyl sign field, with an elementary permutation argument. See the [further marking bounds](WEYL_SECOND_GENUS.md) and the [comparison with ordinary lines](INVERSE_SPECIALIZATION_GUIDE.md).

## The theorem

Use the **original** Springer–Cayley maps for a finite list of distinct strictly dominant irreducible representations of one simple simply connected group of type E6, E7 or E8. Use all actual inverses. On a [highest Kostant line](INVARIANT_LINE_MONODROMY.md) fix the lower basic invariants at general constants and write \(s\) for the remaining basic invariant, of highest degree. Equivalently take a general point of the principal slice and vary its negative highest-root coefficient. The two parameters differ by an invertible affine change. Include the Weyl marking field of the centralizer.

Over \(\mathbb C(s)\) the combined splitting field \(L\) has group the [strict inverse group](STRICT_EXCEPTIONAL_MONODROMY.md) times the independent Weyl group. All genera below refer to smooth projective models. Generality here and below is for the fixed list. A single nonempty Zariski open of lower constants suffices for the conclusion about **all** subfields.

**Low-genus theorem.** Apart from the base, the complete list of intermediate fields of genus zero or one is as follows.

* E7 and E8 have none.
* In E6 there is at most **one**, and it has genus zero. It occurs exactly if the class of the determinant
  \[
                       \Delta_{27}(y)=\det(d\pi_{\omega_1}(y))
  \]
  belongs to the Kummer span of the triple rotation totals. In the [matrix of total exponents](STRICT_ARITHMETIC_MONODROMY.md), ask whether a row combination over \(\mathbb F_3\) is supported on the minuscule orbit alone and is nonzero there. On the line \(\Delta_{27}=a(s-b)\) for constants \(a\ne0,b\). The one field is
  \[
                         \mathbb C(s)(\sqrt[3]{s-b}).
  \]
  In the [shifted-label sublattice](E6_HEIGHT_RULE.md) the test is just that at least one entry has nonzero height-rule answer. The general test is for the **span**, including mixtures of entries outside that sublattice.

In particular the following two consequences require **no bound on the substitution degree** and no conjecture on the number of folds above a branch.

1. After any nonconstant rational or elliptic change of parameter the entire group survives, except that the one available ternary character is killed precisely when \(s-b\) becomes a cube. No additional correlation with the marking appears. This follows by Riemann–Hurwitz applied to the intersection field, since \(L\) is Galois. The same proof covers a base of genus two in E7 or E8, as explained below.
2. Over a number field with split data on a general rational line, **all but finitely many rational parameters** realize the full simultaneous arithmetic group, with just the analogous cube test when the character is available. This strengthens Hilbert-set existence. The exceptions are not made effective. See Section 6 for the constant-field convention.

This supersedes the substitution degree restriction in the [shorter argument](HIGHEST_LINE_PULLBACK.md), whose branch count and cubic calculation are inputs. The result is a project deduction. The review is internal. No external validation or publication priority is claimed.

## 1. Quotients already accounted for

Write \(\Gamma=\operatorname{Gal}(L/\mathbb C(s))\). In each entry there are \(p\) packets. In E8 and faithful E6 these are individual points. In E7 they are pairs. In the remaining E6 case they are central triples. The packet quotients give independent \(S_p\)'s, and the shift kernel \(M_0\) is a subspace of the product of permutation modules, over \(\mathbb F_2\) for pairs or \(\mathbb F_3\) for triples. It contains the independent sum-zero modules. The marking factor is \(W\).

First consider the quotient recording only the packet signs, total vector and marking. Its group is a direct product of elementary sign and total groups with \(W\). The only fields of genus at most one in this quotient are those in the statement. To recall the argument, a subgroup giving such a field must project onto \(W\), by the [marking genus theorem](WEYL_LINE_GENUS.md). Commutators then give the entire derived Weyl subgroup in it, leaving only abelian quotients. The [highest-line branch bound](HIGHEST_LINE_PULLBACK.md) gives at least 78 separate odd values in every entry. At each, all other entries and the marking are unramified. A quadratic subfield involving a packet sign thus has high genus. The Weyl sign alone has genus \(2,3,3\), respectively. An order-three character using any nonminuscule orbit has at least eight distinct ramification values by the same branch calculation and so has genus at least six. Otherwise just the displayed cubic is possible. This reasoning excludes genera up to two in E7 and E8.

The difficulty is to show that **every** subgroup giving a low-genus curve already contains the kernel of this quotient. The next step forces very large packet actions using a degeneration where we can follow the marking independently of the inverse points.

## 2. A genus test by reduction with the marking held fixed

Here are the geometric details of working with parameters. Begin with the joint finite Galois cover over the good open in the quotient. Its restriction to general highest lines has the whole group. There are finitely many subgroups. We can assume that the genera of the corresponding connected quotients on the line, on taking smooth projective completions, are constant under specialization of the lower constants in a nonempty open. Indeed take smooth projective models over the field of the lower parameters, with their finite maps to the projective line. Spread the models, maps and identifications on the finite étale open. After shrinking, the projective curves are smooth with geometrically connected fibers and the genera are constant. Identifications on dense opens suffice. Equivalently do this over a finite parameter extension and descend the common good open. In particular these genera also apply at weighted rescalings through general constants with an indeterminate scale. We compare genera of whole curves, without any assumption that individual inverse points extend at all special targets.

Choose general complex constants \(u_j\) for \(j<h\). Work over \(K=\mathbb C((t))\), allowing finite extensions. Use a new line variable \(z\) and put
\[
                   p_j=u_j t^{-j}\ (j<h),\qquad
                   p_h=s=z t^{-h}.                                  \tag{1}
\]
The combined geometric group over this line is still \(\Gamma\), by the preceding open conditions (choose \(u\) satisfying them at scale one). The group over \(K(z)\) is also \(\Gamma\), being bounded above by the original group over complex parameter space. It stays so after every finite extension of \(K\). We use the same notation for its actions. The marked target is \(t^{-1}y_0\), where \(y_0\) varies on the unchanged complex marking curve of \(p_j=u_j,\ p_h=z\).

Extend the Gauss valuation, with \(z\) a residue variable, to the combined splitting field. Write \(D\subset\Gamma\) for its decomposition group. Then
\[
                              D\longrightarrow W
                       \quad\text{is onto}.                          \tag{2}
\]
Indeed the marking extension at this valuation is constant in \(t\), with residue the entire complex marking field over \(\mathbb C(z)\). Its residue degree accounts for the whole degree, so there is a unique place above the Gauss place in that subextension. Surjectivity follows by transitivity on further extensions of the valuation. The same reasoning works after a finite extension of \(K\).

**Reduction test.** Suppose \(\Gamma/H\) gives a curve of genus at most one, or at most two in E7 and E8. We may first extend \(K\) finitely. For every conjugate \(H'\) of \(H\),
\[
                         \operatorname{pr}_W(D\cap H')=W .            \tag{3}
\]
To see this, restrict the chosen place to the field fixed by \(H'\). Its residue contains the marking subfield fixed by the indicated projection. Indeed the residue extension for the extension with group \(H'\) has Galois group the image of its decomposition group \(D\cap H'\), by the decomposition and inertia theorem for a discrete valuation in residue characteristic zero. Its action on the copy of the marking residue field is the ordinary \(W\) action. Equivalently one can average lifts in the semilocal integral closure, prescribing conjugate residues at the finitely many places by the Chinese remainder theorem. Thus every fixed marking residue descends.

That restricted residue is the field of a curve of genus **at most the original quotient genus**, after making a common finite extension before choosing the place. Here are details since arbitrary degeneration of equations can give a misleading genus. Apply [semistable reduction for curves](https://stacks.math.columbia.edu/download/models.pdf) to the finitely many smooth projective quotient curves over \(K\), allowing a further finite extension for all of them together. Use regular semistable models. For genus zero one can simply acquire a point and use the projective line. At geometric reduction the genus of every component is bounded by the generic genus, by flatness and the normalization sequence of the connected nodal special fiber. Resolve the rational map \(z\) to the projective line over the valuation ring by point blowups of these regular surfaces. One can use the usual elimination of the base points of a pencil on a nonsingular surface. All new components are rational and old component function fields are unchanged. Properness now centers the restricted place on the special fiber. It cannot be at a closed point since \(z\) has transcendental residue. It is therefore the valuation of the generic point of a component, by regularity in codimension one. This proves the bound. The constant-in-\(t\) marking field remains the same after the extension. By Riemann–Hurwitz and the marking genus theorem, the marking subfield in this residue can only be \(\mathbb C(z)\), proving (3).

## 3. A large set of packets distinguished by their orders

Work inside the valuation chosen **after** the extension in the reduction test. Normalize it by \(\operatorname{ord}t=1\), so rational orders are allowed. Mark the target by \(t^{-1}y_0\). Use equivariance to regard each unmarked inverse as an actual torus inverse with this marking. Assign each packet its vector of torus orders in the effective cocharacter space. For a twisted inversion pair use the unordered pair of opposite vectors. The assignment is well defined because translation by the finite center does not change orders. The group \(D\) acts on the values of this assignment via its projection to \(W\), with consistent choice of marking conventions. Indeed a valuation-preserving field automorphism keeps orders of named characters and transporting the new marking back applies the corresponding Weyl change of coordinates.

We need only one set of equal orders in each entry. Choose a dominant facet, with primitive outward normal \(v\) on the effective lattice and height \(h_v=\langle\lambda,v\rangle\). We claim that the set with vector \(-v/h_v\) (up to sign for the twisted pairs) has size \(k\) satisfying
\[
                              8\le k<p/2 .                            \tag{4}
\]
In a primitive radial chart \(x\) at that facet the gradient is \(x^{-h_v}\) times an analytic vector with leading angular function the weighted gradient of the face, including its normal coordinate. The projective map of that leading vector dominates the direction space. Indeed its radial coordinate is \(h_v\) times the face polynomial. Dividing the other coordinates by this one gives the gradient of the logarithm of the face polynomial up to affine coordinates and scale. At the positive identity its Jacobian is an invertible covariance, since the face weights affinely span a facet. Finite isogenies of the angular coordinates do not affect dominance. Thus a general direction has at least one simple angular preimage with nonzero radial leading output.

The generic direction of \(y_0\) may be used here. For the finitely many entries impose the corresponding open conditions in the Cartan and their Weyl translates. A general quotient line is not contained in the image of the closed complement under the finite quotient. Fixed nonzero trace scales do not matter. Set \(x=t^{1/h_v}X\). The radial equation at order zero gives \(h_v\) distinct unit choices of \(X\). Together with the invertible projective angular derivative these give distinct lifted inverses by simple implicit lifting, allowing extensions of valued fields. They have exactly the stated order vector. They count on the effective torus. A twisted inversion mate has the **opposite** vector and hence does not identify any two of these choices. Thus \(k\ge h_v\). Strict dominance and the inverse Cartan matrices give \(h_v\ge8\), since the minimum simple-root coordinate of \(\rho\) is \(8,27/2,29\) respectively and a primitive normal here is a positive integral multiple of a fundamental coweight.

Finally (2) supplies equally large sets for the entire Weyl orbit of that order, with the unoriented convention if needed. There are at least three since their lines span the irreducible reflection space. This proves (4). The argument does not assert that the other orders come from facets or that the chosen degeneration is free of ramification.

## 4. Every low-genus subgroup projects onto all packet permutations

In one entry let \(C\) be the set of \(k\) packets just found and \(C'\) a disjoint set obtained by one fixed Weyl element \(w\) moving its order. Every element of \(D\) above \(w\) sends \(C\) to \(C'\). By (3), **every conjugate** of \(H\) contains such an element. The ambient projection of \(\Gamma\) is the whole symmetric group on these \(p\) packets. Conjugating back therefore says that the projection of \(H\) can send **any** \(k\)-subset to **any disjoint** \(k\)-subset. It is transitive on all \(k\)-subsets. Indeed sets differing in a single letter admit a common disjoint \(k\)-subset since \(p\ge2k+1\), and such single replacements connect all sets.

Apply Livingstone and Wagner, *Transitivity of finite permutation groups on unordered sets*, Math. Z. 90 (1965), 393–403. For \(5\le k\le p/2\), transitivity on \(k\)-subsets implies \(k\)-transitivity. By the classification of multiply transitive groups, a six-transitive group is symmetric or alternating. See [Cameron's overview](https://cameroncounts.github.io/web/talks/17/sjt_l1.pdf) and the [classification sources](IRREDUCIBLE_MONODROMY_REVIEW.md). This is an explicit finite group classification input. We have proved that \(H\) projects at least onto the alternating group in each packet action.

The packet signs in the projection of \(H\) are fully independent by Section 1. Indeed any proper sign projection gives a quadratic subfield of the fixed field of \(H\), impossible by the genus bound. Thus each individual projection is symmetric and their joint projection is the full product. For the last step induct on the list and use the subdirect product lemma. A proper subdirect subgroup between a product of symmetric groups and the next symmetric group would identify a nontrivial quotient. Every nontrivial quotient on that last side admits the sign quotient since \(p\ge5\), so this would correlate signs.

## 5. A small-genus subgroup also contains the independent internal shifts

Let \(M\) be the kernel of the projection onto the product of packet groups and \(W\), thus the abelian shift group described in Section 1. The projection of \(H\cap M\) on an entry of packet size two or three is stable under its full symmetric permutation group. If it contains a nonconstant vector, commuting with an element of \(H\) projecting to an independent transposition that interchanges two unequal coordinates gives a nonzero difference supported **only** in that entry. Here packet size means the number of positions within each packet. Conjugating and taking powers gives every sum-zero shift there.

Suppose instead that in some paired or triple entry the projection consists only of constant vectors. This remains true in every conjugate subgroup. On the cosets of \(H\), take the inertia element \(\tau\) at one of the at least 78 separate odd branch values for that entry. Its permutation on packets is nontrivial. Choose an independent sum-zero vector \(u\) there for which
\[
                         \tau u\tau^{-1}-u
\]
is nonconstant (writing the difference additively). For example the sum-zero module is spanned by differences of two coordinates. If every difference were fixed modulo constants, differences of support at most four would be fixed exactly, impossible for a nonidentity permutation of more than four letters.

At most half the cosets are fixed by \(\tau\). Indeed its fixed set and the \(u\)-translate of its fixed set are disjoint. A common coset would have a conjugate of \(H\) containing both \(\tau\) and \(u\tau u^{-1}\), hence a nonconstant shift in that entry. Thus at each of the 78 or more points the ramification contribution on this coset cover is at least one quarter of its degree. Riemann–Hurwitz excludes the proposed low genus by a wide margin.

Consequently \(H\) contains the whole independent sum-zero group. Modulo that group the ambient group is the product of the packet symmetric groups, the abelian total space and \(W\). To conclude carefully that the independent **pure** alternating groups lie in the image of \(H\), exclude correlation with \(W\). The image in packet groups times \(W\) is subdirect. It cannot identify a nontrivial common quotient. For instance every nontrivial quotient of the product of the symmetric groups has a quotient of order two. Indeed the image of each direct factor is trivial, order two or symmetric, the images commute, and a symmetric image is centerless and splits off. Any common quadratic quotient would relate the Weyl sign to packet signs, excluded in Section 1 by the same genus argument. Taking commutators in this full projection kills the ternary total part. Hence all pure alternating groups occur. We have proved containment of the entire kernel required in Section 1. This proves the theorem.

## 6. Almost every rational specialization, with the precise exception

Let \(k\) be a number field. Take split data, rational generators and a rational choice of lower constants in the preceding general open. Such choices are Zariski dense. Use all the covers on a fixed good open of the resulting parameter line. Put \(k'=k(\mu_3)\) if there are E6 triples, and \(k'=k\) otherwise. The [arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md) and the highest-line result give a geometrically connected splitting cover with group \(\Gamma\) over \(k'\). For every subgroup whose complex coset curve has genus at least two, [Faltings's theorem](https://math.uchicago.edu/~drinfeld/Deligne%27s_conjecture_Manin_conf/Faltings_argument/Faltings.pdf) gives only finitely many \(k'\)-points. There are finitely many subgroups. A specialization whose Galois image is contained in a conjugate of one of these subgroups would give a \(k'\)-rational point on its coset curve. Remove the resulting finite set of parameters, as well as the bad values.

For **every remaining \(s\in k\)** the group over \(k'\) is the full one unless the unique ternary character above exists and \(\Delta_{27}(s)\) is a cube in \(k\). In the latter case the group is its kernel, with no further loss. Indeed the character is exactly the Kummer character of the determinant, including its actual scalar factor. The product formula over rational constants ensures this. In an orbit row combination giving the minuscule column alone all other powers are actual cubes, and one can choose the positive minuscule forms themselves. A common nonzero rational scaling of an orbit of forms cannot introduce a twist, since the integral exponent sum over each full orbit is zero before reduction. Cubeness of a value in \(k\) is unchanged in a quadratic extension. If \(k'\ne k\), restore the simultaneous orientation reversal of the triples. Its occurrence follows by conjugation on the center, and one can remove its shifts by the same choice of origins and geometric-kernel permutations as in the arithmetic theorem. In all cases the entire Weyl factor survives independently.

The rational test uses the determinant itself, **including** \(a\) in \(a(s-b)\). The simpler \(s-b\) test is geometric. In particular if the character is available there really are infinitely many specializations of index three and infinitely many of full size, since the affine linear determinant takes every nonzero prescribed value. For any fixed cube class the group is maximal subject to that class at all but finitely many parameters. This conclusion fixes one general line before varying its parameter. We have no effective list of excluded numerical values or universal open working for infinitely many simultaneous weights.

## Scope of the method

The decisive reduction uses order vectors as subsets of actual packets over a **moving marked target** at infinity. For low-genus subfields, every conjugate subgroup must retain every Weyl action on those subsets. This supplies permutation transitivity on large subsets. It uses the full generic packet group previously proved, as well as a separate lower bound for genera of marking quotients. It does not provide that generic group from a single fold on an unclassified wall.

For related work on exceptional specialization groups through low-genus subcovers of symmetric and alternating covers see [Monderer and Neftin](https://arxiv.org/abs/2003.11324). Here the full splitting group can include wreath product subgroups, several correlated coordinates and an independent marking action. The proof above uses their general subject of low-genus quotients, with a different argument tailored to the Weyl action, and makes no priority claim. See the [independent proof audit](LOW_GENUS_INVERSE_AUDIT.md).

