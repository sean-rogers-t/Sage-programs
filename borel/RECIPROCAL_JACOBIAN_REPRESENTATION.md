# The irreducible representation carried by reciprocal Jacobians

## Scope and statements

Work on one **ordered** Lie target, identified with a fixed Cartan space, using trace normalization \(d\theta_1=1\). For a nonzero highest weight \(\lambda\) write \(F_\lambda\) for the [torus map](https://arxiv.org/abs/1701.01538). In a common invariant metric it is a positive scalar times the logarithmic gradient of its irreducible character. Write \(H\) for its log differential and \(J=\det H\). Take geometric monodromy \(\Gamma\) of any finite family on this same base, ignoring proper closed subsets as usual. Let \(\Omega_\lambda\) denote all inverse sheets of one member. Use the simply connected source for the comparison, so every torus has the same integral frame. We give deductions here. The external inputs are standard semisimple representation theory, the weight-polytope description by Weyl chambers, differential forms on a complex torus and Newton–Puiseux in characteristic zero.

* In \(\mathbb Q^{\Omega_\lambda}\) there is a canonical absolutely irreducible constituent \(V_\lambda\) of multiplicity one. Its dual is the span of the reciprocal Jacobians \(1/J(t)\) as algebraic functions on the common splitting cover. The constituent survives unchanged on the effective torus.
* Every ordered orbital has an **integer** eigenvalue on this constituent. The eigenvalues determine its dimension and projector explicitly, without needing a character table.
* For **every** simple root system of rank \(r\ge2\), the exact identifications are equal weights and contragredient weights of even central order. Distinct duals of odd order are separated by a signed constant term on the first weight layer. This is a restriction even on correspondences of arbitrary degree, and needs neither properness nor an individual large monodromy hypothesis.

This differs from [rigidity of rational maps over the target](JOINT_MONODROMY_RIGIDITY.md). Two arbitrary finite covers have a fiber-product correspondence automatically. The test here is whether a component transfers logarithmic volume **nontrivially**. Vanishing on every component does not show that their normal closures are disjoint.

## Integral transfer

Take any two maps, possibly equal. An orbital \(O\) is a \(\Gamma\)-orbit of pairs \((t,s)\) on their general fibers. Let \(A_O\) be its zero-one matrix with rows indexed by \(t\). In the full torus frames one has
\[
       \sum_{s:(t,s)\in O} J_\mu(s)^{-1}
                  = c_O\,J_\lambda(t)^{-1},\qquad c_O\in\mathbb Z.
       \tag{1}
\]
First we prove constancy. Let \(\omega\) be the invariant wedge of all log differentials in these frames. On the common splitting field \(\omega_s/\omega_t=J_\lambda(t)/J_\mu(s)\), by pulling back the target volume. The sum of the ratios descends to a rational function of \(t\) by stabilizer invariance.

Here is the pole argument of the [logarithmic block trace](BLOCK_LOG_TRACE_THEOREM.md), now across covers. Over a torus prime of \(t\), pull up to a divisorial valuation of ramification index \(e\). The order of \(\omega_t\) is exactly \(e-1\), by residue separability. The form \(\omega_s\) is regular for a unit inverse. Otherwise choose coordinates with just one nonzero valuation. Reducing the bounded gradient after removing the leading pole puts the angular residues in the singular locus of a proper exposed face polynomial. Its nonzero height supplies the polynomial equation, and the tangent derivatives give the others. The proper face is reduced by its squarefree edge strings, as in the [volume proof](UNIVERSAL_TORUS_DECK_THEOREM.md). Hence the \(r-1\) angular residues are dependent and their full log wedge vanishes. The at-worst logarithmic form \(\omega_s\) has zero residue and is regular upstairs. Thus the descended sum has order greater than \(-1\) and is regular downstairs, even over contracted primes. On any coordinate boundary of the product compactification, \(\omega_t\) has order exactly \(-1\) after pullback and \(\omega_s\) has at most a log pole. So the sum has no pole anywhere and is constant.

For integrality shrink to a common étale open. Regard \(O\) there as a finite covering over the corresponding open in the \(t\)-torus. Choose a real product of circles \(C\) in that open, once around each coordinate with product orientation. Such a product avoids any prescribed proper algebraic subset by taking radii along a generic integral ray, so a single monomial of a nonzero defining equation dominates in modulus. Lift the **whole** cycle to \(O\) by inverse image. The integral of \(\omega_s/(2\pi i)^r\) over this lifted cycle is an integer, since the form is the pullback of a product of integral classes. By transfer this same integral equals \(c_O\). No division by the covering degree is made. For intermediate isogenies one uses the two actual lattice volumes for the integral version, introducing their constant frame ratio into (1).

## Why just one irreducible constituent appears

First let both covers be the same. Over \(\mathbb C\) the \(A_O\) form a basis of the full commutant of \(\Gamma\). Put \(a=(1/J(t))_t\), a nonzero vector with entries in the splitting field. Equation (1) makes \(A_O a=c_O a\). Taking complex linear functionals of its entries gives nonzero joint eigenvectors in ordinary permutation space. Thus the commutant acts on them by one character. In the decomposition of that algebra into matrix blocks of sizes given by the multiplicities, a character selects just one block of size one. Its simultaneous eigenspace is one irreducible constituent \(V\) of multiplicity one. It is defined over \(\mathbb Q\), by the integral equations. The span of the coefficient vectors extracted from \(a\) is nonzero and \(\Gamma\)-stable by equivariance, so equals \(V\). Dually, restriction to the entries of \(a\) identifies \(V^*\) with their function span. The rational dot product identifies \(V^*\) with \(V\). Repetition on translation lifts, and a fixed frame scalar if needed, make no change to this representation.

For clarity one can reconstruct the real orthogonal projector \(P\). Put \(m=|\Omega|\), \(k_O\) the row count of ones in \(A_O\), and \(d=\dim V\). Then
\[
       P=\frac d m\sum_O\frac{c_O}{k_O} A_O,\qquad
       d=\frac{m}{\sum_O c_O^2/k_O}.
       \tag{2}
\]
Indeed \(P\) lies in the commutant, \(\operatorname{tr}(A_OP)=d c_O\), and the squared Frobenius norm of each orbital matrix is \(mk_O\). Symmetry of \(P\) gives the first identity by orthogonal expansion. Its squared norm \(d\) gives the second. In particular the ratio \(c_O/k_O\) measures correlation between projected sheet vectors.

For **different** covers the orbital matrices span the intertwining space from the second to the first. If some \(c_O\ne0\) then \(A_O\) is nonzero on the second constituent, and (1) puts its image in the first. Conversely, if the constituents are equivalent then some intertwiner is nonzero there, hence some \(c_O\ne0\). This also works in reverse. In this case the two complex spans in the splitting field actually coincide by (1) and transitivity. If no such transfer exists they are disjoint as vector spaces. Neither assertion is a statement of algebraic independence.

## A full flag distinguishes the highest-weight line and scale

Assume \(r\ge2\) and that the constituents are equivalent. At the highest vertex of \(\lambda\), let \(I\) be the simple nodes with zero label and write
\[
     h_\lambda=\sum_{i\notin I}\omega_i^\vee,\qquad
     H(\lambda)=\langle\lambda,h_\lambda\rangle>0.
\]
Here \(\omega_i^\vee\) are the fundamental coweights. We use three elementary facts.

1. The rays pointing in from the vertex are generated by \(-\beta\) with \(\beta=w\alpha_i,\ i\notin I,\ w\in W_I\). Indeed the normal cone is the union of chambers of \(W_I\). Its boundary facets lie on their outside simple walls, and conversely each such chamber wall bounds it. Each first step \(\lambda-\beta\) is a weight, by the simple root string and stabilizer action.
2. Every such \(\beta\) has \(h_\lambda\)-grade one. The direction \(h_\lambda\) uniquely maximizes at \(\lambda\), and **every** other weight has gap at least one by root-lattice integrality. None of the edge roots is parallel to the vertex, since zero lies strictly inside the full-dimensional hull and could not lie on an edge line.
3. The vertex \(\lambda\) is a positive combination of these \(\beta\), with coefficient sum \(H(\lambda)\). This follows from the tangent cone and interiority of zero. The facts transport to any Weyl vertex.

We explain the full-rank test used in the comparison. Choose monomial coordinates for the source \(t\) giving a complete flag of valuations. Make the first **pole** functional on characters \(h_\lambda\), up to common positive rescaling to a primitive integral covector, and complete to a lattice basis. Realize this by substituting the corresponding independent monomials in
\(\mathbb C((x_r))\cdots((x_1))\), ordered lexicographically with \(x_1\) first. Embed the finite splitting extension into an algebraically closed tower obtained by adjoining Puiseux powers at each stage over the algebraically closed preceding field. This is the usual one-variable Newton–Puiseux theorem applied successively from \(x_r\) outwards.

For any nonzero element of this tower, take the exponent vector of its successive leading terms. The log derivatives in each \(x_j\) (meaning \(x_j\partial_{x_j} f/f\)) have nonnegative **lex** order and their final residues give exactly this vector. This follows inductively by first factoring out the leading \(x_1\)-power and reducing modulo positive \(x_1\)-order. Coefficientwise derivations extend the base derivations, uniquely on algebraic elements. Therefore
\[
  c_O=\sum_{s:(t,s)\in O}
             \frac{\det(\operatorname{val}s)}{\det(\operatorname{val}t)}.
             \tag{3}
\]
The matrices record these exponent vectors of the frame coordinates. This is a second way to compute (1), adding signed rational determinants. In particular some mate \(s\) has **full rank**. Different characters of this mate have different full valuation vectors. There is no cancellation of its unique extremal term, including after a fixed linear projection of the output if one discards terms killed by that projection.

Compare \(F_\lambda(t)=F_\mu(s)\) for such a mate. A finite set ordered by full lex valuation can equally be ordered by a sufficiently small real perturbation of the first functional. Hence the largest pole of the second map comes from a vertex \(v\) of the second weight hull. The vector coefficients force it parallel to the first vertex \(\lambda\), and its first pole order is \(H(\lambda)\), reverting to the stated common scale. Moving a positive or a negative multiple of \(\lambda\) to the dominant chamber gives \(\mu\) on the ray of \(\lambda\) or of its dual \(\lambda^*=-w_0\lambda\).

Now project off that common line in the target. The first pole order on the \(t\)-side is at most \(H(\lambda)-1\). On the other side every first inward step \(v-\beta\) survives projection. None can have larger first pole order, since among all surviving terms of maximal first order the full flag separates one unique leader. Thus the first pole functional of \(s\) is at least one on **every** such \(\beta\). Pairing it with the positive expansion of \(v\) gives
\[
                         H(\lambda)\ge H(\mu).
\]
Reverse transfer gives equality. The opposition involution preserves this height, which scales linearly on rays. Hence \(\mu=\lambda\) or \(\lambda^*\). In particular every contributing full-rank mate now has **exactly** grade one on every inward step root. Since those roots span, its first pole functional is fixed.

Duals of even central order do give equivalent constituents. Translation by a central element acting by \(-1\), followed by inversion, identifies the maps on the common normalized target. The volume changes only by \((-1)^r\). Self-duals of course require no comparison.

## Separating **all** distinct duals of odd central order

Here the remaining exception to inequivalence disappears. In summary the **exact equivalence classes** of the reciprocal-Jacobian constituents are identical weights and the dual identifications of even central order, in all ranks \(r\ge2\). We give the proof since the step from equality of a ray to the correct sign requires additional information.

### Balanced reduction to two levels of the same map

Suppose a nonzero transfer exists for distinct duals. Invert each mate, absorbing a common sign \((-1)^r\) in the transferred log volume. Since the normalizing trace scalar is the same for duals, the equations now read
\[
  F_\lambda(t)=-F_\lambda(s),\qquad
  \sum_s\omega_s=c\,\omega_t,\qquad c\ne0 .
  \tag{4}
\]
Use a positive integral multiple \(a\) of \(h_\lambda\) lying in the cocharacter lattice. Set \(t=\epsilon^{-a}u\), where \(u\) is the generic point of a connected component of \(u^\lambda=1\). This is a dominant parametrization as \(\lambda(a)>0\). Take Puiseux expansions over an algebraic closure of the function field of that component. Use residues of top forms along \(\epsilon=0\), with \(d\epsilon/\epsilon\) first. Write \(\eta\) for contraction of the invariant volume by \(-a\) restricted to a level of the monomial \(u^\lambda\), so \(\operatorname{res}\omega_t=\eta_u\). The forms on the different components or levels are translates of the same nonzero invariant form.

Only mates of nonzero residue matter. For each, its first pole functional \(b\) is nonzero, and in coordinates with one nonzero pole order its \(r-1\) angular unit residues are algebraically independent. Indeed this is exactly the test that the logarithmic residue wedge is nonzero. As a result two or more monomials tied at leading order **cannot cancel as a polynomial**. After factoring out one leading monomial, the others are distinct Laurent monomials in these independent angular residues. This applies after any fixed projection with the zero terms discarded.

Project off \(\lambda\). The leading order comparison in (4) now shows that every leading weight on the mate side must lie on that line, hence there is just one (the common leading height is positive). It is the vertex \(\lambda\), since \(-\lambda\) is not in its Weyl orbit for distinct duals. Every first step has gap at least that on the \(t\)-side by the same projected comparison. By the positive expansion argument above, equality at all first steps is necessary. Thus **\(b=a\)**. This proof uses the residue criterion directly. It does not assume that a nonzero residue was already accompanied by a particular refinement to a full flag.

Let \(y\) be the leading units in \(s=\epsilon^{-a}(y+\text{higher terms})\). The leading term of (4) gives \(y^\lambda=-1\). Let \(D\) consist of **all** differences \(\delta=\lambda-\gamma\) to weights of \(h_\lambda\)-gap one, with their positive multiplicities \(m_\delta\). For every fixed linear functional \(v\) annihilating \(\lambda\), compare the next order of the projected equations. The main monomial vanishes under projection even if the mate has intermediate fractional powers. Consequently
\[
   G_v(u)=G_v(y),\qquad
   G_v(x)=\sum_{\delta\in D}m_\delta v(\delta)\, x^{-\delta},
   \qquad \sum_y\eta_y=c\,\eta_u .                         \tag{5}
\]
Here all contributing mates are retained with repetition, and the equation on forms follows by residue. Both sides of the scalar equation use the same sign since the two minus signs cancel. We have not identified \(D\) with the edges for general \(\lambda\).

### Constant terms detected by transfer

On either connected level component an invariant torus form multiplied by a Laurent polynomial integrates over any integral cycle of top real dimension as its constant term times the period of the bare form. Indeed each nonconstant monomial times the top form is exact, by integrating in a coordinate with nonzero exponent.

Pass to a common finite cover on which all \(y\)'s are functions. After shrinking the component of \(u\) this cover is finite étale and the \(y\)'s map into their indicated levels. Integrate (5), first alone and then multiplied by \(G_v(u)^N=G_v(y)^N\), over the full preimage of a product of circles in that open. As before these circles can be chosen in any dense open and the bare \(u\)-period is nonzero. If the constant terms on all components of each given level are the same, **the two level constant terms must be equal**, since the sum of the bare \(y\)-periods is \(c\) times the nonzero lifted \(u\)-period. Individual signed degrees need not be positive.

Take a positive integer \(m\) with \(N=m H(\lambda)\) integral. A monomial in \(G_v^N\) is constant on a level component exactly when its exponent is parallel to \(\lambda\). The grade forces the exponent then to be precisely \(-m\lambda\), with no primitivity assumption. On \(x^\lambda=L\) the desired constant term is
\[
 L^{-m}\!
 \sum_{\substack{k_\delta\ge0\\ \sum_\delta k_\delta\delta=m\lambda}}
    \binom{N}{(k_\delta)}\prod_\delta
               \big(m_\delta v(\delta)\big)^{k_\delta}.     \tag{6}
\]
It is independent of the component. For **odd** \(m\) it switches sign between \(L=1,-1\).

### Why a nonzero odd moment always exists here

Only \(A\), \(D_{\rm odd}\) and \(E_6\) have nontrivial opposition. They are simply laced. The edge roots generate the entire root lattice \(Q\) integrally. Indeed they include the simple roots of the active (positive-label) nodes. Along a shortest diagram path from the active set to any inactive node, successively reflecting in the following inactive nodes adds the next simple root with coefficient one. Differencing these edge roots recovers every inactive simple root.

Let \(q\) be the central order, so \(q\lambda\in Q\). There is a signed integral expansion using the edges. Also some multiple of \(\lambda\) has a **strictly positive** integral expansion using all edges, by the positive real expansion and rationality. Add a sufficiently large even multiple of the second expansion to the first. For odd \(q\) this exhibits an odd \(m\) for which (6) has a term and \(N\) is integral.

It remains to choose a real \(v\) with \(v(\lambda)=0\) so all the nonzero terms have the same sign and at least one survives.

* With at least two active nodes take \(v\) zero on the inactive simple roots and nonzero on every active simple root, satisfying that single linear constraint. Each \(\delta\) has exactly one active simple root with coefficient one and no others, by its grade and nonnegative integral expansion. The number of factors of each active kind is fixed by \(m\lambda\). Every term therefore has the same nonzero sign.
* With one active node \(i\), the layer \(D\) is the weight set, up to its fixed central direction and sign, of the Levi module of highest weight \(-\alpha_i\) restricted to the inactive diagram. Indeed a lowering word of grade one has precisely one \(f_i\) and must start its action with this generator, since every inactive \(f_j\) kills the highest vector. All remaining factors are Levi lowerings. The vector obtained by \(f_i\) is Levi-highest since the other simple raisings commute with \(f_i\). This proves the assertion by complete reducibility. We choose a Levi functional taking just **two distinct nonzero values** on \(D\). Their counts are fixed by the total number of factors and \(v(m\lambda)=0\), so again every sign agrees.

For completeness here are the choices in the second case. Standard coordinates refer to the usual sum-zero realization for type A and orthogonal coordinates for type D. Signs throughout may be reversed.

| active node, up to duality | Levi weights used | functional |
|---|---|---|
| \(A_r\), any | an adjacent nonempty block has defining or dual defining weights | one coordinate in that sum-zero block |
| \(D_{2l+1}\), spin end | the \(A_{2l}\) weights of the second exterior power or dual | one coordinate |
| \(E_6\), node 1 | the \(D_5\) half-spin weights | one orthogonal coordinate, with values \(\pm1/2\) |
| \(E_6\), node 3 | the isolated \(A_1\) has defining weights | its coroot |

These entries follow by looking at the neighbors of the removed node, which carry label one, using Bourbaki numbering. For \(D_{2l+1}\) the row means rank at least five. The \(A\)-coordinate values for subset weights of size \(d\) in dimension \(b\) are \(1-d/b,-d/b\), nonzero as \(0<d<b\). The table exhausts single nodes not fixed by opposition.

Now (6) is nonzero and **opposite** at the two levels. This contradicts (5). It proves the asserted odd-order inequivalence. Reversing the target by hand, omitting the central minus test, or replacing a positive-label layer by only some of its monomials would not justify the comparison.

## Further consequences and checks

The **total** trace \(\sum_t 1/J(t)\) is zero. Indeed trace the log volume to the affine target. The same interior-prime argument as for (1) gives a regular top form there. Its coefficient is a polynomial. At generic target infinity write the independent target coordinates as \(R u\). Use Puiseux expansions in \(1/R\) with general independent \(u\). Every inverse log derivative in the target is \(R^{-1}\partial_u\log t=O(R^{-1})\), since each leading order in \(R\) is fixed. So the polynomial decays there. This proves vanishing and shows \(V\) is nontrivial.

* If the effective inverse, with any twisted inversion mates identified, has a doubly transitive group, and the top volume descends to these orbit labels, then \(V\) is exactly the deleted permutation module on the labels. Indeed double transitivity means the commutant on the labels has dimension two, leaving a single irreducible summand besides constants. This covers unpaired inverses and paired ones in even rank. In particular the only constant linear relation on these orbit-label reciprocal Jacobians, up to scale, is their sum.
* In odd rank with twisted inversion, the reciprocal Jacobians are opposite on mates. If the effective group contains all even sets of independent pair flips and is transitive on at least three pairs, \(V\) is exactly the representation by signed permutation on the pair differences. Indeed these lines have distinct characters on the even flips, and are permuted transitively. Thus **after choosing one representative per pair, there is no constant linear relation**. The [alternating lift lemma](ALTERNATING_DECK_LIFTS.md) gives one way to secure these flips.
* For independent vector quadratics \(t_i-t_i^{-1}=h_i\) the determinant is proportional to \(\prod_i(t_i+t_i^{-1})\). Each exchange of one root with \(-1/t_i\) changes its sign. Here \(V\) is just the one-dimensional product of all signs. Thus the dimension need not grow with the degree.
* In the range of the [suborbit exterior-trace theorem](BLOCK_LOG_TRACE_THEOREM.md), outside the disconnected vector exceptions, the same commutant argument works internally for each exterior degree \(k\) there. Take **all coefficients** of the inverse pullbacks of invariant log \(k\)-forms on all sheets, in a fixed base differential frame. Every nonzero resulting sheet vector belongs to one common multiplicity-one constituent \(V_k\). The orbital scalars in that theorem are integral as well. To see this, integrate a coordinate \(k\)-wedge on a coordinate \(k\)-torus of circles in the étale open, normalized to period one. Such a torus is obtained by freezing the other angles on a full product of circles as before. Integrating on the lifted cycle again gives an integer. Formula (2) applies with these scalars. Two exterior degrees give the same constituent exactly if their orbital scalar lists agree. In particular when both descend to a doubly transitive orbit action and have zero total trace they agree. No general classification across weights is claimed here for \(k<r\).

For an independent arithmetic test run

~~~sh
sage -python tools/audit_reciprocal_jacobian.py
~~~

The [script](tools/audit_reciprocal_jacobian.py) extracts the full first layer from actual weight multiplicities, then multiplies polynomials with exact signed coefficients. It does not use the sign argument or replace the layer by an orbit. For one representative of each single-node type in the table, and a multiple-node control, it obtains the following values of (6) at \(L=1\) for the specified functionals in the script.

| weight | \(m\) | power \(N\) | moment |
|---|---:|---:|---:|
| \(A_4,\omega_2\) | 5 | 6 | \(-225/8\) |
| \(D_5,4\omega_5\) | 1 | 5 | \(-29376/625\) |
| \(E_6,\omega_1\) | 3 | 4 | \(60\) |
| \(E_6,\omega_3\) | 3 | 10 | \(-445619475/32\) |
| \(A_4,\omega_1+2\omega_4\) | 5 | 15 | \(-24211066880/243\) |

The same run independently forms the orbital projector from actual rational inverse sheets for four independent quadratics and checks its symmetry, idempotence, rank and action. These calculations test the arithmetic of the argument. The geometric step for arbitrary rank is the residue and period comparison above.
