# Bounded-degree arithmetic on the ordered Cartan by logarithmic forms

## Theorem

Use the split number-field setup and fixed finite list of distinct strictly dominant weights from [ordered specialization](ORDERED_CARTAN_SPECIALIZATION.md). In particular there is no additional marking factor on this base. On a general ordered Cartan line the full arithmetic group over the residue field occurs **outside finitely many algebraic parameters of the following bounded degrees** over the original number field.

| Type | \(k\), degree of logarithmic form used | Allowed degree of parameter |
|---|---:|---:|
| E6 | 6 | at most 3 |
| E7 | 6 | at most 3 |
| E8 | 8 | at most 4 |

One can also require the entire geometric group over the compositum of the residue field with any preassigned finite extension containing the forced constants. Use the cyclotomic convention of [the arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md) over the **actual residue field**. The exceptions are finite for the fixed data without an effective bound here. Generality is for the fixed list.

**Stronger path theorem (Section 6).** In every proper degree-\(n\) coset cover of the general ordered line, the **finite ramification degree is strictly greater than \(rn\)**, with \(r\) the rank. Consequently general polynomial paths of degree \(m\ge1\) admit all parameter degrees up to and including \(\lfloor mr/2\rfloor\). This works directly in marked coordinates. The first argument uses invariant logarithmic forms on intermediate fields and gives the table. The second gives the full path inequality by counting zeros on the individual effective inverse and passing to arbitrary coset actions. General prescribed-pole systems on other parameter curves are allowed under the conditions there.

This is a project deduction. We use the full [strict group theorem](STRICT_EXCEPTIONAL_MONODROMY.md), its exclusive odd branches, the [order and log-residue arguments](BLOCK_LOG_TRACE_THEOREM.md), the [highest-coordinate branch degree estimate](HIGHEST_LINE_PULLBACK.md), and the published arithmetic theorem specified below. There is no new determinant classification here.

## 1. Ambient setup

Write \(V\) for the marked complex Cartan of rank \(r\), \(P=\mathbb P(\mathbb C\oplus V)\), and \(H_\infty\) for the hyperplane at infinity. Write \(G_*\) for the joint geometric group on all inverse points. This is the full subgroup of the product of wreath groups with the allowed total shifts. In particular it gives **independent full symmetric groups** on the packet sets, with pure permutations available, and contains all independently supported sum-zero shifts. Packets are singletons, central translates or the twisted inversion pairs of faithful E7. Their sizes within a factor are constant. Every packet count \(p\) exceeds nine. For instance use the effective facet calculation of [the low-genus proof](LOW_GENUS_INVERSE_THEOREM.md), also recalled below.

For any proper subgroup \(H<G_*\), normalize \(P\) in the corresponding intermediate field of the splitting cover. Denote this normal finite map by \(X\to P\), of degree \(n=[G_*:H]>1\), and its general line section by \(C\). It is smooth, projective and connected. Indeed normality and finiteness keep singularities away from a general section. Successive pullback hyperplane cuts are irreducible by Bertini, since the remaining image dimension is at least two at each cut. We can equally use the full Galois normalization to see the survival of the whole geometric group on the general line. There are only finitely many subgroup choices.

Write \(B\) for the **reduced** inverse of \(H_\infty\) and \(E=B|_C\). Near \(C\) the boundary is smooth and \(E\) is reduced, even if the scheme pullback of the infinity point is multiple. Indeed over a general point of \(H_\infty\) each reduced component is étale along the boundary by generic separability. The \(r-1\) hyperplane equations of the line restrict to transverse parameters there. Thus \(C\) meets \(B\) transversely. Write \(L\) for the pullback hyperplane bundle on \(C\), so \(\deg L=n\).

## 2. Intransitive packet image gives a logarithmic differential

Suppose \(H\) acts intransitively on the packets in some entry. Take a nonempty proper invariant subset \(S\) of that packet set. On the torus of the entry take a nonzero invariant \(k\)-form \(\eta\), a wedge of \(k\) independent character logarithmic differentials, where \(k\) is as in the table. It is fixed by central translations and, since \(k\) is even, under any twisted inversion. For each packet \(i\) let \(\eta_i\) be its pullback by one inverse at the generic target. These are nonzero rational forms on the splitting field, by generic étaleness. They are independent of the chosen lift within a packet, and Galois permutes their labels accordingly.

The sum
\[
                             \omega=\sum_{i\in S}\eta_i
\]
descends to a rational form on \(X\), by separability and \(H\)-invariance. It is nonzero. Otherwise every subset sum of that size would vanish by the symmetric action. Comparing subsets differing by one letter would make all the forms equal, and then zero in characteristic zero.

**Pole check.** This form is regular at all finite prime divisors and has at worst a logarithmic pole along infinity. Here are details of the argument used also in [block log trace](BLOCK_LOG_TRACE_THEOREM.md).

Extend a divisorial valuation to the full splitting field. Wedges of logarithmic differentials are logarithmic there by writing each character as a unit times a power of a uniformizer. If the inverse stays in its torus the forms are regular. At a finite divisor where it escapes, choose a lattice basis adapted to its nonzero order vector. There are \(r-1\) angular unit characters. Their residues have transcendence degree at most \(r-3\) over the constants. Indeed the top weight face in the growth direction has positive radial degree, since zero is interior to the weight polytope. The gradient stays finite, so the leading face gradient vanishes. After factoring a radial monomial, both the angular face polynomial and all its first derivatives vanish, by contraction in the radial direction. Its zero locus is reduced, even in the simply connected character lattice. For a point face no vanishing is possible. For any positive-dimensional face, each edge carries a complete multiplicity-one simple string in its root direction, still with simple nonzero roots on power covers. A repeated Laurent factor would have to contribute the same exposed vertex at both ends of every edge, hence have a point polytope by connectivity. Thus the singular locus in the angular \((r-1)\)-torus has dimension at most \(r-3\), as asserted.

A log residue would use \(k-1\) angular differentials. Since \(k\ge r-1\), this residue vanishes. Both logarithmicity and vanishing of residues descend at the original prime. For example take a log frame consisting of the differential of the uniformizer divided by that uniformizer and lifts of residue parameters' differentials. Under finite extension its transverse coefficient reduces to the nonzero ramification index, and the tangential parameters stay independent by separability. Thus poles in coefficients and nonzero residues could not disappear upstairs. This proves the check, including along affine branch divisors.

By avoiding closed subsets of codimension at least two, the chosen general curve lies in an open on which \(\omega\) is a section of \(\Omega_X^k(\log B)\). Its restriction as an **ambient bundle section** on \(C\) is nonzero, since general line sections sweep \(X\). We are not pulling a higher differential back as a \(k\)-form intrinsic to a curve.

## 3. Ramification from the conormal sequence

On \(C\) we have the exact sequence
\[
       0\longrightarrow N^*_{C/X}\longrightarrow
       \Omega_X^1(\log B)|_C\longrightarrow\omega_C(E)
       \longrightarrow0,\qquad
       N^*_{C/X}\simeq (L^{-1})^{\oplus(r-1)} .
\]
The conormal description follows from the hyperplane complete intersection. At a boundary point use a local equation of \(B\) as the parameter of the curve and complete by the equations cutting the curve. This gives the asserted log sequence with **no boundary twist on the conormal**.

In the \(k\)-th exterior power the pure conormal subbundle has no sections by negative degree. The nonzero section of Section 2 therefore gives a nonzero section in some copy of
\(\omega_C(E)\otimes L^{-(k-1)}\).
Consequently
\[
             2g(C)-2+|E|\ \ge\ (k-1)n .
\]
The ramification contribution at infinity is \(n-|E|\). Riemann–Hurwitz gives the particularly useful estimate
\[
           R_{\rm fin}
             =2g(C)-2+2n-(n-|E|)\ \ge\ kn .                     \tag{1}
\]

There is also **nonzero** ramification at infinity. We explain this point to justify the arithmetic endpoint. In the chosen entry take the facet for node four, with primitive normal \(v\) in the effective cocharacter lattice and height \(a_v=\lambda(v)\ge21\) by the inverse Cartan rows and strict dominance. On an ordinary general line use the local parameter \(t\) at infinity. The target is \(t^{-1}y_0+y_1\) with general \(y_0\). Substitute \(v(t^{-1/a_v})T\) in the source, using cocharacter notation. After multiplying the equation by \(t\), the initial map is the full gradient of the face. It has invertible differential at the positive identity since the face weights span the ambient vector space. Thus there is a simple solution for general \(y_0\), giving a Puiseux lift. Continuing once rotates its leading unit by \(v(\zeta)\) for a primitive \(a_v\)-th root of unity (up to orientation). Primitivity gives \(a_v\) distinct effective points in this cycle. A twisted mate would have the opposite nonzero valuation and therefore never belongs to this cycle. In particular the inertia permutation on packets is nonidentity.

The core of \(H\) in \(G_*\) projects to a normal subgroup of the full packet symmetric group preserving \(S\). Any nonidentity normal subgroup there is transitive, impossible for this proper invariant subset. Hence this inertia is nontrivial on the cosets and \(|E|<n\). We conclude
\[
                             R_{\rm total}>kn.                   \tag{2}
\]

**Strict finite estimate in E7.** Here \(r=7,\ k=6\). Apply the construction to all seven basic invariant logarithmic six-forms on the torus. Their sums over the chosen subset give seven linearly independent global sections of the restricted ambient bundle on \(C\). Indeed evaluate a proposed constant relation at **all** points of \(C\) above one general target on the line in the common étale open. Identify ambient cotangents by étale pullback with the target cotangent at that point. One sees every translate of the chosen subset as the coset varies, hence every subset of its size. A vanishing relation would give zero sums for all such subsets of the same combination of the seven forms. Subtracting forces the combination to vanish at every individual inverse. The differential is invertible there and the seven basic forms are a basis at each torus point. Thus all coefficients vanish.

Equality in (1) would make \(\omega_C(E)\otimes L^{-5}\) a degree-zero line bundle, with at most one global section. Its multiplicity in the projected exterior-power sequence is \(\binom65=6\), and we have already excluded sections of the kernel. This contradicts the seven independent sections. Therefore \(R_{\rm fin}>6n\) in E7 even in the intransitive case.

## 4. Transitive projections and the odd inertia count

Suppose now that \(H\) is transitive in each packet projection. We prove the strict bound \(R_{\rm fin}>kn\) here. On a general ordered line there are, for each entry, at least \(78h\) separate finite branch values of odd packet inertia, with \(h=12,18,30\) respectively. At each, the inertia is trivial in every other entry. Indeed its quotient branch has degree at least 78 in the highest basic invariant, by [the vertex degree estimate](HIGHEST_LINE_PULLBACK.md). Its ordinary Cartan degree is at least \(78h\) by algebraic independence of the homogeneous invariants. Pullback may split but is reduced. Every component dominates that quotient divisor under the finite Weyl map and is generically off the reflection discriminant by nonconicality. Thus meridians retain the odd sign. See also the [small-index audit](GENERAL_LIE_LINE_AUDIT.md).

Here is a counting bound that does not assume an isolated transposition geometry on this branch. Suppose some transitive packet projection \(U\subseteq S_p\) of \(H\) fails to contain \(A_p\). Then the fraction of three-cycles belonging to \(U\) is at most \(1/4\). To verify it, form the hypergraph of triples supporting three-cycles in \(U\). Within each connected component these cycles generate the full alternating group. Indeed once a set of at least three letters carries the alternating group, a triple meeting it in two enlarges it by one letter. Conjugate by the old alternating group, transitive on unordered pairs, and invert cycles as needed. For a triple meeting it in just one, conjugate an old triple using that shared point by the new cycle to obtain a triple meeting in two. Adjoin one new letter this way and then the other. Transitivity of \(U\) gives equal component sizes, hence at most \(p/2\) since the whole alternating group is missing. The probability that a random triple lies in one component is then at most \(1/4\), by fixing one letter and choosing the other two without replacement.

For a separate odd inertia \(\tau\) of that entry let \(f\) be its fixed fraction on \(G_*/H\). In its single packet projection choose a transposition \(b\) moved by conjugation by the projected \(\tau\), possible as the center of \(S_p\) is trivial. Lift \(b\) by a pure packet permutation. The product \(\tau b\tau^{-1} b^{-1}\) fixes at least \(2f-1\) of the cosets, being a product of \(\tau\) and a conjugate of its inverse. Its packet projection is a three-cycle or a double transposition. In the latter case take a product of two suitable conjugates to obtain a three-cycle in projection, with at least \(4f-3\) of the cosets fixed. For example use projected double swaps \((12)(34),(12)(35)\). These estimates require no information about the shifts of the lifts.

But an element projecting to a three-cycle fixes at most \(1/4\) of the cosets. A fixed coset requires that conjugation into its stabilizer put that projected cycle into the conjugate of \(U\). Equivalently conjugate the element by a uniform member of the ambient group and test membership in \(H\). The projected conjugate is uniform among three-cycles. Hence \(4f-3\le1/4\), i.e. \(f\le13/16\), also valid when the first commutator already gives a three-cycle. Its use for the original \(\tau\) gives at least \(3n/32\) ramification contribution at each such branch point, since each nontrivial cycle contributes at least half its length. This proves the strict claim by \(78h\cdot3/32>k\).

It remains to suppose all packet projections contain their alternating groups.

* If any packet sign combination vanishes on \(H\), a separate odd inertia in its support has no fixed coset. Again the count suffices. Otherwise all packet signs are independent in the projection of \(H\). Hence its projection onto packet permutations is the full product of symmetric groups. This follows by induction and the subdirect product lemma, since every nontrivial common quotient with one symmetric group would force a sign relation.
* Intersect \(H\) with the ambient shift kernel. If its projection at any paired or triple entry is nonconstant in packet coordinates, commuting with a lift of an independently supported transposition comparing two unequal coordinates gives a pure shift difference there. Thus the whole independent sum-zero module there lies in \(H\). Otherwise, if some entry has only constant projected vectors in this intersection, the same holds in every conjugate. For a separate odd inertia \(\tau\) there take a pure difference \(u=e_i-e_j\) in that shift module, using a moved \(i\) and \(j\ne i,\tau(i)\). Its change under \(\tau\) is nonconstant, by its nonzero entry at \(\tau(i)\) and support of size at most four. Thus \(\tau\) and \(u\tau u^{-1}\) have no common fixed coset. The same branch count applies with fixed proportion at most \(1/2\).
* We may therefore suppose \(H\) contains every independent sum-zero shift. Modulo these shifts the ambient group is the direct product of the packet groups and the ternary total subgroup. The projected subgroup surjects onto the packet groups jointly. There is no correlation with a ternary abelian factor since products of symmetric groups have no nontrivial abelian quotient of odd order. Thus the proper fixed field contains a cubic total subfield in E6, the only type here with nonzero totals. In [the product formula](STRICT_ARITHMETIC_MONODROMY.md) at least one complete orbit has nonzero order modulo three. There are at least 27 distinct hyperplanes in such an orbit. Their intersections with the general line give at least 27 distinct ramified values in this degree-three quotient. At each such value inertia has all cycles of length divisible by three on the original cosets by projection. Hence \(R_{\rm fin}\ge27\cdot 2n/3>kn\).

This proves (1) and (2) for all proper subgroups.

## 5. Arithmetic and paths

Work over the fixed number field after adjoining any forced constants, or over any fixed finite extension thereof. The geometric result gives the whole arithmetic group there by the previous arithmetic upper bound. If specialization shrinks this group, some proper coset cover has a point of the same residue field as the parameter. By (2) and [Song–Tucker, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6), only finitely many such points have degree at most \(k/2\). Apply this to all proper subgroups and restore any cyclotomic action as in the [ordinary Lie path proof](GENERAL_LIE_LINE_SPECIALIZATION.md). Here \(k\) denotes the form degree throughout, not the number field.

For a general polynomial path of degree \(m\), finite contributions multiply by \(m\). Indeed a general path meets the same finite divisors transversely in \(m\) times their degrees and avoids all codimension-two exceptions. For a general vector of rational functions with poles bounded by a prescribed divisor of \(m\) distinct points on the projective line, the same holds. Each affine divisor equation of degree \(d\) has a pole of order \(d\) at each prescribed pole by generality of the leading vector there, hence \(md\) simple finite intersections away from those poles. Now in addition each pole is transverse to a general point of the hyperplane at infinity, so **all** contributions, including infinity, multiply by \(m\). For arithmetic choose a pole divisor defined over the number field.

Connectedness and group preservation for these families follow by Bertini on the full torsor times the open parameter curve, successively imposing each graph equation. The linear systems use the constant, a nonconstant parameter function and the next target coordinate, so have image dimension at least two at each cut. See [the path audit](GENERAL_LIE_LINE_AUDIT.md) for this argument. Song–Tucker thus gives the claimed degree thresholds, including equality for the simple-pole family. The same simple-pole conclusion extends to an arbitrary smooth projective geometrically integral parameter curve whenever the complete system of the pole divisor is base-point-free and nonconstant, by the same incidence argument and Proposition 2.3 with that target genus. Its linear system separates first jets away from finitely many points, and general maps miss all affine branch loci at those exceptional points away from the poles.

The bounds are sufficient. In particular the finite estimate above is strict in E7, also giving the endpoint on polynomial paths there. In E6 and E8 the argument above makes no strictness claim from the finite estimate alone. No bound here is claimed uniform in the finite list or valid for special lines through the origin.

## 6. Stronger result including **every polynomial endpoint**

Here is a second treatment of the intransitive case that gives strictly more information. In **all three types**, every proper coset cover of the general ordered line has
\[
                            R_{\rm fin}>r n.                       \tag{3}
\]
Consequently general polynomial paths of degree \(m\) admit the inclusive arithmetic range
\[
              [\text{parameter field}:\text{original field}]
                    \ \le\ \lfloor mr/2\rfloor .
\]
This applies also to the simple-pole families above. In particular the sufficient bound in E7 is \(\lfloor7m/2\rfloor\). For \(m=1\) the integer ranges of the opening table are unchanged. The first proof is retained for its direct construction of forms on intermediate fields.

Section 4 already gives (3) whenever all projections are transitive, since its explicit constants exceed even \(r\). We handle any intransitive projection using **one packet** first and then a permutation estimate. This argument is related to the older [Jacobian bound](ESCAPE_JACOBIAN_AND_BLOCKS.md) and the [degree deficit](DEGREE_DEFICIT.md), but does not require a mixed-volume inequality. For a separate verification see [the packet calculation](ORDERED_PACKET_RAMIFICATION.md). The [log audit](ORDERED_LOG_AUDIT.md) treats the subset estimate and several boundary questions independently.

### A positive logarithmic zero from a singular face

For one entry let \(T\) now be the **effective** torus and \(F\) its gradient. Normalize \(P\) in \(\mathbb C(T)\), obtaining \(X_T\) with finite map \(\pi\) of degree \(N\). This field is still the actual effective inverse before any twisted pairing. Take a nonzero invariant **top** logarithmic volume \(\eta\) on \(T\), in every rank including seven. By Section 2 it gives a rational section of the log canonical line bundle near all codimension-one points of \(X_T\), regular there, with logarithmic boundary only at reduced infinity. Its zero order at such a point means order as that log section, so ordinary order at finite primes.

We claim that at least one prime has **positive** such order. Suppose otherwise.

* At a finite prime with nonzero torus order vector, use a character coordinate with nonzero order and \(r-1\) angular units as in Section 2. In the log frame of the discrete valuation, the reduced matrix of the character logarithmic derivatives has rank at most \(1+(r-3)=r-2\), by the angular transcendence-degree bound. The radial row contributes at most one and the angular rows have zero transverse log coefficient. The determinant is therefore divisible by the **square** of a uniformizer by elementary matrix reduction. This gives a zero even as an ordinary top form, contradiction. Thus at every finite prime all character orders vanish.
* At an infinity prime some character must have nonzero order since target coordinates have poles. Nonvanishing of the log section now requires \(r-1\) algebraically independent angular residues. Therefore orders of Laurent polynomials are computed by the minimum of their term orders. Indeed a nonempty sum of equal-order terms becomes a nonzero angular Laurent polynomial after dividing by a monomial of that order. In particular for the pole order \(e\) of a general affine target coordinate at this prime,
  \[
                    e=\max_{\mu} -\operatorname{ord}(t^\mu),
  \]
  where \(\mu\) runs over the weights. Every nonzero weight occurs in at least one gradient coordinate and a general linear combination retains them. The number \(e\) is also the multiplicity of \(\pi^*H_\infty\) there.

It follows by normality that **every individual weight monomial**, as well as \(1\), is a section of \(\mathcal O(\pi^*H_\infty)\). These sections have no common base point, since they linearly generate the pullbacks of the homogeneous coordinates \(1,F\), using the affine trivialization. Consequently their joint map from \(X_T\) to projective space has image equal to the projective closure of the monomial image of \(T\). Indeed it agrees on a common dense open, and \(X_T\) is projective. The linear projection center given by vanishing of \(1\) and every component of \(F\) must miss that closure.

This is impossible. Choose two nonadjacent simple nodes. In the normal chamber set their orders zero and all others strictly positive, exposing a two-dimensional face since all Dynkin labels are positive. After the vertex monomial is removed, the face character is the product of the two positive-length simple strings, by the commuting rank-one factors of this Levi (or direct highest-weight lowering). Choose nonzero roots of both strings simultaneously in the two independent root letters, possible even on a finite torus lift. The face polynomial and its whole gradient then vanish. In the projective monomial closure this means a point in the forbidden center. Indeed approach those letters along the exposing cocharacter in the growth direction, using a positive integral multiple, and divide all coordinates by the vertex growth. Only the face monomials survive, and the coordinate \(1\) vanishes too since the height is positive. This contradiction proves the claim.

### Counting the Weyl orbit of a zero

A finite prime with zero torus order vector cannot itself supply any positive order. To see this, its center on \(T\) exists since all coordinates are units. This center maps dominantly to the target divisor by finiteness of \(X_T\) and agreement of the rational functions. Its dimension is therefore at least \(r-1\), and it is a proper center because the valuation is nontrivial. At this torus divisor the discrete valuation ring already determines the valuation and the ordinary log volume is a unit.

Thus every positive zero has a nonzero torus order vector. The Weyl action extends to \(X_T\) by equivariance and normalization. It preserves reduced infinity and multiplies the volume by a sign. All translates of the zero are zeros, with transformed order vectors. The orbit of **oriented** nonzero vectors has size at least \(27,56,240\), respectively. Indeed move a vector to the closed dominant chamber and use the smallest index of a maximal parabolic Weyl subgroup, computed by deleting one node. Distinct vectors give distinct prime divisors. On restricting to a general line each such prime contributes at least one zero, even above infinity. The prime is finite over a hypersurface and the general section meets it at smooth transverse points avoiding all other primes in question.

Apply the top exterior power of the sequence of Section 3 on \(X_T\). Now the restricted section lies in the **single** line bundle \(\omega_C(E)\otimes L^{-(r-1)}\) on this effective inverse curve. Its zero degree is exactly \(R_{\rm fin}-rN\), by the same calculation as (1). Therefore the finite ramification degree is at least \(rN\) plus the indicated orbit size.

Write \(p\) for the packet count. In the unpaired case the effective inverse is already a packet. In faithful E7 the involution \(t\mapsto z/t\) divides \(N\) by two. The finite ramification degree divides by two as well. Indeed no inertia of this involution occurs over any finite target divisor. At an escaping prime its nonzero order vector is negated. At a nonescaping prime a trivial action on the residue would require a generic torus limit fixed by the involution, impossible because the fixed set is finite and the image dominates the target divisor. Thus over a general ordered line this intermediate double cover has no ramification above finite points. In all cases we obtain the single-packet finite ramification bound
\[
                       R_{\rm packet,fin}\ \ge\ rp+27.              \tag{4}
\]

### Passing the estimate to arbitrary intransitive projections

For a permutation \(\sigma\) on \(p\) letters moving \(b>0\) of them, take a uniformly random \(a\)-subset \(S\), \(0<a<p\). Count by \(Z\) the directed pairs \(i\in S,\ \sigma(i)\notin S\). The subset is moved exactly when \(Z>0\). Put \(U=a(p-a)\). Directly
\[
 E Z=\frac{b U}{p(p-1)},\qquad
 \frac{E[Z(Z-1)]}{E Z}
   \le \frac{(b-1)(U-p+1)}{(p-2)(p-3)} .
\]
Indeed distinct counted pairs must use four distinct indices. After one pair is counted at most \(b-1\) pairs remain, each with conditional probability at most \((a-1)(p-a-1)/((p-2)(p-3))\). By Cauchy–Schwarz,
\[
 \Pr(Z>0)\ \ge\ \frac{(E Z)^2}{E[Z^2]}
     \ \ge\ \frac bp\,
       \frac{U(p-2)(p-3)}
            {(p-1)((p-1)U-3p+5)}
     \ >\ \frac bp\left(1-\frac3{p-1}\right).
\]
The middle inequality uses \(b\le p\). Apply this to powers of every meridian, allowing zero motion on identity powers. The normalized permutation index equals the average moved proportion of those powers, since the average fixed count is the orbit count.

When the projection of \(H\) preserves a proper nonempty subset of this size, the coset action maps equivariantly onto all \(a\)-subsets with equal fibers. Its moved proportions are at least the corresponding subset proportions. Summing the normalized indices at finite values, (4) therefore gives
\[
              R_{\rm fin}/n\ \ge\
              \left(1-\frac3{p-1}\right)(r+27/p)>r .
\]
For the last inequality \(p\ge126\) suffices for \(r\le8\), since \((27-3r)p>108\). In fact at the node-four pole in Section 3 we may use its entire Weyl orbit of oriented or unoriented vectors. The lines span, so at least \(r\) distinct directions each give at least 21 packets at the same general pole target. This verifies the count without any estimate on total degree from volume. It completes (3).

For a general degree-\(m\) polynomial path the finite comparison multiplies (3) by \(m\). Thus no assumption about remaining ramification at its single pole is needed for the inclusive endpoint. The same argument on an arbitrary smooth projective parameter curve works for any prescribed effective pole divisor with base-point-free nonconstant complete system, allowing multiplicities. With prescribed interpolation jets as in [the path audit, Section 5](GENERAL_LIE_LINE_AUDIT.md), replace \(m\) by the pole degree minus the total interpolation multiplicity at bad points, subject to the same freedom hypotheses. The strict finite comparison suffices in all these cases.

## 7. A geometric consequence for substitutions

For E6 the first possible loss on a general ordered line occurs no earlier than genus **25**. Through genus 25 the only possible proper intermediate field is
\[
              \mathbb C(s)\big(\sqrt[3]{\Delta_{27}(a+s b)}\big)
\]
when its character belongs to the joint total span, as tested in the highest-line note. If present this field really has genus 25. On an ordered line the determinant has 27 distinct simple zeros and degree divisible by three, giving 27 branch points for this cyclic cover. The same classification through genus 25 in E7 and E8 leaves **no** proper intermediate field.

Indeed (3) gives \(g>1+(r/2-1)n\). Thus degree \(n\ge126\) cannot contribute in this range. Smaller coset actions kill the independent pure alternating groups by simplicity and order, since every packet count is at least 126. Commutators with the shifts then kill each sum-zero module too. This leaves only packet signs and ternary totals. Any quadratic subfield ramifies at the numerous exclusive branch values of an entry in its support. In a nontrivial cubic total, distinct contributing hyperplane orbits have disjoint simple zeros on the general ordered line. Every orbit other than the minuscule one has more than 27 members, by the E6 parabolic counts for oriented normals with nonzero reduced order. Thus any such cubic already exceeds genus 25 by Riemann–Hurwitz. The minuscule column alone gives exactly the field displayed, with linear relations unchanged because all those zeros remain separate. This proves the assertion.

Consequently arbitrary nonconstant base changes from curves of genus at most 24 preserve the full ordered geometric group. At genus 25 any loss must be exactly that minuscule cubic, and requires that the substitution itself identify the function field of the new curve with the indicated cubic field over the line. Indeed a nonconstant map between two curves of the same genus greater than one has degree one. This is a geometric conclusion for the ordered line. The highest Kostant line on the adjoint quotient has a different, genus-zero cubic possibility.

