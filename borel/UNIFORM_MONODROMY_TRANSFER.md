# Total shifts and invariant partitions in all ranks

## Setting and answer

Use the [trace projection](https://arxiv.org/abs/math/0109066) and the [explicit weight gradient](https://arxiv.org/abs/1701.01538) over \(\mathbb C\). Take any nontrivial irreducible of a simple simply connected group of rank at least three. Exclude the independent vector quadratics, addressed separately below. Use \(P,Q,M=Q+\mathbb Z\lambda\) for weight, root and effective lattices, and \(C\) for the representation kernel. Write \(D\) for the deck group on the simply connected torus, as determined by the [all-weight deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).

* In the unpaired case \(D=C\).
* Pairing occurs precisely for a self-dual weight of order two modulo \(Q\). Here \(D=C\rtimes\langle j\rangle\), \(j(t)=z/t\) for any central lift of the effective minus sign, with inversion action on \(C\). Then \(D_{\rm ab}=C/2C\times\langle j\rangle\).

On the generic inverse choose one origin per free \(D\)-orbit. Let \(p\) count these orbits. Each ordered or unmarked continuation permutes them and shifts their labels, commuting with deck operations. This is a subgroup of a wreath group \(D^p\rtimes S_p\), using right shifts in left deck coordinates (equivalently invert right labels for ordinary composition). **Total** means the product of the shifts in \(D_{\rm ab}\). This homomorphism is independent of origins. We compute its image \(B\) without assuming that the group on the orbits is known.

Whenever the [matching argument](CONICAL_INERTIA_THEOREM.md) or another proof supplies the full kernel of total, the **exact** answer is then
\[
          \{(d_1,\ldots,d_p;\sigma):\ \prod_i[d_i]\in B\}.
          \tag{1}
\]
Intermediate central levels are obtained by projection. The unmarked answer also holds over the Lie algebra. Indeed equivariance puts each inverse of a regular semisimple element in its torus. Conjugation gives the pullback of the simultaneous Weyl quotient there, and the geometric generic conjugacy orbit is integral. This identifies geometric splitting groups. Equality (1) is **not** proved for every weight. The following total rules are unconditional in the specified rank.

## Ordered total

In the unpaired case use the [ordinary norm formula](GENERAL_ROTATION_FORMULA.md). Take the torus product of all effective inverses. Its valuations at the affine escape hyperplanes generate the allowed translation total in \(C=X_*(T_{\rm eff})/X_*(T_{\rm sc})\). For self-dual weights the total vanishes. Only A, odd D and E6 can require the general unpaired norm here.

In the paired case the inversion total is zero. For each escape wall \(H\), choose an orientation on its normal line. Sum the effective cocharacter orders of just the escaping places in this orientation, with residue degrees. Their classes in \(C/2C\) generate the allowed translation total, taking one sum per wall. Indeed a meridian cycle on deck orbits with inversion return would have to preserve a limiting effective torus point fixed by central inversion or preserve a nonzero valuation vector under negation. The former fixed set is finite, the latter impossible. Each cycle therefore closes on an effective representative. Its translation return on lifting is the valuation vector in the stated quotient. Interior representatives have zero orders. Inversion interchanges the two orientations, and affine meridians and their conjugates generate.

For an exact matrix test choose a basis of effective characters \(a\), form
\[
                    \operatorname{Norm}_{\rm eff}(u+t^a)
\]
over the ordered rational target field with **indeterminate** \(u\), and factor the denominators. For a primitive oriented normal \(v\) the exponent on \(H\) in the common denominator of the coefficients is \(b_H|\langle a,v\rangle|\), where the required sum is \(b_Hv\). This is the negative-order part of the norm, since opposite orders occur equally often by inversion and no accidental leading cancellation is possible. See the [signed proof](SIGNED_TRANSFER_AND_ESCAPE.md). Factorizations, if needed, are geometric. All these norms are ordinary multiplication determinants in the generic Laurent inverse algebra. Thus the rule also applies to weights for which no explicit boundary resolution is known.

## Forgetting the marking

Modulo the ordered image, total on the unmarked base factors through \(W\), by lifting loops through the marking cover. Use a common free open and small transverse half-turns with reflection return. The following list is exhaustive.

1. Unpaired weights add nothing, except possibly integral B. For integral B the [binary rank test](B_TENSOR_BINARY_RETURN.md) gives the answer solely from the shifted frequencies.
2. For paired weights the effective inversion total stays zero, **except in B**, where a short reflection contributes one and a long reflection zero.
3. Paired weights add no translation bit in any type except possibly \(A_{N-1}\) with \(4\mid N\). Even there, no further test is needed if the ordered translation bit already occurs. Otherwise the discriminant test below decides. We have no example where this residual A test adds a bit.

In particular on effective sheets wherever (1) is proved, the unmarked effective group is determined solely by the degree, pairing and whether the type is B. If (1) is unknown, zero additional total by itself does not exclude enlargement *inside* its kernel.

### Unpaired proof

Let \(s=s_\alpha\). Unless this is the short B exception, \(\alpha^\vee\) evaluates surjectively on \(Q\) by the Cartan columns. Hence its torus meets the center trivially. The effective product has order vector zero at the reflection wall. Indeed the vector is perpendicular to the wall and invariant by \(s\). It thus extends as a torus point at the generic wall even when individual sheets escape. After quotienting lifts by ordered totals its lift is rational and also specializes, by the norm formula. Return compares this point with its reflection, so the possible extra total is both central and in the image of the coroot torus. It is trivial even modulo the ordered subgroup, since upstairs the entire inverse image of the effective identity is central. This argument uses no self-duality. Short B is covered by the separate binary theorem.

### Paired proof

First suppose \(\alpha^\vee\) evaluates onto \(\mathbb Z\) on \(Q\). At an interior limit, a block cycle cannot accumulate inversion. The limit would be fixed by a translated inversion or by one composed with \(s\), in loci of dimension at most one, insufficient to reach a general wall point. A pure translation is impossible by the same coroot-center test. This includes cycles of arbitrary lengths, since an even return drops the reflection.

At an escaping block cycle project to the angular torus, the quotient by the coroot subtorus. The projected limits exist by the residue identity. Reflection acts trivially there. On the simply connected level a pure translation return is therefore again trivial. For inversion return the **effective** angular limit \(a\) satisfies \(a^2=\bar z\), where \(\bar z\) is the projected effective minus sign. This is a nonidentity element because the coroot torus contains no nonidentity central element even on the effective level. Each such label is a constant and is independent of which member of the effective pair is used.

The cycles with inversion return and label \(a\) correspond bijectively, preserving lengths, to those with label \(\bar z a\). Indeed transport by multiplication by \(z\), which negates the target. Over the generic transverse disk one may implement this over the algebraic closure of the tangential field by a substitution negating tangential parameters and sending the transverse parameter to its negative, compatibly on all fractional powers and fixing constants. The substitution commutes with transverse half-turn and the Weyl return. Composing it with multiplication on the source gives a comparison on the same generic disk. The two labels are distinct. Thus the inversion total cancels. The compared shifts are conjugated by multiplication by \(z\), which sends \(j\) to \(z^2 j\). Modulo \(2C\) this also gives cancellation of translation unless \(z^2\notin2C\).

The standard center list leaves only \(4\mid N\) in A and odd D for this last issue. In odd D pairing means the effective vector torus and \(j(t)_i=-1/t_i\). At a swap wall invert two untouched positions instead. There are at least two since \(D_3\) is taken as \(A_3\). The two untouched limits for an inversion return are square roots of minus one. Their signs both switch under this commuting Weyl element, which fixes all deck transformations. Compare geometric cycles by the same tangential substitution argument with the transverse parameter unchanged. This cancels translations too. This argument extends the [signed return calculation](SIGNED_TRANSFER_AND_ESCAPE.md).

The only reflection still untreated for effective inversion is short B with spinorial highest weight. Here there is no translation kernel. The all-weight [spinorial sign argument](SIGNED_TRANSFER_AND_ESCAPE.md) gives odd return by comparing the degree modulo four with the fixed-torus degree, including all escaping cycles. Its argument needs rank at least three, with no stable-rank restriction. This completes the list.

### The remaining type A discriminant test

Assume the ordered translation bit is zero. Choose the character \(\eta:D\to\{\pm1\}\) detecting the translation modulo \(2C\), with \(\eta(j)=1\). A different choice on \(j\) would have the same final answer since the inversion total is zero on both bases. Quotient the simply connected points by \(\ker\eta\). There are \(2p\) sheets, two per deck orbit. The permutation sign there is precisely the translation total, since permuting whole pairs has even sign.

Choose a Laurent polynomial invariant under \(W\) and \(\ker\eta\) separating these \(2p\) sheets over the generic marked target. This can be done by enumerating orbit sums and rational linear combinations until the multiplication polynomial on the invariant inverse algebra is separable of degree \(2p\). Finite-group invariants separate orbits by interpolation. No nonidentity Weyl element takes one generic marked inverse to another in the same fiber, by equivariance and trivial target stabilizer. Thus the enumeration terminates.

Let \(\Delta\) be the discriminant of that polynomial. It is Weyl invariant and its Vandermonde square root is rational on the marking by zero ordered sign. Its Weyl sign is exactly the remaining bit by the chosen invariance. A transposition suffices. At the corresponding wall with local anti-invariant equation \(x\), write the rational square root as \(x^j\) times a unit. Reflection fixes the residue, so its sign is \((-1)^j\). Equivalently **add the bit precisely if** \(\operatorname{ord}_H\Delta=2\bmod4\), allowing poles. Using the field discriminant only up to squares on the marking without a Weyl-invariant choice could lose this information.

## All invariant partitions when (1) holds

For \(p\ge3\), every proper invariant partition consists of the orbits of a subgroup of \(D\), and all such partitions occur. Indeed a sheet stabilizer is transitive on the sheets outside its deck orbit. Move their orbit indices by \(S_{p-1}\), and realize any required shift with an opposite shift at a spare index. Thus a block meeting the outside contains it, too large for a proper block since \(p\ge3\). Within any one deck orbit the full right regular action occurs, so its blocks are right translates of a subgroup in left deck coordinates. Pure permutations transport the same subgroup to all other orbits. Conversely left subgroup orbits are always preserved since continuation commutes with deck action. The proof works on central intermediate levels as well. Thus the invariant partitions classify the intermediate function fields by taking invariants under the corresponding deck subgroup, plus the original target at the indiscrete partition. This need not be a chain of fields.

For the [independent quadratics](VECTOR_AND_SHORT_ROOT_MONODROMY.md) the ordered action is regular elementary abelian. Every subspace gives an ordered partition. Unmarked, retain only subspaces invariant under the stated linear Weyl action. Explicitly on the vector label space \(V=\mathbb F_2^n\) these are zero, the constant line, the even-sum subspace and \(V\), with coincidences allowed. Subtract a transposed nonconstant vector to obtain a two-position vector, whose conjugates span the even subspace. For the additional Spin bit \(b\), subspaces containing it are inverse images of these. A subspace avoiding it is a graph over its projection, which must be annihilated by all shear vectors. In B this leaves only zero. In D it leaves zero or a graph on the constant line, with either value for the lift of its generator. These claims use the actual shear formulas and include the low-rank vector identifications.

The small cases outside the rank and orbit thresholds have their own direct descriptions. The preceding results are internal deductions from the cited project arguments, standard center data, norms and basic covering theory. No general proof of (1) follows merely from this list of totals.
