# Independent audit of the signed exterior monodromy proof

I checked the [axial separation proof](SIGNED_ALL_EXTERIOR_POWERS.md), the [terminal determinant criterion](SIGNED_END_COLUMN_CRITICAL.md) and the use of lift totals. The following records the risk points and independent checks. I found no outstanding gap within the indicated column ranges. These checks do not classify the two middle D constituents.

## The limiting axial branch

The axial test uses both the value and the tangent hyperplane. It need not exclude all escaping inverses of that value. At a general branch point only critical preimages can affect its local branching, by nonconicality and the logarithmic residue argument. Their normals agree because the restrictions of the relevant divisors are generically separable and the log Hessian is symmetric. Following a generic ray in the displayed local branch patch therefore gives both the prescribed values and the kernel ratios. Any extra generic critical preimage would give an arc after finite base change. In particular this does test competitors whose coordinates diverge only at the axial specialization.

For the cluster equation I get the following signs. After inversion of the divergent coordinates that go to zero, both the corresponding small target letter and its kernel letter change sign. The distinguished output does not. The distinguished coordinate is a unit by the residue of \(d\Phi\). In an escaping row \(j\), \(H_{ji}\to a\) with \(i\) the distinguished index. In a closest cluster, for two indices in that cluster the leading divided difference times the small kernel letter, divided by \(\epsilon^2/\delta\), is proportional to
\[
                \frac{b_l(b_j-b_l)}{z_l-z_j}.
\]
This is the negative of the summand in the separation lemma. The sign is simultaneous on all rows, so equality of those sums is unchanged. All off-cluster entries tend to zero on this scale except the distinguished entry, whose limit is common. One must allow that limit to be zero. If there were no pair at relative distance \(O(|\epsilon|^2)\), all the small kernel entries together would contribute \(o(1)\) and could not cancel \(a\). Normalizing by the closest pair always gives distinct finite positions in its cluster. The general letters are chosen outside all exceptional sets for subsets and sign changes.

In the inductive proof of the separation lemma, the old positions have minimum mutual separation one. A collision with the final position gives a diverging term with nonzero numerator in the last row. In the matching old row the corresponding numerator tends to zero. Multiplying their difference by the vanishing separation gives a contradiction. Otherwise the closest old pair survives on an actual smaller set with no repeated positions. This also justifies using the lemma when positions have several different divergence scales. A dense exceptional constructible set would contain an open set, so the one-letter limiting argument is sufficient for the generic conclusion.

Inside the torus the axial kernel forces all other coordinates to be signs by the divided difference before dividing by \(x_j-x_i\). Saturating the residual character's dimension in absolute value is necessary. Centrality follows from the faithful differential of the residual vector-group representation. This includes the defining \(D_2\) residual representation. There is no uncounted sign family. The simple local critical germ is unique at each surviving point.

## Irreducibility and transfer

In the interior-column calculation, summing ordinary derivative entries gives \(H(1/X_j)_j=h\mathbf1+(q-k)C\). Pairing again gives the specified Schur complement at \(h=0\), so the coefficient of \(s^2\) in its tangency test does not vanish. Squarefreeness of the top determinant and the irreducible local quadratic link every coordinate factor to the angular one. The rescaled endpoint test has a derivative in an old variable proportional to \(x_i\,dh\) at each endpoint and this remains nonzero on nearby affine slices.

For the terminal determinant, degree preservation on axis tests is essential. Otherwise a factor invisible on all slices could survive. Subtracting the rank-one part from the local matrix gives diagonal \(W-3a u_i\), confirming the coefficient \(1-jb\) after dehomogenization. Since the total degree test excludes a factor at infinity, the tangent cone is indeed irreducible. For \(r=2\) in that note's notation the two exceptional axis factors are linked by the three-coordinate restriction. At \(z=-2,x=2\), after removing \(x-2\), the possible roots are \(2,-2,-4\). The proposed separate factor would require \(4\). The negative-endpoint line used to restore the signs avoids the additional pinned factors generically. The small cases \(n=3\) use no further pinned coordinates on this slice. The two endpoint loops have the same effect on the vector sign and opposite effects on the auxiliary square root of \(\prod_j(x_j+2)\). Together they connect Spin as claimed.

The group step uses transitivity of the normal subgroup generated by nonconical meridians also on the lift. It would be insufficient merely to find a transposition at the axial branch without controlling the other nonconical divisors. The interior and terminal irreducibility arguments supply that control. For the extra B return, the sign-invariant residual-center argument only uses multiaffinity on the free coordinates and the endpoint binomial parity test. It applies through the final column. In odd D the conjugation argument must pair oriented escaping cycles, since ordinary inversion swaps the designated valuation directions. A fixed cycle would force imaginary finite limits. If any coefficient of positive order under consideration and all its first derivatives vanished there, deleting one quadratic factor gives neighboring equal coefficients on either side of a missing coefficient. For a real-rooted product with constant term one this is impossible at the indicated orders by the logarithmic derivative inequality and Rolle's theorem. The wall return then uses the separate signed transfer argument. I find no dependence on the stable rank inequality in these uses of the earlier lift proofs.

## Exact tests

Run the [independent script](tools/audit_signed_exterior.py) from this directory.

~~~sh
sage -python tools/audit_signed_exterior.py
~~~

* In sizes two through five it sets the first two positions to zero and one, respectively, and works over \(\mathbb Q\) with distinct fixed prime letters. It clears the original rational equations, adjoins an inverse of the full Vandermonde and verifies the ideal contains one. These are checks at the stated letters. The induction above supplies the general argument.
* It generates each tested representation independently by Weyl characters, including the top B and penultimate D highest-weight identifications. It computes the full Hessian at rational nonsymmetric inputs, verifies its divided differences, and then uses exact Gaussian-rational weight sums for the axial map, Hessian and third derivatives. It verifies the ordinary fold and the coefficient of the whole linearized normal, including vanishing cross terms. Finally it tests every sign assignment at the forced interior limits against the distinguished output. These checks cover every column in the theorem for ranks three through five in B and C and four through five in D.

All tests passed. The [terminal checker](tools/check_signed_end_column.py) separately covers the exceptional three-coordinate restrictions and all-rank arithmetic.
