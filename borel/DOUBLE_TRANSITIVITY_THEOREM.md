# Double transitivity without separating all the folds

## Theorem

Let \(\lambda\) be **any strictly dominant integral weight** of a complex simple simply connected group of rank \(r\ge3\). Use the trace-projection [Springer–Cayley map](https://arxiv.org/abs/math/0109066), restricted to the torus by the [explicit formula](https://arxiv.org/abs/1701.01538). Drop the fixed invertible normalization and write \(F=D\Phi\), the log gradient of the actual irreducible character. Use the effective torus \(T\), with character lattice \(M=Q+\mathbb Z\lambda\). Identify any deck mates in its generic inverse. The [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md) says this means division by \(j(t)=z/t\) precisely for self-dual \(\lambda\) of order two modulo \(Q\), and no division otherwise. Denote the resulting set by \(\Omega\).

Assume that all the interior ramification above nonconical divisors comes from **one irreducible critical divisor**, generically reduced. Contracted critical components and arbitrary conical inertia are allowed. Then the geometric permutation group on \(\Omega\) is **doubly transitive**, over the ordered Cartan, the simultaneous quotient and the Lie algebra.

In particular this proves double transitivity for **all strictly dominant weights in A, D and E**, by the [simply laced determinant theorem](ADE_REGULAR_DETERMINANT.md). It also applies in any of the other types where that determinant hypothesis has been checked. It gives primitivity on the indicated quotient. It does **not** identify a transposition in the monodromy group. Generic folds might still share their image. The proof gives the transposition in the group preserving all orbits on ordered pairs. Conflating these two groups would be a serious gap.

These are project deductions. The main ingredients are the [suborbit log-form theorem](BLOCK_LOG_TRACE_THEOREM.md), the [local section at zero](CONICAL_INERTIA_THEOREM.md), the vertex in root coordinates and a comparison at a general scaled target. We include the comparison in detail because it allows much worse face singularities than the direct fold-separation argument.

## 1. What it suffices to extract

Call an orbit of the marked group on \(\Omega^2\) an orbital. Its incidence matrix is \(A\). We work with
\[
       k=r\quad\text{unless paired and }r\text{ is odd},\qquad
       k=r-1\quad\text{in that exception}.
\]
Thus all invariant log \(k\)-forms of the torus descend through any pairing, since inversion acts by \((-1)^k\). For any such form \(\eta\), pull it back by every local inverse and regard the list as a column indexed by \(\Omega\). **Every orbital matrix acts on this column by a constant scalar.**

Here is why the cited suborbit theorem applies. Lift the relation to individual effective inverses. It is a disjoint union of orbitals there. The sum of the forms over the mates of a marked inverse for any such relation is rational on its torus. At torus primes, all target coordinates are finite. If a mate escapes, at most \(r-3\) independent angular residues survive by singularity of a reduced proper face. Thus any log wedge of degree \(r-1\) or \(r\) has zero logarithmic residue there. This also holds at interior limits. The rational sum is regular in the torus and has at most logarithmic growth on the coordinate compactification, hence is an invariant form. As a matrix on invariant forms the operation is scalar. Indeed symmetry of the inverse Hessians forces it to commute with all the corresponding exterior powers of the Hessians, in a trace-orthonormal frame, by first testing at the identity. The full linear generation lemma of the suborbit theorem applies since regular weights are outside the disconnected vector examples. For the top degree this last scalar assertion is automatic. Divide by the number of members of a deck orbit to recover the assertion on \(\Omega\).

Pullback to a generically dominant parametrized target, taking any fixed differential coefficient or a log residue, and continuing that coefficient in the residue field all preserve these scalar identities. Our aim is to obtain in this manner a **nonzero multiple of \(e_P-e_Q\)** for two distinct letters in \(\Omega\) exchanged at a genuine ordinary fold. Then every orbital matrix has this vector as an eigenvector. Its transpose is also an orbital matrix, so the orthogonal projector onto the difference commutes with each orbital matrix. The transposition \(P\leftrightarrow Q\) therefore preserves all orbitals.

## 2. A scaled target with a recognizable pair

Fix simple roots \(\alpha_i\). Write
\[
 \lambda=\sum_i a_i\alpha_i,\quad H=\sum_i a_i,\quad
 q=[M:Q],\quad A_i=q a_i,\quad L=\sum_i A_i .
\]
All \(a_i>0\) and \(H>1\). Near the highest vertex use \(x_i=t^{-\alpha_i}\). The normalized character begins \(1+\sum_i x_i\), since the weight is strictly dominant. Choose \(b=(b_i)\) general modulo simultaneous addition, in a fixed complement to constants. Put \(u=-\sum a_i b_i\alpha_i\). Allow a variable \(c\) controlling its magnitude. Use
\[
                 h=\epsilon^{-H}(\lambda+\epsilon c u).
 \tag{1}
\]
One may use independent \(u\) and \(c\) with a redundant parameter. For orders and log residues a finite power change clears the denominator of \(H\). Varying \(\epsilon\) and the complementary vector \(cu\) dominates the target.

Consider first inverse sheets with \(\operatorname{ord}_\epsilon x_i=1\) for all \(i\). Set \(x_i=\epsilon X_i\) to leading order. The radial coordinate of (1) fixes the leading coefficient of \(t^\lambda\) to one. This imposes the single relation \(\prod X_i^{A_i}=1\). Conversely this specifies the actual effective lift at leading order, since \(M\) is obtained by adjoining \(\lambda\) to \(Q\) with exactly this power relation. The transverse projection of the next gradient term gives
\[
             X_i=a_i(z+c b_i),\qquad
             \prod_i a_i^{A_i}(z+c b_i)^{A_i}=1 .
 \tag{2}
\]
The free scalar \(z\) records the component along \(\lambda\) lost in projection. All simple roots persist uniquely. Indeed in the variables \(X_i\), use the actual analytic radial unit to solve for the lifted coefficient and impose its \(q\)-th power. Divide the complementary equations by \(\epsilon\). At zero the latter are independent linear equations as above, leaving exactly (2). This gives ordinary implicit lifting, with a finite local power choice if necessary.

For \(z=c w\), the nonzero critical levels of \(P(w)=\prod_i(w+b_i)^{A_i}\) come from
\[
                      \sum_i A_i/(w+b_i)=0 .
\]
There are \(r-1\) simple solutions for general parameters, as seen by interlacing for distinct real entries. Their nonzero critical values are pairwise distinct even up to sign. An identical ratio would imply equality of log derivatives with respect to each \(b_i\), namely \(A_i/(w+b_i)\), forcing equality of the roots. This argument is independent of the chosen complement since simultaneous addition translates the variable. Thus a small loop about a suitable **nonzero finite** \(c_*\) exchanges just two roots of (2), simply. Indeed varying \(c^L\) through the required reciprocal critical level is transverse there. At an opposite vertex, possible only under self-duality, inversion negates the target, giving right side \((-1)^q\) after the same alignment. For \(q\) odd no collision occurs there at \(c_*\). For \(q\) even these are exactly the already identified mates.

This simple collision persists as an ordinary fold for the actual family at small nonzero \(\epsilon\), by the same implicit elimination with a simple double root, nonzero second derivative and transverse \(c\)-derivative. Varying the general transverse direction gives a dense piece of a branch hypersurface. Indeed the leading angular displacement is order one in \(\epsilon\) with projective direction \([u]\) free, while the radial magnitude varies with \(\epsilon\). This branch is nonconical. Its directions fill a dense set, by varying both \([u]\) and the small displacement magnitude. The derivative in that magnitude is nonzero at zero.

## 3. Why every other sheet is invisible to the residue difference

Pull the form lists back to (1), take the logarithmic residue along \(\epsilon=0\) and vary the remaining parameters. For a list of torus coordinates \(s_i=\epsilon^{v_i}U_i(1+\cdots)\) the residue uses only the orders and the log differentials of the nonzero leading coefficients \(U_i\). This holds in a common Puiseux field with algebraic coefficient functions of \(b,c\). Using \(d\epsilon/\epsilon\) as the transverse log form gives the same rational normalization on every sheet. We compare the residue column before and after continuation around \(c_*\) **in this coefficient field**.

Move an arbitrary inverse into a closed Weyl chamber for its valuation. Use its own simple-root coordinates \(x_i\), and put \(w_i=\operatorname{ord}_\epsilon x_i\ge0\). Its largest monomial pole is \(h_0=\sum a_i w_i\ge H\).

**Strict inequality.** The leading face gradient vanishes. The exposed height is positive so the face value vanishes as well. In a lattice basis adapted to the valuation the angular leading coefficients belong to the singular locus of a reduced face. They have transcendence degree at most \(r-3\). Every residue being tested is therefore zero, since it requires at least \(r-2\) independent angular log differentials. This argument does not assume isolated singularities or bounded ramification.

**Equality, with some \(w_i>1\).** We show that all the leading coefficients are powers of \(c\) times elements algebraic over the direction parameters, including any redundant scale chosen in \(b\). Consequently this residue is unchanged around every finite nonzero value of \(c\). Work in the fixed target chart of (1), without changing what is meant by \(\lambda\) on the right there. Express the inverse equations using the competing chamber. Remove that chamber's vertex monomial. Its remaining gradient vector \(G\) is polynomial in the \(x_j\) and has nonzero reduction parallel to the original \(\lambda\), since \(h_0=H\).

Set \(x_i=0\) in \(G\) and projectivize. The resulting rational map \(\psi\) uses just the other \(r-1\) root variables \(y\). Evaluating on our arc gives, in the affine projective chart centered at \([\lambda]\),
\[
                      \psi(y)=\epsilon c u+o(\epsilon).
 \tag{3}
\]
This is because the discarded terms have order greater than one, and the chart denominator is a unit. The direction \(u\) is general, so \(\psi\) is dominant. Otherwise the first nonzero homogeneous Taylor term of a polynomial equation on its image would vanish on every direction. By dimension it is generically finite.

We spell out the role of genericity in (3). Blow up the chart origin and normalize this blowup in the finite function field of the \(y\)-torus. Over the generic exceptional divisor there are finitely many discrete valuation rings. The arc determines one of them. Indeed (3) centers on the generic exceptional divisor, so its valuation restricts to that divisor valuation on the chart field. Evaluation on \(y\) embeds the finite extension, since the image coordinates are algebraically independent (divide a proposed polynomial relation by its least order as above). Choose a nonzero first component \(\tau\) of the chart as exceptional parameter, with initial \(\epsilon c u_1\). If a coordinate \(y_j\) has relative order \(l/e\), then \(y_j^e/\tau^l\) is a unit whose residue is algebraic over the projective direction field \(\mathbb C([u])\). Therefore its own leading coefficient, meaning that of \(y_j\), is \(c^{l/e}\) times an element algebraic over the \(u\)-field. This includes order zero. No control of the higher terms of (3) is needed.

Finally the leading radial coefficient of the removed vertex monomial is fixed by the leading nonzero vector \(G\), which uses just the order-zero variables. Its \(q\)-th power relation with the root variables recovers the missing coefficient at index \(i\) up to finitely many constant roots. Here \(a_i>0\) is crucial. This proves the stated invariance in the equality case with a fast coordinate.

**Remaining equality case.** All \(w_i\le1\), so all equal one. The limiting gradient direction must be the actual vertex direction. Equal Weyl lengths leave only the two possibilities in Section 2. Thus the only residue entries which can change on our loop are precisely the two selected there, after identifying any mates.

## 4. The two entries actually differ

For the selected sheets the leading data are \(X_i\) of (2). On the product level \(\prod X_i^{A_i}=1\) the map to the complementary vector \(cu\) is the linear projection implicit in (2). At the double root it is a simple fold of smooth \((r-1)\)-folds. The log differentials of the \(X_i\) span its source cotangent space with the single relation of coefficients \(A_i\). Residues from log \(k\)-forms in \(x\) span all invariant \((k-1)\)-forms there. Indeed taking the residue contracts with the all-ones order vector, transverse to that product level since \(L>0\). Root coordinates suffice as they give a basis over \(\mathbb C\) of invariant forms on the effective torus.

In local fold coordinates \((s,t_2,\ldots,t_{r-1})\mapsto(s^2,t_2,\ldots,t_{r-1})\), choose one of these forms with a nonzero coefficient involving \(ds\) at the fold. This is possible since \(1\le k-1\le r-1\). Its two inverse pullbacks have opposite nonzero singular leading terms by \(ds=d(s^2)/(2s)\). The parameter map \((c,[u])\mapsto cu\), with a local choice of direction representatives, is étale here. Thus at least one coefficient differs. Subtract the continued residue list from the original. The orbital scalar identities survive, and the result is supported precisely on the pair with opposite coefficients. This proves the required eigenvector assertion.

For precision about the labels, one can realize the lists in a common splitting field over the scaled parameters and choose an extension of the \(\epsilon\)-valuation. The residue computation only continues algebraic coefficient functions. It does **not** require an actual branch meridian to fix other sheets. To identify the two labels with a genuine folded pair, restrict to a small disk about a generic simple collision of (2). In the scaled source variables both corresponding inverses are in the local degree-two neighborhood given by analytic implicit elimination and Weierstrass preparation. They persist together over that disk for small \(\epsilon\), with a simple branch moving holomorphically. Choose the starting \(c\) regular, close to the limiting collision, so these are exactly the two simple implicit lifts at the starting parameter. The algebraic labels can be identified there by the Puiseux embedding. Equivalently over a general complex parameter patch off the discriminants, normalize along the smooth generic \(\epsilon\)-divisor and take a common local root of \(\epsilon\). The finitely many expansions then converge, with the same two implicit lifts. Travel to the actual fold avoiding any other omitted values on the punctured path. The local two-sheet neighborhood is preserved and the resulting meridian exchanges these two labels. Additional simultaneous folds outside that neighborhood are allowed. The starting direction can be varied, so the actual value can be taken general on its branch.

## 5. From this pair to all pairs

On \(\Omega\) join two letters when their transposition preserves all orbitals. The resulting graph is invariant under monodromy. We have just found one edge exchanged by a generic branch meridian. Every exchanged pair of that meridian is conjugate to this one. Indeed the generic ramification index is two, by reducedness of the critical divisor, and all generic ramified inverses are geometric points of that one irreducible divisor. After deleting smaller sets, paths in its connected smooth open transport the two local sides as an unordered pair between any two such points, by taking nearby base paths in the punctured normal bundle. Equivalently use transitivity on the geometric residue embeddings of a single prime. The finite neighborhood needed here exists away from the conical escape walls. The possible pairing has only isolated fixed points and acts freely here. Thus the exchanged pairs project to genuine pairs on \(\Omega\): an identification of the two local sheets by a deck involution would fix the limiting point.

All exchanges of this meridian are therefore within graph components. The same is true for its conjugates. By the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) these generate a transitive group on \(\Omega\), since there is an étale local section at zero and this is the sole nonconical branch. The graph must be connected. Its edge transpositions generate the full symmetric group, which therefore **preserves the orbitals**. There are exactly the diagonal and the off-diagonal. This proves double transitivity. Enlarging the group by forgetting the marking preserves double transitivity.

## What was gained

The one-pair eigenvector and the resulting transposition preserving all orbitals require only the regular vertices and the reduced faces. The final propagation uses the irreducible ramification hypothesis. For example this permits the contracted string factors of stretched characters. Directly trying to isolate a transposition of actual sheets using only the scaled limit would fail. Other sheets with high monomial poles can ramify invisibly in that limit. The log residues deliberately discard them, which is why the conclusion concerns ordered pairs. Further control is required to conclude symmetric monodromy or classify every lift.
