# Checking arithmetic monodromy in strict E6, E7 and E8

This review takes the [strict geometric theorem](STRICT_EXCEPTIONAL_MONODROMY.md) as input, including its simultaneous assertions, the hyperplane norm formula and equality over the three bases. Here is a separate derivation of the arithmetic comparison for **split groups over the rationals**. All statements concern generic function fields. The proof uses rational trace normalization. It does not control specializations to individual rational targets or assume that every geometric automorphism of a nonsplit form is rational.

## 1. What geometric equality leaves open

Work first with the ordered variable \(h\) on the split Cartan. Choose rational lattice coordinates. For the splitting field of a common finite list of inverse problems, arithmetic modulo geometric is its constant-field Galois group. This is the function-field exact sequence, or follows by restriction to the subgroup fixing algebraic constants. The ordered base field is purely transcendental. All actions below are on actual points, assuming repeated inputs identified as in the geometric theorem.

In E8 the geometric group is already the whole product of symmetric groups. In E6 the faithful entries likewise have the full symmetric action independently. This leaves checking

* a possible constant quadratic parity in each E7 coordinate, and
* rotation sums over the cyclotomic field and the effect of inverting cube roots in E6.

This reduction uses full **joint** geometric equality. Separate individual arithmetic comparisons alone would not establish the result.

## 2. Central products and their constants

For a root-lattice weight in these two types, let \(P(h)\) be the product of one copy of every effective inverse in the adjoint torus. It is rational over the base by the norm construction. Each nonzero divisor order occurs on a rational linear hyperplane through zero. Indeed it requires a nonzero torus order vector at some place over that divisor. The residue of the exact trace differential
\(d\Phi=\langle D\Phi,d\log t\rangle\)
shows that this vector annihilates the generic target there, in rational trace coordinates. Taking the integral cocharacter orders \(b_H\) of \(P\) itself, factoriality gives
\[
               P(h)=c\prod_H b_H(\ell_H(h)),
\]
where \(\ell_H\) is a primitive integral linear equation in Weyl lattice coordinates. Normalize once per hyperplane over all inputs. The constant \(c\) is a rational point of the adjoint torus. Changing primitive signs only modifies it by two-torsion.

By Weyl equivariance the orders transform as cocharacters and the forms are permuted up to signs. Primitivity suffices here since the Weyl matrices are integral unimodular. Thus \(c^2\) is Weyl fixed. In both E6 and E7 the Weyl-fixed subgroup of the **adjoint** torus is trivial, as follows directly. Fixity by reflection in \(\alpha_i\) forces \(\alpha_i^\vee(\alpha_i(t))=1\). That simple coroot is primitive in the coweight lattice, since some neighboring Cartan entry equals \(-1\). Therefore every simple root equals one on the point. This last step needs checking for applications to other root systems.

For self-dual inputs \(P(-h)=P(h)^{-1}\), so each integral \(b_H\) vanishes, since \(-H=H\). Now \(P=c\) itself is Weyl fixed, hence one. In particular in E7 for central translation pairs the product of one chosen origin in each pair is already central and rational. Applying an arithmetic automorphism to this product computes its change as the total flip. Thus every total flip is zero.

## 3. Independent constant test for the E7 twisted pairs

For a faithful E7 input the involution \(j(t)=z/t\) is rational and pairs the whole generic fiber. In the permutation action the total flip is exactly the sign on **all individual points**, since exchanging two pairs as blocks costs two transpositions. The geometric theorem says that sign is trivial geometrically. Hence the corresponding quadratic character comes from rational constants. This does leave a genuine possible arithmetic obstruction at this stage.

Embed the ordered field by \(h=b/s\) in \(L=\mathbb Q(b)((s))\), with \(b\) independent variables. Use the unique extension of its complete discrete valuation to an algebraic closure. For each inverse \(t\) its order vector in the character lattice dual is nonzero. Otherwise every Laurent character in the defining gradient would be a unit and the target would have no pole. Moreover \(j(t)\) has the opposite vector. Using one fixed lattice basis, orient every pair by the first nonzero component being positive. The absolute Galois group of \(L\) preserves all valuations and each named split character. It therefore preserves these orientations and the sign character vanishes after restriction.

A rational constant nonsquare stays nonsquare in \(L\). Reduction of a putative square root, necessarily a valuation unit, would give a square root in the purely transcendental residue field. Hence the constant character was trivial already over the ordered rational field. This argument allows ramification at the pole and does not assume that any particular inverse is locally rational. It does require an involution reversing orders, so would not work in place of the preceding central-translation argument.

All E7 coordinates are now bounded above by the geometric groups, which already occur independently.

## 4. E6 joint totals and the extra involution

The center acting on actual triples is the split diagonalizable group \(\mu_3\). After adjoining a primitive cube root, all arithmetic elements commute with its action. Choose one common central generator and use additive labels modulo three. For each relation \(e=(e_i)\) annihilating the joint geometric rotation space, choose integer representatives. By the hyperplane computation of that space, every combined cocharacter \(\sum_i e_i b_{i,H}\) lifts to the simply connected torus.

The combined product \(\prod_i P_i^{e_i}\) then has a rational lift. Indeed all its monomial factors lift by these cocharacters. Each \(c_i^2=1\) also lifts rationally, since the degree-three isogeny induces an isomorphism on two-torsion. Equivalently this is an integral lattice isomorphism modulo two. No rational cube-root assumption about arbitrary constants is justified or necessary.

Multiply the chosen origins of all triples of each input upstairs and then take the same combination \(e\). The resulting point differs from that rational lift by an element of \(\mu_3\). It is fixed by every arithmetic automorphism fixing the cube roots. Its change computes exactly \(e\) applied to the vector of rotation sums. Every relation therefore persists. Since the geometric group already imposes only these relations, arithmetic over \(\mathbb Q(\mu_3)\) is exactly geometric. This also avoids any need to select compatible rational lifts for different relations.

Over \(\mathbb Q\) every automorphism acts on every triple with the **same** linear multiplier, its cyclotomic action. If there is at least one triple input, the nontrivial multiplier really occurs. One may use complex conjugation, fixing the real indeterminate coordinates in an embedding with algebraically independent real values. On each fixed triple it has a unique fixed point since it acts by \(k\mapsto -k+a\). Use that point as origin. On any two triples exchanged, transport an arbitrary origin by conjugation. These choices make all conjugation shifts zero individually. Its induced packet permutations and faithful-coordinate permutations can then be removed by a geometric element with no shifts, by joint independence. The residual arithmetic action is simultaneous inversion. The linear space of allowed total vectors is stable under its common negation. This describes the full group because the remaining automorphisms fix the cube roots.

The constant extension in the splitting field on actual points is therefore exactly \(\mathbb Q(\mu_3)\) when a triple is present and trivial otherwise. One can see containment of the cube roots directly by taking the ratio of lifts in any one triple and evaluating a nontrivial central character.

## 5. Transfer and limits

Over the regular semisimple open, identifying a Cartan representative identifies the inverse sets after passing from the unmarked base to the ordered base. The ordered arithmetic image is a subgroup of the unmarked one. It contains the whole geometric unmarked image by the geometric equality hypothesis. It also sees every action on algebraic constants, since the ordered field is regular over \(\mathbb Q\). Formally any unmarked arithmetic automorphism can be matched on \(\overline{\mathbb Q}\) by an ordered one. Their quotient acts geometrically, proving equality. This deals in particular with any possible Weyl change of origins.

For the group map over the full Lie algebra the same unmarked inverse problem pulls back over regular semisimple targets, since each inverse centralizes its image. The generic adjoint orbit is geometrically integral. This is a regular field extension of the unmarked field, so it preserves the arithmetic splitting group as well.

I find no additional arithmetic relation or missing constant extension under these hypotheses. On effective points only, central translates are identified, so the E6 extra involution is invisible there. Descent to forms with diagram Galois action requires specifying the rationality of the representations and the resulting Galois action on the deck groups.

