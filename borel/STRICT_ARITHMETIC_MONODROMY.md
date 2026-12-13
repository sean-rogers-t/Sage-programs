# Arithmetic monodromy and the cubic field measured by the 27-dimensional determinant

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

## Main conclusions

Use the **original** Springer–Cayley maps and any finite list of distinct strictly dominant weights in one of E6, E7 and E8. Let \(k\) be a field of characteristic zero. First take the split simply connected group and its split maximal torus. The maps are defined over \(k\). We compare the geometric groups of the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) with the **arithmetic** Galois group on the actual generic inverse points over the function field of the target over \(k\). This means the image on the whole list, including the lifts. All statements apply on the ordered Cartan, the simultaneous Weyl quotient and the Lie algebra.

**Arithmetic classification.**

* In E8 and E7 the arithmetic group equals the geometric group.
* In E6 the same is true if there are no triple entries or if \(k\) contains the cube roots of unity.
* Otherwise in E6 adjoin **one common involution**, acting in suitable coordinates by \(a\mapsto-a\) on every triple and trivially on all other letters. It reverses the cyclic order and negates the vector of total shifts. The geometric group has index two.

Equivalently the algebraic constant field of the simultaneous normal closure is \(k\), except in the last case where it is \(k(\mu_3)\). The arithmetic group may distinguish the lift even when every packet permutation already occurs geometrically.

**A common cubic radical.** In E6 consider entries with all six shifted labels divisible by three. Write \(V_{27}=V_{\omega_1}\), the minuscule representation, and form the invariant polynomial
\[
                     \Delta_{27}(h)=\det(d\pi_{\omega_1}(h)).
\]
For such an entry compute \(j_\lambda=J_+-J_-\bmod3\) by the [27-height rule](E6_HEIGHT_RULE.md). Identify the center with \(\mu_3\) by its action on \(V_{27}\). Over \(k'=k(\mu_3)\), the sum of the rotations on the inverse triples of \(\lambda\), written multiplicatively, is exactly the character
\[
 \boxed{\displaystyle
        \sigma\longmapsto
         \left(\frac{\sigma(\sqrt[3]{\Delta_{27}(h)})}
                          {\sqrt[3]{\Delta_{27}(h)}}\right)^{j_\lambda}.}
                                                                    \tag{1}
\]
The sign convention takes the **positive** fundamental coweight as generator in the lattice calculation. Over complex numbers the ratio measures winding of the determinant modulo three. In particular two distinct such entries with nonzero total have precisely the common splitting subfield
\[
                     k'(\text{target})(\sqrt[3]{\Delta_{27}}).
\]
This is also their intersection over the original \(k\), interpreted as an extension of \(k(\text{target})\) containing the indicated constants. Over the field with the cube roots of unity this common field is cyclic of degree three. Over a field missing them it is the splitting field of the cubic with group \(S_3\). The individual normal closures can be much larger.

The two occurrences of 27 are closely related. Evaluating the 27 linear forms on the metric vector corresponding to \(\lambda+\rho\) gives precisely the integer list of the height rule. Evaluating the **same forms on the moving target and multiplying** gives the radical that accounts for all joint dependencies in that sublattice.

These are project deductions. We use standard Galois and covering theory, Chevalley restriction, the geometric theorem and, for the numerical specialization consequence only, Hilbert irreducibility. No claim is made about the full group at each rational target. See the [separate internal arithmetic audit](STRICT_ARITHMETIC_AUDIT.md).

## 1. The product has no hidden constant

Work over the ordered Cartan. Take a central-kernel entry in E6 or E7 with effective torus \(T_{\rm ad}\), of character lattice \(Q\) and cocharacter lattice \(N=\operatorname{Hom}(Q,\mathbb Z)\). Let \(p_\lambda(h)\) be the product in this torus of **all effective inverses**, a rational torus point defined over \(k(h)\). Neither the ordering nor the lifting is used in this product. It is Weyl equivariant.

At each affine prime with nonzero order vector \(n_H\in N\) the prime is the hyperplane perpendicular to \(n_H\), by the [logarithmic residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Use the fixed rational root metric. The trace factor multiplying this metric depends on the representation, but the hyperplane does not. We have \(n_{wH}=w n_H\) exactly. In particular no stabilizer of a contributing hyperplane reverses its normal. Choose one oriented primitive normal \(v_H\) on each contributing orbit and transport it by \(W\). Put \(\ell_H(h)=(v_H,h)\). Then
\[
                  p_\lambda(h)=\prod_H n_H(\ell_H(h)),             \tag{2}
\]
where \(n_H(u)\) denotes the cocharacter evaluated at the scalar \(u\).

Indeed the two sides have the same affine divisor orders and hence differ only by a constant, by the units of the affine polynomial ring. Both are Weyl equivariant, so the constant belongs to \(T_{\rm ad}^W=1\). For the last equality, every simple root occurs up to sign as \(s_i\alpha_j-\alpha_j\) for an adjacent node. Thus every fixed point is one on every simple root. This also proves that changing the scaling of all the linear forms in an orbit by a common factor has no effect. There is no unknown rational constant, even when using the trace normalization.

In the self-dual case inversion gives \(p_\lambda(-h)=p_\lambda(h)^{-1}\). Since negation preserves every contributing hyperplane, all the orders are zero and (2) gives the identity. This settles in particular every central E7 product. Choosing one lift of each effective inverse and multiplying gives a lift of this identity. Its Galois displacement is the total central translation. The two central points in E7 are rational, so this displacement vanishes arithmetically.

## 2. E6, including arbitrary lists outside the sublattice

Write \(M_H^\lambda=\langle3\omega_1,n_H\rangle\). This is integral, and detects the entire order class in \(N/\operatorname{Hom}(P,\mathbb Z)\) modulo three. Indeed \(3\omega_1\in Q\) and it pairs to four with \(\omega_1^\vee\). Choose origins on the actual triples over the geometric generic point, viewed as lifts in the simply connected torus. Let \(z_\lambda\) be the value of \(\omega_1\) on their product. Cubing gives exactly
\[
               z_\lambda^3=\prod_H \ell_H(h)^{M_H^\lambda}.
\]
For elements fixing \(\mu_3\), the quotient \(\sigma(z_\lambda)/z_\lambda\) is the total shift in the chosen multiplicative convention.

Choose common orientations for all entries. Modulo three the powers are constant on each Weyl orbit, since \(W\) acts trivially on the central quotient. The exact joint radical recipe is therefore to take one invariant
\[
                      D_{\mathcal O}=\prod_{H\in\mathcal O}\ell_H
\]
per contributing orbit and exponent \(M_H^\lambda\bmod3\). These distinct products are independent modulo cubes over algebraically closed constants, already by their disjoint sets of simple zeros in the Cartan. The radical recipe is valid on the quotient and Lie bases as well, as justified below. In particular every linear relation over \(\mathbb F_3\) on geometric totals holds **arithmetically over \(k'\)**, because the corresponding product on the right is an actual rational cube. Since arithmetic permutations there commute with the central action, they belong to the same wreath products as in the geometric problem. The geometric group already realizes the full subgroup under exactly these total constraints, with independent symmetric permutations also for the faithful entries. This proves equality over \(k'\).

If \(\mu_3\) is not in \(k\) and at least one triple occurs, the arithmetic action detects inversion on the roots of unity via conjugation of translations. Every element inducing this inversion acts affinely with multiplier minus one on all triples and permutes their packets. Its vector of affine shift sums may be changed to zero by rechoosing origins. Indeed altering the sum of origins by \(d\) changes that entry of the vector by \(-2d\), invertible modulo three. Do this for one such element. The geometric group is unchanged in description. Multiply the element by geometric permutations to strip all its packet actions and shifts, and its actions in the faithful factors. This leaves exactly the simultaneous inversion and proves the arithmetic claim.

For the sublattice, the [one-orbit reduction](STRETCH_UNIFORM_CONGRUENCE.md) says only the orbit perpendicular to \(\omega_1^\vee\) can have nonzero reduced powers. Choose that coweight as positive normal. Here the order is
\[
        n_H=\big(E_\lambda(\omega_1^\vee)
             -E_\lambda(-\omega_1^\vee)\big)\omega_1^\vee .
\]
The difference is \(J_+-J_-\bmod3\) by the [parity calculation](E6_PARITY_CHAMBERS.md), and the additional factor four is one modulo three. The 27 minuscule weights are distinct, have equal length, and none is the negative of another in this orbit. Thus the 27 hyperplanes occur once and their oriented product is precisely \(\Delta_{27}\). This proves (1) on the ordered base.


## 3. The faithful E7 pair and an orientation at infinity

In E7 the remaining case is a faithful weight. The involution \(j(t)=z/t\), with \(z\) the nonidentity central point, is rational. Arithmetic permutations must commute with it, so the only possible enlargement on this factor is by the parity of the total flips. This character vanishes geometrically by the strict theorem. Thus it would have to come from a constant quadratic extension, by the exact sequence for a geometrically connected base over its constant field. Equivalently, over rational coordinates a square class which becomes trivial after extending constants has even order at every affine prime and is represented by a constant.

Introduce independent variables \(b_i\) and embed the ordered target field into \(k(b)((s))\) by \(h=b/s\). Every inverse has a **nonzero** vector of orders in the algebraic closure with its unique extension of the complete discrete valuation. Otherwise all torus characters would be units and the Laurent gradient would be integral although the target has a pole. The two mates have opposite vectors. Choose one in each pair by requiring its first nonzero coordinate to be positive in a fixed lattice basis. Every local Galois permutation preserves this choice, so has zero total. A constant square class trivial in \(k(b)((s))\) is already trivial over \(k\), by reduction at \(s=0\) and relative algebraic closure in a purely transcendental extension. This proves the assertion. The same argument applies whenever a rational involution negates all nonzero order vectors, some generic target pole forces them nonzero, and its global parity character is already known to vanish geometrically.

For E8 there is no enlargement because the geometric group already contains the entire product of symmetric groups. This same reasoning closes the E7 list comparison since each factor has just been bounded by its geometric group and all those geometric actions occur independently.

## 4. Other bases and forms

Pass first from the simultaneous quotient to its ordered base change. Over the regular semisimple open, identifying the quotiented inverse with an ordered one after choosing a marking gives the same finite set with the pulled-back action. Indeed the marking has trivial Weyl stabilizer. The image of the ordered arithmetic fundamental group inside the unmarked permutation group contains the entire **unmarked geometric image**, by the strict theorem. It also realizes every constant action since the ordered open is geometrically integral. Thus the two arithmetic images coincide, by taking the quotient by the geometric subgroup. For the E6 Kummer identity over \(k'\), the invariant products descend to the quotient. A discrepancy between the two characters on the quotient would become trivial on the ordered base and hence factor through \(W\). This is impossible since \(W\) is generated by involutions. Here the total on central triples is well defined over the quotient because Weyl transport commutes with central translations.

Over the regular semisimple Lie algebra the inverse problem is the pullback of the unmarked one. This follows from equivariance and centralization, or by choosing a diagonalization and descending the finite inverse set. A torus element acts trivially on the inverse set after diagonalization. The generic conjugacy orbit is geometrically integral. Its function field is therefore regular over the quotient field and does not reduce the arithmetic group. Formula (1) pulls back as well. The usual invariance of geometric finite-cover groups under algebraically closed extension in characteristic zero also follows here by base changing the geometrically integral components of the finite splitting cover from algebraic numbers. The split maps are defined over the rationals.

The conclusion for the **Lie algebra target** carries over to any inner form, taking the map obtained by descent of the absolutely defined trace projection. Indeed the trace-normalized map is equivariant for inner automorphisms. Twisting gives the same adjoint quotient, and the identification with the pulled-back finite set just used is invariant under simultaneous inner conjugation of the target and all inverses. The generic fiber of the quotient is still geometrically integral. These statements make sense even if a chosen absolutely irreducible module has an obstruction to being realized over \(k\). Its normalized morphism descends. The determinant polynomial of the 27 descends by the same invariance.

For an outer E6 form, suppose every label in the list is fixed by opposition, so the maps also descend under the diagram involution. All entries then have triples and zero geometric totals. On the Lie base replace the cyclotomic action in the arithmetic classification by the action on the actual geometric center, which is cyclotomic multiplied by the diagram sign. To justify this, multiply one chosen inverse in each triple. Over the geometric generic regular semisimple locus they all lie in the same torus, hence commute. The product lies in the center by the product identity in Section 1, invariant under diagonalization. Galois fixing the center has zero total. The geometric actions are independent with exactly this constraint, and when the action on the center is nontrivial the same change of origins works. This observation concerns stable labels. Lists permuted by descent need a separate formulation.

## 5. Common subfields and specialization

Over \(k'\) the joint group on any two entries with \(j\ne0\) in (1) is precisely the fiber product of their groups over the same cyclic quotient of order three, with the power convention in (1). This follows because the geometric theorem allows every action satisfying the common total relation, and arithmetic adds nothing over \(k'\). The intersection of the two normal closures is consequently exactly the cyclic field in (1), by the degree formula for a compositum of finite Galois extensions. If \(k\) lacks the cube roots of unity both normal closures already contain \(k'\) on constants, proving the assertion over \(k\) too. Even though the **splitting fields** intersect in this way, the fields of one chosen inverse in each are linearly disjoint. Indeed the sum-zero rotations alone can prescribe the displacement at one chosen packet of each factor by compensating at another one, and packet permutations are independent. Equivalently the product of the two inverse sets is transitive.

Shrink the target to a common open where all covers and radical equations in use are finite étale, removing the zeros of the determinant when used. Equality of the finite characters over the generic point implies equality there, by normality or surjectivity from the generic Galois group to the étale fundamental group. Thus at **any rational point of this open**, after passing to \(k'\), (1) computes the total character of the specialized Galois action. For an entry with \(j_\lambda\ne0\) this total vanishes exactly when the evaluated determinant is a cube in \(k'\). For a value in \(k\) cubeness is unchanged by the at most quadratic extension, by taking norms. This supplies an obstruction or a quotient at a particular target. The rest of a specialized permutation group can drop.

When \(k\) is a number field there is a dense Hilbert set of targets realizing the **entire generic arithmetic permutation group simultaneously**. Apply Hilbert irreducibility to the connected simultaneous splitting cover over the indicated open, allowing its constant field. Outside a thin set its specialization stays transitive in the regular permutation action, which forces the full group. The Lie and ordered targets are affine spaces, and the split Weyl quotient is rational by the polynomial invariant theorem. See [Serre, *Topics in Galois Theory*, Chapter 3](https://indico.math.cnrs.fr/event/11410/attachments/4760/7351/SerreTopicsGaloisTheory.pdf). This standard consequence supplies no explicit small numerical specialization. It does not assert regular realization over \(k\) when \(k'\ne k\).

For example over the split rationals with labels \((50,2,5,2,2,2)\) and their distinct dual, the two large normal closures meet precisely in the splitting field of \(Z^3-\Delta_{27}\). Their effective splitting fields are independent. The powers in (1) are opposite. The common quadratic action on their triple orientations is also forced, regardless of target continuation over the complex numbers.


For these entries there is a stronger [prescribed cubic theorem](PRESCRIBED_CUBIC_SPECIALIZATION.md). Over any number field one may select the common cubic splitting field in advance, while retaining all other permutations compatible with it and independently realizing the full Weyl group on the centralizer.
