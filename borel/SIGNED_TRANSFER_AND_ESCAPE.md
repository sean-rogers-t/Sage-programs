# Central totals, Weyl return and the amount of escape

**Later results.** Use the [all-weight totals](UNIFORM_MONODROMY_TRANSFER.md) and the [negative B example](B_TENSOR_NEGATIVE_RETURN.md) for questions left open here.

This note completes the group prescription in the [stable signed Schur theorem](SIGNED_STABLE_SCHUR_MONODROMY.md). It gives exact, terminating algebraic tests for arbitrary partitions in that theorem's range. The [signed hook calculation](SIGNED_STABLE_DEGREE_LIFTS.md) additionally gives closed answers there without large norm computations. The tests here can still be expensive for large diagrams. These are project deductions from the stated inputs, with no priority claim.

## The tests

Let \(F=D\chi\) be the logarithmic gradient on the vector torus \(t=(t_1,\ldots,t_n)\). Coordinates in the target are denoted \(h_i\). Put \(K=\mathbb C(h_1,\ldots,h_n)\), and let \(L\) be the finite function field extension defined by the generic **vector** inverse. For an integral exponent vector \(a\), form the polynomial norm
\[
 \mathcal P_a(u,h)=\operatorname{Norm}_{L/K}(u+t^a)\in K[u].
\]
Keep \(u\) indeterminate. Let \(D_a(h)\) be the monic-up-to-scaling **least common denominator** of all coefficients in the factorial affine target ring. Equivalently use the reduced denominator over \(\mathbb C(u)\). Specializing \(u\) first can lose factors. In practice one may compute over the rational ground field of the weights and independent target variables. A monic polynomial denominator is square up to scalar over \(\mathbb C\) if and only if all irreducible factors over \(\mathbb Q\) have even exponent, by separability or descent of the normalized square root.

Use \(A_j(C)=\ker(C^j\xrightarrow{\sum}C)\). Write \(m\) for the effective degree, \(p=m/2\) in the paired cases, and \(C\) for the translation kernel as in the stable theorem. The geometric groups are as follows.

* **B.** The effective group is \(S_m\). On Spin the ordered group is \(A_m(C_2)\rtimes S_m\). On the simultaneous Weyl quotient this remains true exactly if \(\operatorname{ord}_{h_1=0}D_{e_1}\) is even. If odd, take the full \(C_2^m\rtimes S_m\). Equivalently test whether \(\mathcal P_{e_1}(0,h)\) is \(+1\) or \(-1\), respectively. For irreducible hooks the first alternative always holds. We give no example of the second within the irreducible stable tensor range. It really can occur on generalizing the character, as in the [spin-square example](B_SPIN_SQUARE_MONODROMY.md).
* **C or D, even tensor size.** On both bases the effective group is \(S_m\), with \(A_m(C)\rtimes S_m\) on the simply connected lift.
* **C or D, odd tensor size.** On both bases the effective group is \(A_p(C_2)\rtimes S_p\) on inversion pairs for \(J(t)=-1/t\). In C this gives the full answer. In D put
\[
 U^2=\prod_i t_i,\qquad
 \kappa(U)=-U,\qquad
 \tau(t,U)=(J(t),\alpha/U),\quad\alpha^2=(-1)^n.
\]
Here \(\kappa\) fixes the vector torus. These commuting operations generate \(D_0=C_2^2\). The Spin answer, again on both bases, is
\[
 \{(d_i)\in D_0^p:\sum_i d_i\in B_0\}\rtimes S_p,\qquad
 B_0=\begin{cases}
 0,&D_{\mathbf1}\text{ is square up to scalar},\\
 \langle\kappa\rangle,&\text{otherwise}.
 \end{cases}
\]
Both alternatives occur already for irreducible hooks. Notice that this is a norm of \(u+\prod_i t_i\), whose denominator can detect what the constant product of all lifts forgets.

On the Lie algebra use the simultaneous quotient answers. Over a regular semisimple target all inverses belong to its torus by equivariance. Conjugating the ordered inverse family and descending therefore gives pullback from the simultaneous quotient. The generic conjugacy orbit is geometrically integral, preserving the splitting group.

No equations for individual branch components are needed to run the tests. For example present \(L\) by the \(n\) quadratic-times-square equations in the [stable note](SIGNED_STABLE_SCHUR_MONODROMY.md), recover \(t_i\) by its indicated formula and take the characteristic polynomial of multiplication by \(-t^a\). This includes all vector inverses for the original character with its fixed coefficients. The [Euler degree formula](SIGNED_STABLE_DEGREE_LIFTS.md) is an alternative for the dimension. It applies using the largest hook length \(d\) in place of \(k\) in the moment reduction, since no higher moments occur. For nonhooks include the Euler number of the actual moment-level base \(\mathcal B\), which may require \(d\) variables. For instance, if \(f\) is linear in the last moment with nonconstant leading coefficient, split off its zero set before projecting.

## Denominator as an absolute valuation count

The following calculation works for any dominant logarithmic gradient of an inversion-invariant Laurent polynomial. Use the finite normalization of the affine target in the torus function field. By the [residue theorem for Laurent gradients](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md), every prime divisor with nonzero torus valuation vector maps onto a rational linear hyperplane, perpendicular to that vector. For such a hyperplane \(H\), choose one primitive normal \(v\). Write
\[
 b_H=\sum_{\substack{E\ {\rm above}\ H\\v_E=l_E v,\ l_E>0}}
              [\mathbb C(E):\mathbb C(H)]\,l_E.
\]
Here \(v_E\) uses the uniformizer of the **source** discrete valuation ring. No additional ramification factor belongs in this sum. Inversion acts over target negation, so the count for \(-v\) is identical. Then
\[
                         \operatorname{ord}_H D_a=b_H\,|\langle a,v\rangle|.       \tag{1}
\]
There are no other factors. Indeed \(u+t^a\) has order \(\min(0,\langle a,v_E\rangle)\) at every such valuation, even when the pairing is zero, by transcendence of \(u\). The valuation-of-norm rule adds these numbers with residue degrees. Equivalently take a general transverse disk. A geometric place becomes one inertia cycle after splitting residue fields. The sum over its sheets of the fractional orders in the disk parameter is exactly its normalized order.

This also explains a failure of the ordinary character norm as an escape count. For \(t^a\) the two opposite contributions cancel, making that norm a constant. Adding the unassigned scalar before taking the norm keeps the negative part.

## Proof of the group tests

The [stable theorem](SIGNED_STABLE_SCHUR_MONODROMY.md) and the [conical inertia argument](CONICAL_INERTIA_THEOREM.md) already give all permutations of the displayed blocks with all sum-zero shifts, even upstairs. The [total rotation formula](GENERAL_ROTATION_FORMULA.md) gives zero ordered translation total for the unpaired cases by inversion symmetry. Thus it remains to determine the extra totals. Every deck operation in question commutes with Weyl transport. In particular the translation in \(\tau\) lies in the center of Spin, since each root takes value one on the simultaneous minus sign. With origins chosen in the blocks, the group embeds into the corresponding wreath product. For the abelian deck groups here, total shift is a homomorphism independent of origins. Modulo ordered totals the total factors through the Weyl group on markings. This follows by using a common open of free markings and finite étale inverses. Enlarging a group already containing every zero-total element is measured exactly by this quotient homomorphism.

### Unpaired returns

In C and D of even size the effective lattice is the root lattice. The product of effective inverse points is constant, hence Weyl-fixed. In the given ranks every simple coroot pairs to one up to sign with some member of this lattice. Consequently Weyl fixedness forces every root to evaluate to one, and the product is the identity. Its lifts are central, so Weyl return gives zero additional translation total.

In B the constant product on the vector torus has all coordinates equal to one common sign. If positive its lifts are central. If negative a single-coordinate inversion switches its spin lifts, as it sends \(U\) to \(U/t_i\). By the rotation formula this sign decides the quotient answer. For completeness it equals \((-1)^{b_H}\) at the coordinate wall \(H:h_1=0\), with \(b_H=0\) when there is no escape. This is proved in the interior-factor argument of the [signed lift note](SIGNED_STABLE_DEGREE_LIFTS.md), which only uses signed symmetry up to the point where hook-specific character values enter. In detail, specialize to a general transverse disk with parameter \(h_1\). Inverting \(t_1\) pairs interior limiting products except at \(t_1=\pm1\). At minus one the count with multiplicities is even. Restriction there leaves an inversion-symmetric gradient on the remaining torus, whose generic degree is even if dominant, by adding remote opposite exponent pairs and canceling opposite valuation losses in the deformation. Otherwise the generic count is zero. At a fixed-torus inverse the transverse length is odd by reflection after solving the tangential equations. Escaping cycles occur in reflection pairs. A cycle product with order \(l\) gives together with its reflected opposite the limit \((-1)^l\), by taking the ratio at opposite parameters. This gives the sign and proves the equivalence with (1).

### Ordered totals with inversion pairs

On the vector torus the generic inverses are paired by \(J\). At any general affine target divisor no individual cycle is fixed by \(J\). A nonzero valuation is negated. With zero valuations there is a limiting torus point, and invariance would put it in the finite fixed set of \(J\), impossible over the general divisor point. Thus each cycle of blocks corresponds to two disjoint vector cycles. In particular its accumulated \(J\)-shift vanishes. General affine meridians and their conjugates generate by transversality in affine space, so this proves the ordered answer in C.

In D, following one of the two individual vector cycles shifts \(U\) by the sign determined by the sum of its integral valuations. This is exactly the \(\kappa\)-coordinate of the accumulated shift. The choice of vector member is immaterial modulo two. Interior places have zero total. Choose from each escaping pair the place of positive normal orientation. Summing gives \(b_H\sum_i v_i\bmod 2\) at that wall. By (1) these are precisely the exponent parities of \(D_{\mathbf1}\). This proves the square test.

### Weyl return with inversion pairs

Here is a direct argument that neither paired answer grows unmarked. It uses only the symmetries and escape normals, and applies even when entire reflection walls carry ramification.

Take a simple reflection \(s\), using Weyl conjugacy to choose a swap of positions one and two or, in C, a single-coordinate inversion. At a general point of its wall use a half-turn of the transverse parameter followed by \(s\) on the source. This is a meridian on the quotient with marking projection \(s\). Follow each cycle of blocks until it returns. If the chosen vector representative is taken to its \(J\)-mate, then in the interior the limit is fixed by \(J\) or \(Js\). The first fixed set is finite, the second empty or one-dimensional, since the negative reflection has one-dimensional fixed tangent space. Neither suffices on a wall of dimension \(n-1>1\).

For an escaping return to the \(J\)-mate every untouched vector coordinate has valuation zero by the wall-normal condition. Each such coordinate therefore has limit fixed by \(t\mapsto-1/t\), a choice of \(i_{\mathbb C}\) or \(-i_{\mathbb C}\) with \(i_{\mathbb C}^2=-1\). These signs are intrinsic to the block cycle, since neither the half-turn, the reflection nor changing the chosen representative alters them. In C invert one untouched position. In D invert two untouched positions together. Such Weyl elements commute with \(s\) and the deck group. They flip the associated signs without changing the accumulated shift.

The comparison is valid for counts on the *same* geometric generic meridian. Work over an algebraic closure of the wall function field. Extend the Weyl substitution on that field, leaving the transverse Puiseux parameter and constants fixed. This substitution commutes with the half-turn. Composing it with source Weyl transport returns to the original generic target germ and bijects cycles with the two different sign lists, preserving the accumulated deck element. Thus the shifts from returns to \(J\)-mates cancel in pairs, including the spin coordinate when present.

For a return without \(J\), C needs no further check. In D use the swap. The Spin character \(U\) is a unit along each such cycle, since the only possible nonzero valuation direction on the vector torus is parallel to \(e_1-e_2\). Its limit is unchanged by the half-turn and the swap fixes \(U\) itself. Hence there is no spin shift. This proves the assertion on all marking generators.

## A second way to read the same boundary information from degrees

There is a transferable interpretation of the nonnegative integers \(b_H\) in (1). Continue to assume that \(\Phi\) is an inversion-symmetric Laurent polynomial on a torus with character lattice \(M\) and dominant gradient of degree \(N\). Take a rational exponent \(\beta\) and compute the generic gradient degree of
\[
                              \Phi+c\,t^\beta
\]
on the torus for \(M'=M+\mathbb Z\beta\), with general scalar \(c\). Divide that degree by the index \([M':M]\), and denote the result by \(N(\beta)\). For sufficiently small rational \(\beta\) in generic directions,
\[
                \boxed{N(\beta)-N=\sum_H b_H|\langle\beta,v_H\rangle|.}      \tag{2}
\]
Here generic directions can be chosen in one Zariski open of projective directions, and the size bound is uniform there. In particular the ordinary piecewise-linear continuation of these values near zero determines all the \(b_H\). Across \(\langle\beta,v_H\rangle=0\) the two linear slopes differ by \(2b_H v_H\) up to sign. The formula is local in exponent space. For larger perturbations other terms can enter from the hyperplane at infinity.

To prove it, write \(F=D\Phi\) and let \(h\) be a general target. On the inverse curve of
\[
                              F=h-\lambda\beta
\]
pass to the smooth complete models and take the corresponding normalized covers on adjoining \(t^\beta\). The perturbed inverse is the fiber of the rational function
\[
                                  \lambda/t^\beta=c .
\]
Indeed its equation gives precisely \(D(\Phi+c\,t^\beta)=h\). On the generic line every component of the finite normalization dominates the line and meets the general fiber at \(\lambda=0\). One may equivalently take only the components over the dense étale open, then complete. A general line avoids all codimension-two bad sets, including images of contracted loci. At a transverse point over a general divisor the local normalization is a power in the transverse parameter after passing to geometric germs, by generic smoothness on the divisors and the characteristic-zero local equation. Thus line sections count the normalized orders with all residue degrees. No omitted point contributes to a general \(c\).

At \(\lambda=0\) the simple zeros contribute \(N\) after division by the index. At other finite \(\lambda\) a zero requires a pole of \(t^\beta\). The line crosses each escape wall transversely. Summing the negative parts of character orders gives exactly the right side of (2), by the same argument as (1). For the rational exponent each original order is rational before extending valuation groups. Upstairs each order is multiplied by its local ramification index, and these indices sum to the cover degree over a geometric point. This explains the division by the lattice index.

Finally there are no zeros over \(\lambda=\infty\) for the stated choices. Normalize projective target space in the original torus field. There are finitely many prime divisors over its hyperplane at infinity. At a general projective direction their geometric transverse branches have fixed valuation vectors \(w_E\) and positive orders \(a_E\) of inverse radius. This uses the same local power description, deleting the images of singular strata, divisor crossings, and exceptional zeros or poles of the finitely many chosen basis characters. A line with such direction is transverse there. Its \(\lambda\) has order \(-a_E\), so \(\lambda/t^\beta\) has order \(-a_E-\langle\beta,w_E\rangle<0\) uniformly for small enough \(\beta\). Counting zeros now proves (2). Each degree on the left also has a [generic-level Euler characteristic interpretation](SIGNED_STABLE_DEGREE_LIFTS.md).

The norm test is finite without reconstructing any slopes. The degree interpretation explains what the same integers measure under a small perturbation of the actual character. For potentials without inversion symmetry the proof gives a sum of the separate negative parts with their own oriented counts. It does not then recover each of two opposite counts individually from a slope jump.

## Type B spinors. The unmarked sign is always present

Now switch to half-integral highest weights
\(\lambda+(\tfrac12,\ldots,\tfrac12)\)
of \(\operatorname{Spin}_{2n+1}\). Include the empty partition. The following sign result needs only \(n\ge3\), independently of the stable rank bound. In particular on the full range of the [stable spinor theorem](B_STABLE_SPINOR_MONODROMY.md), forgetting the marking **always enlarges** the even flips and permutations to the full signed permutation group on the inverse pairs. The same holds over the Lie algebra.

By the Weyl character formula,
\[
 \Phi=P f(x),\qquad
 P=\prod_i(t_i^{1/2}+t_i^{-1/2}),\qquad x_i=t_i+t_i^{-1},
\]
where \(f\) is the corresponding integral symplectic character. The products are functions on Spin. Its torus has coordinates \(t_i,U\) with \(U^2=\prod t_i\). Here \(P=\prod_i(1+t_i)/U\). The deck operation \(J\) inverts the torus and then negates \(U\). It pairs the inverses. The [marked sign bound](SPIN_MINUSCULE_MONODROMY.md) applies even with escape. We show explicitly that the short reflection inverting the last vector coordinate has odd return.

### A degree congruence

Let \(N_j\) be the degree of the gradient after setting the last \(n-j\) vector coordinates to one, retaining \(U^2=\prod_{i\le j}t_i\). For \(j>0\) these gradients remain dominant. The restricted weights span and have positive multiplicities, so the logarithmic Hessian at the identity is invertible. Set \(N_0=0\). By the [generic-level degree formula](SIGNED_STABLE_DEGREE_LIFTS.md), \(N_j\) equals signed Euler characteristic of a general level of the restricted character. Each \(N_j\) is even by inversion, free on a general level since its fixed points are finite.

For \(j\ge2\), invert two of the retained positions independently. Inverting position \(i\) sends \(U\) to \(U/t_i\). On the general level no \(t_i=-1\) occurs, by divisibility by \(P\). Hence the Klein group acts freely away from the two fixed loci \(t_i=1\). This includes checking the simultaneous inversion, which could otherwise fix points with both entries \(-1\). Additivity and multiplicativity for a free finite action give
\[
                           N_j\equiv2N_{j-1}-N_{j-2}\pmod4 .
\]
The alternating Euler signs do not affect even numbers modulo four. In rank one the gradient has extremes \(\pm(2\lambda_1+1)\) in the Spin variable \(U\), using \(\lambda_1=0\) for the empty diagram. Thus \(N_1\equiv2\bmod4\), so
\[
                              N_j\equiv 2j\pmod4.                    \tag{3}
\]

### Interior and escaping inverses at the short wall

Use a general point of the target wall \(h_n=0\), and let \(s\) be the short reflection. Count by local lengths and use a geometric transverse disk as before. The interior special support splits into sets of four under \(J,s\), except for \(J\)-pairs fixed by \(s\). Indeed \(J\) and \(Js\) have fixed loci of dimension at most one. An \(s\)-fixed point has \(t_n=1\) by the Spin action on \(U\). The remaining equations there are just the restricted gradient. There are \(N_{n-1}\) such points, simple for the restricted map. Each has odd full local length, since after solving the tangential equations the remaining equation is odd in \(\log t_n\). This equation cannot vanish identically in the transverse variable for generic tangential targets, by the same dimension argument used for B tensors. Lengths give actual nearby sheet counts by the local finite map theorem and flatness at isolated fibers between smooth spaces. Hence the total interior length is \(N_{n-1}\) modulo four. Also the quotient half-turn with Weyl return has even sign on all interior sheets. A cycle stable under \(J\) would have a support limit fixed by \(J\) or \(Js\), both excluded.

Every remaining valuation lies on the last axis. Call the two sets of sheets positive and negative according to the order of \(t_n\). The quotient meridian \(g\) exchanges these sets by reflection. The square \(g^2\) is ordinary marked inertia. Each cycle of \(g^2\) in the positive set contributes one even-length cycle of \(g\). Therefore the exponent of the sign of \(g\) is the parity of the number of these positive cycles. But on the positive sheets \(Jg\) acts internally and squares to \(g^2\). The number of cycles of a square has the parity of the size of its set, since its permutation sign is positive. Thus the sought exponent is congruent to
\[
                             (N_n-N_{n-1})/2=1\pmod 2
\]
by (3). The proof does not assume simple escape, or even generic étaleness of the full map over this wall. The dimension exclusion here uses \(n\ge3\). Rank two is handled separately by the [rank-two theorem](RANK_TWO_VERTEX_MONODROMY.md).

## Computing the spinor degree with a bounded number of variables

Let \(d\) be the largest hook of \(\lambda\), zero when empty. The following is another consequence of the general level comparison, independent of the proof of the effective monodromy. It evaluates the full degree \(N_n\) with all the Euler calculations in at most \(d\) variables. We use power sums in the \(x_i\), so that \(f\) is a polynomial in the first \(d\) such sums, as explained in the [stable note](B_STABLE_SPINOR_MONODROMY.md).

On \(\Phi=c\) general nonzero, put \(z_i=x_i+2\ne0\). The Spin lift is uniquely specified by this level, once the vector torus point satisfies
\[
                          f(x)^2\prod z_i=c^2 .
\]
Indeed \(P=c/f\) specifies \(U\). Each remaining vector coordinate has multiplicity \(2-[z_i=4]\). Pin \(n-m\) of the \(z_i\) to four and let \(L_m\) be the Euler number of the displayed equation in the other \(m\) nonzero variables. Here \(L_0=0\) for general \(c\). Thus
\[
                 N_n=\sum_{m=1}^n(-1)^{m-1}\binom nm 2^m L_m .       \tag{4}
\]

Use the moment map augmented by a product
\[
 (z_1,\ldots,z_m)\longmapsto
        (p_1,\ldots,p_d,B),\qquad p_j=\sum_i z_i^j,\quad B=\prod_i z_i.
\]
The level condition becomes a subset \(\mathcal B\) of this base, given by
\(4^{n-m}B f^2=c^2\).
In computing \(f\), the \(j\)-th power sum of all original \(x_i\) is
\((n-m)2^j+\sum_{\ell=0}^j\binom j\ell(-2)^{j-\ell}p_\ell\)
with \(p_0=m\).
In particular \(\mathcal B\) is isomorphic to the complement of \(f=0\) in the \(d\) ordinary moment variables. For positive integers \(w=(w_1,\ldots,w_h)\) of sum \(m\), define
\[
 E(w)=\mathrm e\!\left\{z\in(\mathbb C^*)^h:
              \left((\textstyle\sum_i w_i z_i^j)_{j=1}^d,\ \prod_i z_i^{w_i}\right)
                     \in\mathcal B\right\}.
\]
In particular \(L_m=E(1,\ldots,1)\). Use that definition when \(m\le d\). Otherwise the formula is
\[
 \boxed{L_m=C^*_{m,d}\mathrm e(\mathcal B)+
       \sum_{j=1}^d(-1)^{m-j}
       \sum_{|\Pi|=j}\sum_{\sigma\in S(\Pi)} E(w(\Pi,\sigma)).}       \tag{5}
\]
As in the [ordinary moment formula](SIGNED_STABLE_DEGREE_LIFTS.md), \(\Pi\) partitions \(m\) letters into blocks and \(w(\Pi,\sigma)\) records the total block sizes in each cycle of a permutation of the blocks. The constant is given by
\[
 C^*_{m,0}=[m=1],\qquad
 C^*_{m,d}=C^*_{m,d-1}+(-1)^{m-d-1}m(d-1)!\,
                  {\left\{\begin{matrix}m\\d\end{matrix}\right\}}
                 \quad (1\le d<m),
\]
using Stirling numbers of the second kind.

### Justification of the product augmentation

Here are the geometric points needed to adapt the ordinary proof. Fix \(m>d\), \(B\ne0\). The projective fiber in \([z_1:\cdots:z_m:Z]\) has equations
\[
                 \sum_i z_i^j=p_j Z^j\quad(1\le j\le d),
                 \qquad \prod_i z_i=B Z^m.
\]
At infinity the ordinary moment equations require more than \(d\) distinct nonzero values by Vandermonde. The equations are smooth there using only derivatives in nonzero positions. Thus locally one may take \(Z\) and every vanishing \(z_i\) as independent coordinates among the ordinary moment equations, uniformly as the base varies. The product equation then has local form
\(\prod u_i=Z^m\),
absorbing an analytic unit into one vanishing coordinate. This gives constant local geometry of the pair with its boundary. The infinity set has dimension \(m-d-2\) or is empty by the same argument on each zero-coordinate plane. The complete intersection has expected dimension \(m-d-1\) and is nonempty by projective dimension. No component can lie entirely at infinity.

At finite points the augmented derivative has rank \(d+1\) unless at most \(d\) distinct values occur. Use \(d\log B\) and multiply each column by its nonzero coordinate to obtain Vandermonde rows. Such singular points are isolated in any fiber. Only their local Milnor corrections are needed for Euler characteristic. Indeed on the compactification away from small disjoint Milnor balls around them the family of pairs is locally topologically trivial. In the boundary charts just described lift base directions keeping the parameters of the fixed local model constant. At ordinary smooth points and on transverse ball boundaries lift by submersion. Patching by smooth partitions of unity gives ambient vector fields tangent along each boundary stratum and compatible with the ball boundaries. On the compact remainder their flows give local identifications. In particular this argument does not require the projective fiber itself to be smooth at the boundary.

At an equality partition \(P\) with \(h\le d\) blocks let \(\mu^*\) denote the new local Milnor number. By Lê–Greuel as in the ordinary proof, \(\mu^*+\mu_d\) counts critical points of the product on a smoothing fixing the first \(d\) moments. These have exactly \(d\) distinct values. They are Morse. For the logarithm of the product the stationarity equations read \(1/z_i\) equal to one common polynomial in \(z_i\) of degree at most \(d-1\). Subtract and clear \(z_i\). The result has exactly those \(d\) distinct roots and constant term one. The diagonal Hessian of the constrained function is therefore nonzero on each block, scalar there, and restricts nondegenerately on the sum-zero space of that block. This proves the Morse assertion, with the same isolated local critical-point and smoothing argument used for ordinary moments.

For each refinement into \(d\) blocks the nearby count is precisely the previous local degree \(\prod_{D\in P}s_D!\), where \(s_D\) is the number of pieces of \(D\). Only the first \(d\) moment equations are fixed in that smoothing. Thus (4) of the ordinary note applies once more at \(j=d\). For the complete fiber add \((-1)^{m-d}\mu^*\) per singular point to the smooth Euler number. Permuting equal subblocks now gives (5), with \(C^*_{m,d}\) the generic smooth Euler number.

To see the displayed recurrence for this constant, for \(d\ge1\) fix generic first \(d-1\) moments and a generic product. Integrate over the remaining \(p_d\)-line of Euler number one. Only equality partitions with exactly \(d\) blocks can contribute by genericity. Each local \(\mu^*=1\) by the preceding count. For each fixed partition there are exactly \(m(d-1)!\) assignments with the given first \(d-1\) moments and product. Indeed the weighted equations in the \(d\) block variables have projective degrees \(1,\ldots,d-1,m\). There is no point at infinity. The product equation would force one zero entry, and the other equations exclude at most \(d-1\) distinct nonzero entries by Vandermonde with positive weights. Thus Bézout applies, and generic solutions are distinct and simple by the same rank computation. Subtracting the total singular correction from the integrated number gives the recurrence. At \(d=0\) the product fiber is just a torus of dimension \(m-1\), even when \(m=1\) in the sense of a point.

For pure spin, (4)–(5) recover degree \(2n\). For \(\lambda=(1)\) one has \(d=1,\ f=p_1+2n-4m\), so the base Euler number is zero. The single-block value is \(m+2\), the univariate degree at a general level. Consequently the full degree is
\[
                            2n\,3^{n-1}+2(3^n-1).
\]

### Audit of the stable spinor argument

I checked the use of \(P,p\) and the fixed-moment variations in the linked spinor proof. In particular the matrix term after division by \(P\) depends only on the moments and vector coordinates. The vertical comparison holds with \(P\) allowed to vary. At a general point of a hypothetical moment hypersurface any persistent pole may be labeled on a local smooth open with constant multiplicity. Varying the highest needed logarithmic-derivative jet there supplies the indicated tangent direction annihilated by the augmented Hessian. The factor \(e^pR\) remains constant upon integrating that direction, so the root position really stays fixed and the contradiction with the exponential times a polynomial applies. In the horizontal argument the variation preserving \(L(-2)\) is necessary when holding the spin scalar fixed. The constant pencil follows from local constant-rank fibers of the augmented gradient and the symmetry of its Hessian. Finally the two unequal pole orders \(1,2d\) of the first curve coordinate exclude a decomposition into two maps of degrees greater than one. The genuine simple pole of the second coordinate at a ramified point excludes its being rational in the first. I found no outstanding gap in the ordered spinor conclusion.

## Independent checks

Run the [transfer checker](tools/check_signed_transfer.py) with assertions enabled.

~~~sh
sage -python tools/check_signed_transfer.py
~~~

The following checks passed. The two finite-field interpolations are diagnostics, with held-out values and **no** claim of a priori degree bounds. Neither interpolation is needed by the proofs.

1. For the rank-two [spin square](B_SPIN_SQUARE_MONODROMY.md), direct rational resultants give norm \(-1\) for the first torus character and denominator of order one at its coordinate wall for the tagged norm. Both coordinate walls have \(b_H=1\), and these exhaust escape by the scalar reconstruction. Formula (2) predicts lifted perturbed degrees \(4q+1+a\) for \(\beta=(1,a)/q\) with \(1<a<q\). The infinity test here is explicit. On a generic line of that direction, the four scalar solutions approach the four distinct signed target coordinates to leading order, differing from those coordinates by terms of order zero with nonzero constants by the scalar quartic. Thus only one vector coordinate has a pole or zero there and its order is one. Direct rational inverse ideals after adjoining \(z^q=t_1t_2^a\) and adding \(qz\) give lengths \(47,56\) at the tested targets for \((q,a)=(11,2),(13,3)\), respectively.
2. For the type \(C_3\) symmetric cube, on a swap wall the script checks 216 simple inverses and 36 fixed by the swap. On a single-inversion wall it checks 72 fixed points and 72 additional interchanged pairs. In the latter test split the last equation between the two endpoints and the zeros of its \(Q\)-factor. The ideals are disjoint and give simple torus inverses, using \(t_i\) itself locally at an endpoint. The counts use full ideals modulo 65537. All simple inverses lift, preserving the reflection action by uniqueness, and they exhaust the finite degree \(6^3\). Both reflection returns act evenly, as predicted.
3. For the B spinor with \(\lambda=(1)\), the direct squared output equations in \(z_i=x_i+2\) give paired lengths \(14,53,188\) at the tested targets in ranks \(2,3,4\), over the rationals for the first two and modulo 65537 for the last. In rank three a further calculation multiplies \(P^2\) over the 53 pairs on a transverse line. Modulo 1009 this product fits a degree-26 polynomial with order ten on the short wall, using 128 interpolation values and agreeing at 129 further inputs. Half the order is odd. Indeed the product of one \(P\) per pair squares to this expression. It is single-valued on the marking by ordered parity, and is multiplied by the sign of a return since \(J\) negates \(P\) and Weyl transport preserves it. A half-turn of the transverse parameter thus predicts odd sign, consistent with the independent count proving (3) and its consequence.
4. For the rank-three polynomial \((p_1^3-p_3)/3\) in vector power sums (a small test outside the stable range), the inverse algebra has dimension 96 at the tested regular samples. Along a line \(h=(s+1,2s+5,4s-3)\) the observed denominator for \(u=13\) and \(a=\mathbf1\) is consistent with
\[
 (h_1h_2h_3)^2(h_1+h_2+h_3)^9
   ((h_1+h_2-h_3)(h_1-h_2+h_3)(-h_1+h_2+h_3))^3 .
\]
After multiplication by this denominator the norm values modulo 1009 fit a degree-48 polynomial coprime to it, using 256 samples and agreeing at 62 further ones. In particular this check detects the odd exponents that a plain untagged product would miss. The general spin test always uses an indeterminate tag.

The remaining issue for arbitrary signed partitions is to simplify the two exact tests to criteria directly on diagrams and ranks. Neither the second B tensor possibility for irreducibles nor a universal closed D parity rule is asserted here.
