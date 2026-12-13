# Separation at the same vertex orders on every E fundamental ray

## Theorem

Fix type \(E_6,E_7\) or \(E_8\) over \(\mathbb C\), in Bourbaki numbering. Let \(\lambda=m\omega_j\) with **any** \(m\ge1\). Use the torus logarithmic gradient \(D\chi_\lambda\) from [Rogers's explicit formula](https://arxiv.org/abs/1701.01538), omitting the fixed invertible trace normalization. Here is an exact part of the [vertex-fold argument](ALL_SUPPORT_SINGLE_FOLD.md).

At an internal node choose the [one-chain fold](ONE_CHAIN_SINGLE_FOLD.md), preferring an available chain of length at least two. At a leaf use the [first-layer fold](FIRST_LAYER_TRANSFER.md). On the indicated general branch germ the only critical inverse with **the same vertex and growth orders** is the specified fold on the effective torus. The same comparison at an opposite vertex gives only the usual possible deck mate. No large-label or eventual-label hypothesis is needed for either assertion.

The effective lattice is \(Q+\mathbb Z\lambda\), where \(Q\) is the root lattice. If the weight is self-dual and has even order modulo \(Q\), negating its central scalar after inversion preserves the map. That is the mate just mentioned. Restore the original representation kernel for actual simply connected points.

**Limit.** A competitor with different growth can have its leading source on a smaller-dimensional locus. The earlier asymptotic curve argument still has its own possible finite exceptions there. Consequently the result of this note alone neither removes the full finite set nor proves symmetric monodromy. The scalar-stabilizer conclusions below also apply independently of this transfer question.

These are project deductions. We use the Weyl formula, ordinary root and highest-weight theory, and the earlier project proofs identified at each step. The [exact check](tools/check_wall_fold_fundamental.py) runs under Python with SymPy.

## Setup

Write \(\lambda=a=A\beta\) in simple-root coordinates, with \(A\) the coefficient at \(j\) and \(\beta\) the mean of the roots \(\Gamma\) using \(j\) once. In the three diagrams \(A>1\) on every fundamental ray. Put \(t^{-\alpha_j}=\epsilon z_j\) and \(t^{-\alpha_i}=z_i\) elsewhere. On a finite cover write \(s=z^\beta\). If \(q\) is the central order, a radial lift satisfies \(R^q=s^{-qA}\). The first character layer is
\[
 U=\sum_{\gamma\in\Gamma}z^\gamma,\quad W=DU,\quad M=D^2 U .
\]
Here \(D\) acts on logarithmic lowering letters. In scaled target coordinates the leading map is \((R,-R\bar W)\), where the bar projects along \(a\) to the complement of active coordinate zero. At the chosen fold \(v=M^{-1}a\) annihilates \(a\), and the leading conormal is \(((A-1)/R,v/R)\).

We invoke the initial fold, tangency and comparison reductions of the linked notes. They use no large-label hypothesis at these steps. Inverting an opposite competitor and negating its output orients its chart the same way. The leading equations on either comparison are
\[
 R'_{\rm oriented}=R,\qquad \bar W'=\bar W,\qquad M'v=a .
\]
If they and the necessary correction identities force \(z'=z\), the power lift fixes the effective point, requiring the negated lift in the opposite case. Local uniqueness through the limiting ordinary fold follows by the implicit theorem for the critical graph with fixed transverse coordinates. These observations suffice even when a special target has extra points.

## Internal nodes

When the chosen chain has at least two nodes, the [one-chain proof, Sections 4–5](ONE_CHAIN_SINGLE_FOLD.md) already separates the letters for this comparison at every \(m\). With just a singleton it leaves one possible signed displacement. In its notation, remove that chain factor and denote the remaining centered sum by \(P(t)\), reusing \(t\) for the remaining inactive letters. Those letters vary freely on the chosen leading fold. A signed displacement would force
\[
 D\log P(t')=-D\log P(t),\qquad P(t')^N=cP(t)^N
\]
for some positive integer \(N\) clearing all fractional powers and some fixed nonzero \(c\). This follows from the mass sign, equality of the remaining first moments and the lift relation. All factors are units on the generic correspondence. We exclude this directly.

### A facet test for negative logarithmic moments

Let \(P\) have positive coefficients, full-dimensional exponent hull with zero in its interior, and rational exponents cleared on a finite torus cover. Suppose the two displayed equations hold over generic \(t\). Write \(p=D\log P(t)\). Positive covariance at one gives independent coordinates \(p_i\) in the sense of a generically finite dominant map. The competing point is algebraic over this field as well. Differentiation gives
\[
                        \sum p_i\,d\log(t_i t'_i)=0.
\]
Exterior differentiation makes the logarithmic derivative matrix in the \(p\)'s symmetric. Thus the radial Euler derivation kills every \(t_i t'_i\), making it algebraic over the projective direction field \(\mathbb C([p])\). For example apply the derivation to its monic minimal polynomial over that field with one radial parameter adjoined. The coefficients must be constant in that parameter.

For any facet normal \(n\) oriented outwards write \(h(n)>0\) for the support height. Scale \(n\) integrally on the chosen cover. One can approach this facet with \([p]\) fixed generic, writing
\[
                         t=T^n u(1/T)
\]
with \(u\) a tuple of units as \(T\) tends to infinity. Indeed for fixed leading \(u\) the limiting \(p\) is the logarithmic derivative of the positive facet sum. Its pairing with \(n\) is \(h(n)\), and at one its derivative has rank one less than the ambient dimension by covariance on the facet. Hence its projective direction is dominant with invertible transverse derivative. Choose a generic leading point, fix a transverse coordinate system, and lift the prescribed direction by the implicit theorem. This substitution is generic for the original \(t\) field. For detail choose the residue torus transverse to \(n\) using a rational monomial splitting. Its residue letters have full transcendence degree by the angular test, and the remaining radial letter has nonzero order. The coordinates are therefore algebraically independent. Extend to the comparison field over Puiseux series with algebraically closed residue field.

The products \(t_i t'_i\) are constant along this lifted parameter since the direction was fixed. Consequently \(P(t)\) has growth exactly \(h(n)\), whereas \(P(t')\) has growth at most \(h(-n)\), with equality if the opposite exposed face is a vertex. A comparison is impossible in either of these two situations.

* \(h(n)>h(-n)\).
* \(h(n)<h(-n)\) and the opposite face consists of one vertex.

The vertex proviso in the second test prevents cancellation of leading terms. An inequality alone in that direction would give no contradiction.

These tests cover every internal case still requiring a singleton chain. In the table a signed index \(i\) means read the corresponding signed original simple coefficient of the centered residual exponents. The two last columns give the face sizes.

| Type | Active | Normal | \(h(n)\) | \(h(-n)\) | Facet | Opposite |
|---|---:|---:|---:|---:|---:|---:|
| E6 | 3 | −2 | 3/5 | 2/5 | 4 | 6 |
| E6 | 5 | 1 | 3/5 | 2/5 | 4 | 6 |
| E7 | 3 | −2 | 2/3 | 1/3 | 5 | 10 |
| E7 | 6 | −2 | 3/4 | 5/4 | 5 | 1 |
| E8 | 3 | −2 | 5/7 | 2/7 | 6 | 15 |
| E8 | 7 | −1 | 2/3 | 4/3 | 10 | 1 |

The verifier generates the roots, projects \(\gamma-\beta\) away from both the selected singleton and the active node, and checks full linear rank of the exposed tuples, equivalent to the facet test at nonzero height. Distinct coordinates here can be taken on a finite cover throughout. This finishes the internal nodes.

## Leaf nodes and scalar stabilizers

For a leaf let \(t\) now denote the full residual effective torus point in a compatible lift, put \(P(t)=\sum_{\gamma\in\Gamma} t^{\gamma-\beta}\), and \(F=DP\) on this torus. Then \(U=sP(t)\) and \(\bar W=sF(t)\). For the leading test the competing critical point is again a residual critical point and
\[
                    s'F(t')=sF(t),\qquad
                       (s'/s)^{qA}=\pm1 .
\]
Consequently \(s/s'\) stabilizes the residual branch under scalar multiplication, by genericity and irreducibility. The [transfer table](FIRST_LAYER_TRANSFER.md) identifies the residual sums as minuscule characters and establishes the required fold and irreducibility inputs.

We show that in every entry the scalar stabilizer is **exactly the central character image** on the effective residual torus. In each entry the general critical inverse there is unique except in the self-dual even-order cases, when it forms a single pair under inversion followed by the central sign. We cite or reprove the latter assertions along the way.

### Exterior powers

Use the [mixed-ridge proof](A_EXTERIOR_GLOBAL.md) for the third exterior power in dimensions \(6,7,8\). That proof gives the indicated number of critical inverses and all germs over a general angular point of the mixed ridge at infinity. To check the stabilizer, keep its notation \(r=n/\gcd(n,3)\), the effective central order. At fixed angular base the distinct limits of \(\tau^r/\delta^r\) are exactly a common nonzero constant divided by \(L(x)\) for the auxiliary angular inverses \(x\). An opposite ridge in the middle case gives the same list. Multiplying affine output by \(c\) replaces the reciprocal radial parameter \(\tau\) by \(\tau/c\) and leaves all angular coordinates fixed. Hence it permutes the generic \(L\)-values by \(c^r\).

By the primitive auxiliary cover proof there, \(L\) generates the separable angular field over its target and the cover has no nonidentity deck map. If \(c^r L\) is another conjugate, it lies in the same field and generates it. This would give an automorphism over the angular target. Therefore \(c^r=1\). Conversely every such scalar is certainly central.

### Exceptional minuscule characters

Use the [cross-polytope facet charts](EXCEPTIONAL_MINIMAL_MONODROMY.md), including exhaustion of the limiting critical closure and the one-point or paired generic assertions there. For the 27, over the indicated general angular point there is a single limiting critical chart, with \(\delta=t^3\) times a unit and \(\tau=t^2\) times a unit. The limit of \(\delta^2/\tau^3\) is thus fixed and nonzero, forcing \(c^3=1\). For the 56 the set of limits of \(\delta/\tau\) consists of two opposite nonzero values, forcing \(c^2=1\). Again these are exactly the central scalars.

### A linear reconstruction for half-spin

This step works in the three residual ranks \(n=5,6,7\). It also gives an independent check of the one-orbit assertion without counting the full inverse fiber. We use reduced critical irreducibility and the ordinary generic fold on the simply connected torus from [the half-spin determinant proof](SPIN_MINUSCULE_MONODROMY.md). Either parity reduces to the other by a coordinate sign change.

Use that proof's unit chart
\[
 u_i=(z_i-1)/(z_i+1),\qquad
 A=\prod(1+z_i)/U,\quad B=\prod(z_i-1)/U,\quad U^2=\prod z_i .
\]
The letters \(A,U\) in this subsection are local to the half-spin calculation. In particular \(B/A=\prod u_i\), \(A^2\prod(1-u_i^2)=4^n\). Use output \(c_i=4D_i\Phi=A u_i+B/u_i\) for \(\Phi=(A+B)/2\). Let \(v\) be the common conormal, normalized by \(\sum c_i v_i=1\), possible by nonconicality. If the actual output is scaled by \(\xi\) relative to this prescribed tuple, put \(a=A/\xi,\ b=B/\xi\). This leaves
\[
 c_i=a u_i+b/u_i,\quad
 v_i(1-u_i^2)(a u_i-b/u_i)=-P_0u_i^2-(1-P_0),
 \qquad P_0=a\sum u_i v_i .
\]
The second equation is the kernel condition for the symmetric log Hessian, after division by the same scale. Set
\[
 g=(a-b)/(a+b),\qquad h=1-2P_0,\qquad Q=4ab,\qquad d_i=a u_i-b/u_i .
\]
For \(x=c_i,\ y=v_i\), eliminating \(u_i\) yields
\[
 [2ygx-(g+h)]d_i=2y(x^2-Q)-(1+gh)x,\qquad d_i^2=x^2-Q .
\]
Squaring the first equation, substituting the second and dividing by \(1-g^2\) gives
\[
 0=-4x^4y^2+4x^3y
   +4\left(Q+\frac{Q}{1-g^2}\right)x^2y^2
   -(1-h^2)x^2-4Qxy-\frac{4Q^2}{1-g^2}y^2
   -\frac{Q(g+h)^2}{1-g^2}.
\]

The matrix of the five columns \(x^2y^2,x^2,xy,y^2,1\) has full rank generically. The verifier rebuilds the Hessian and cubic from the signed weights at the smooth modular source witnesses of the earlier proof. It tests the corank, transverse cubic, normal normalization, all denominators, the first unsquared equation and the symbolic elimination. Modulo \(32003\) the first five rows have determinants \(6896,11227,11621\), respectively. The nonzero cubic along the kernel and corank one give smoothness of the determinant there by the adjugate identity. Thus the points lift in characteristic zero by a simple-root lift in a torus chart (the square-root cover is étale here), and nonvanishing holds generically by irreducibility. This also verifies \(abgh\ne0\) and every \(2ygx-(g+h)\ne0\). The same generic open applies to a competing point since multiplication by a stabilizing scalar transports general branch points to general branch points.

The linear system recovers \(Q,g^2,h^2,(g+h)^2\). Thus \(g,h\) are determined up to simultaneous sign. Reversing this sign swaps \(a,b\) up to common sign and negates every \(d_i\), by the unsquared equation. Without a swap the two coefficients are determined up to common sign by \(Q,g\), and the \(d_i\) are fixed. Since \(2a u_i=c_i+d_i\), comparing with one unscaled inverse gives only
\[
 (a',b',u')=(\eta a,\eta b,\eta u)
 \quad\text{or}\quad
 (\eta b,\eta a,\eta/u),\qquad \eta=\pm1 .
\]
The product relation requires \(\eta^n=1\). The equation in \(A^2\) then gives \(\xi^2=1\) in the first case and \(\xi^2=(-1)^n\) in the second. Hence the possible scales are exactly bounded by order four in odd rank or two in even rank. Both bounds are attained by the center. At \(\xi=1\), odd rank leaves the original point only. In even rank the swap alone is the central kernel map, and the common negative sign gives the twisted inversion. This proves both residual claims.

## Eliminating a signed mate with the true second layer

A central residual shift multiplies every residual monomial by the same scalar. Thus after accounting for \(s'/s\) the first possibility just recovered fixes all \(s t^{\gamma-\beta}=z^\gamma\), giving identical lowering letters since the \(\gamma\)'s generate the root lattice. There is only one remaining possibility. In a self-dual residual entry the paired choice gives
\[
                      U'=-U,\qquad s'=\pm s,
\]
and the residual point is the inverse up to central sign. On \(E\) leaf rays this happens exactly for the adjoint rays, respectively nodes \(2,1,8\). There \(A=2m\).

Write the normalized scaled character after stripping the highest monomial as
\[
                 1+\epsilon sP+\epsilon^2s^2 B_2+\cdots .
\]
For \(m\ge2\) no positive-height Weyl numerator term enters by height two, since the first active reflection costs at least \(m+1\). The denominator gives
\[
                 B_2=(P^2+P(t^2))/2+1 .
\]
Indeed the roots of height one supply symmetric pairs and the only root of height two is the highest root, of zero residual projection. For \(m=1\) use the adjoint character itself. Its middle layer consists of the residual adjoint character and one extra zero weight. Both formulas for \(B_2\) are invariant under residual inversion and central sign, so their gradients change sign at the proposed mate.

As in [first-layer transfer, Section 4](FIRST_LAYER_TRANSFER.md), comparing the first correction at two ordinary leading folds of the same actual image germ requires
\[
 (1-1/A)^2(U-U')=(v/A)^t\bigl(D(s^2 B_2)-D((s')^2 B_2')\bigr).
\]
This identity applies at each fixed label with its actual second coefficient. It follows by holding transverse output fixed and pairing first variations with the common normal, which kills all implicit motion of the critical points. The critical test on the residual torus is \(\det D^2P=0\). Both points there are general ordinary folds by the preceding results. In the centered coordinates \((\beta,\text{residual})\), \(v\) has zero first component, and \(M v=a\) says its remaining part is \((A/s)w\), with \(D^2P\,w=0,\ w\cdot DP=1\). After cancellation the necessary identity becomes
\[
                    (1-1/A)^2 P=w\cdot D B_2 .                    \tag{1}
\]

We may test this on any point of the irreducible residual critical hypersurface with corank one and nonzero pairing, where \(w\) is regular. Use the simple residual root \(\alpha\) at the attachment and put \(t=\alpha^\vee(i)\), \(i^2=-1\). Every weight pairs to \(0,\pm1\). In \(D^2P\,\alpha^\vee\), the contributions of opposite nonzero-pairing weights cancel since their second tensors agree and their character values sum to zero. In fact the entire Hessian comes from the zero-pairing weights, which span the transverse hyperplane. The verifier checks this and the following counts. Let \(N_j\) count residual minuscule weights pairing to \(j\), and \(n_1\) count residual roots pairing to one.

| Residual representation | \(N_0\) | \(N_1\) | \(n_1\) |
|---|---:|---:|---:|
| Exterior cube of 6 | 8 | 6 | 8 |
| Half-spin of D6 | 16 | 8 | 16 |
| 56 of E7 | 32 | 12 | 32 |

Here \(P=N_0\) and \(D_\alpha P=2iN_1\), using the coroot direction. For \(m\ge2\), \(D_\alpha P(t^2)=0\), so (1) would require \((1-1/A)^2=1\), impossible. For \(m=1\), the residual adjoint roots pairing to \(\pm2\) cancel in the axial derivative and (1) would require \(1/4=n_1/(N_0N_1)\). The actual ratios are \(1/6,1/8,1/12\). This contradiction removes the signed possibility in every label.

Thus any hypothetical extra critical inverse on any fundamental E ray must pass through the other growth comparison. That is precisely the part of the earlier argument for which the finite-exception qualification remains in this note.
