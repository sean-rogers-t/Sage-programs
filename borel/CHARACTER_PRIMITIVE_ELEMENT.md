# The character itself separates the inverse points

## Statement

Let \(T\) be a complex torus with character lattice \(M\), and let \(\Phi\in\mathbb C[M]\) be a Laurent polynomial whose nonzero exponents generate \(M\). Put \(F=D\Phi:T\to V=M\otimes\mathbb C\), the logarithmic gradient. Suppose \(F\) has at least one étale inverse point over zero. Denote its generic degree by \(m\).

**Theorem (project deduction).** The \(m\) geometric inverse points above the generic target have **pairwise distinct values of \(\Phi\)**. In particular
\[
                  \mathbb C(T)=\mathbb C(F)(\Phi).
\]
The characteristic polynomial
\[
 D(y,z)=\operatorname{Norm}_{\mathbb C(T)/\mathbb C(F)}
                           (z-\Phi),\qquad y=F,
\]
is irreducible and separable, belongs to \(\mathbb C[y,z]\), and is monic of degree \(m\) in \(z\) and of total degree \(m\). On a general line through zero, using a generic direction and writing \(y=s b\), the polynomial \(D(sb,z)\) remains absolutely irreducible in the two variables \(s,z\) even after algebraic extension of the direction field.

For the [Springer–Cayley trace construction](https://arxiv.org/abs/math/0109066), take \(\Phi\) to be the character of **any** nontrivial representation of a complex simple group, on the effective torus, with the usual invertible trace-form change of target from the [weight formula](https://arxiv.org/abs/1701.01538). The identity maps to zero, and the log Hessian there is the nonsingular trace form. Thus a single scalar, the trace of the representing matrix on each inverse, distinguishes all effective generic inverses. On the original torus restore the translation kernel. Each effective value is then repeated exactly by that kernel's size. The effective permutation problem is exactly the permutation problem for the roots of this single polynomial. Here **primitive element** means a generator of a field extension. It does not imply a primitive permutation action.

The theorem allows escape, contracted critical loci and arbitrary ramification. Its proof uses only the displayed gradient structure and standard function-field arguments. No publication priority claim is intended.

## Radial inverse curves

Use any linear direction chart on \(\mathbb P(V)\), writing \(y=s b\) with one coordinate of \(b\) equal to one. The generic fiber of the direction map \(t\mapsto[F(t)]\), initially on \(F\ne0\), is a geometrically integral curve over the rational direction field \(K=\mathbb C(b)\).

Indeed this generic fiber is integral before extending \(K\), by integrality of \(T\). To see that \(K\) is relatively algebraically closed in its function field, take an étale inverse \(t_0\) of zero. Along the generic line \(s b\), the formal inverse through \(t_0\) gives a solution over \(K[[s]]\), by recursive inversion of the nonsingular linear term. At the generic target this embeds the source field into \(K((s))\). The generic inverse algebra is a field, so evaluation at the formal inverse is injective. Now \(K\) is relatively algebraically closed in \(K((s))\). For instance differentiation in \(s\) kills every element algebraic over \(K\) by separability, and its constants are exactly \(K\). Characteristic zero gives geometric integrality. Equivalently, blowing up the étale inverse gives a smooth rational point on the generic radial curve, with tangent directions identified by the differential. The same proof includes rank one, when the direction space is a point.

In particular after extending to an algebraic closure \(\overline K\) of the direction field we still have **one** curve \(C_b\) in the torus. Here we mean the locus \(F=s b,\ s\ne0\), or its closure, ignoring finitely many exceptional points when comparing function fields. The function \(s\) has degree \(m\). The assertion is about the generic direction. Special radial fibers can be reducible.

## Why equal values force a translation

Use logarithmic coordinates on the tangent torus and dual linear coordinates on the target. Let \(t(y)\) be any inverse over a common splitting field and \(H(t)=DF(t)\) in log coordinates. This matrix is the symmetric log Hessian. It is invertible generically. The Euler derivation in the target is \(E=\sum_j y_j\partial_{y_j}\). In vector notation
\[
    \partial_y\Phi(t(y))=H(t)^{-1}y
                        =\frac{E t}{t}.
\]
The first equality uses symmetry in the chain rule. The last vector uses componentwise logarithmic derivatives in a torus basis. The derivations extend uniquely through the finite separable field.

If two inverses have equal potential values, their coordinate ratios are killed by \(E\). In radial coordinates \(E=s\partial_s\), so these ratios are algebraic over \(K\). For example applying \(E\) to the minimal polynomial of a constant in the finite extension of \(K(s)\) shows that every coefficient too is killed by \(E\), by monicity and minimality. Thus over \(\overline K\) the two generic points differ by translation by one fixed element \(c\) of the torus.

This translation acts on the whole curve \(C_b\) and preserves \(s\) there. Indeed the equality holds at its generic point, and both points are on the same integral curve. Translating its closure into itself gives equality by dimension. The automorphism group over \(\overline K(s)\) is finite, of order at most \(m\). Hence \(c\) has finite order, since any translation fixing even one point is the identity. All torsion points are already defined over \(\mathbb C\). Now the equality \(F(ct)=F(t)\) at a general point holds identically over the original complex torus. Laurent coefficient comparison forces \(c^\mu=1\) for every nonzero exponent \(\mu\). These generate \(M\), hence \(c=1\). This proves separation. In fact exactly the same proof rules out two distinct inverse values differing by a complex constant.

## No finite poles, and only linear growth at infinity

Here is a valuation argument for the asserted polynomial degrees. In the splitting field take a place over a target prime divisor, using completions and a uniformizer \(u\). Over a coefficient field in characteristic zero compare orders in
\[
             d\Phi=\sum_j y_j\,d\log t_j .
\]
One may take just the \(du\)-coefficient with residue-field parameters held constant. A log derivative has at worst a simple pole, while the derivative of a Laurent series of negative order has order lower by one. Thus wherever the \(y_j\) are integral, every conjugate value of \(\Phi\) is integral. The norm polynomial consequently has coefficients in the normal affine target ring. At the generic hyperplane at infinity, if the ramification index is \(e\), every \(y_j\) has order at least \(-e\), so every potential value also has order at least \(-e\). The coefficient of \(z^{m-i}\) therefore has polynomial degree at most \(i\). Monicity gives total degree exactly \(m\). Separation and geometric integrality over the direction field prove the irreducibility assertions, including the two-variable version by Gauss's lemma.

There is more information in the leading homogeneous form. On \(y=s b\), write a branch at radial infinity in a fractional-power field with \(t_j\) of leading order \(s^{v_j}\), \(v_j\in\mathbb Q\). The differential equation gives
\[
              \Phi(t(s))=\langle v,b\rangle\,s+o(s).
\]
Indeed \(d\Phi/ds\) has constant term \(\langle v,b\rangle\) and there is no higher growth. Consequently the full top homogeneous form of \(D(y,z)\) is a product of linear factors \(z-\langle v,y\rangle\), counted with the branch multiplicities. Here one works over the generic direction, so the coefficient comparison is polynomial, and the rational order vectors are constants. No face-nondegeneracy assumption is needed.

## Passing to the quotient and to group inverses

In the character setting \(D\) has Weyl-invariant coefficient functions by equivariance. Restricting to the free regular marking, the effective inverse points over a target orbit correspond to the inverse points above one marking. Their character values are unchanged on forgetting the marking and distinguish all \(m\) points. Hence the same polynomial generates the simultaneous quotient extension. Its splitting group over the invariant base can differ from its splitting group over the marked base. Conjugation and the geometrically integral generic adjoint orbit give the effective Lie-base result. Thus every one of these inverse problems admits the actual trace as a field generator on effective points.

The norm can be computed from the generic inverse algebra, for example by the multiplication matrix of the character. This is a general mathematical reduction, with no claim of computational efficiency for large degrees.

## A restriction on symmetries in the self-dual case

Suppose also \(\Phi(t^{-1})=\Phi(t)\). If two inverse values sum to a complex constant, compare their derivatives in the same way. The two points must be related by \(t\mapsto c/t\) with \(c\) constant over \(\overline K\). Inversion itself preserves the radial curve, sending \(s\) to \(-s\). Composing gives a translation by \(c\) or \(c^{-1}\) reversing \(s\). Its square preserves \(s\), so \(c\) has finite order by the same field-degree bound. It is thus a complex constant and the identity \(F(c/t)=F(t)\) holds on the entire torus. Coefficient comparison shows \(c^\mu=-1\) on all nonzero weights. Conversely this condition gives exactly such a pairing, the sum being twice the constant coefficient of \(\Phi\). For an irreducible group character the possible translations are classified in the [deck argument](IRREDUCIBLE_DECK_THEOREM.md). This rules out any extra constant-sum pairs even when the original map is nonfinite. It does not classify arbitrary invariant pairs whose character sums might vary.

## Independent checks

Run the [character and block checker](tools/audit_character_block_trace.py) from this directory.

~~~sh
sage -python tools/audit_character_block_trace.py
~~~

At full-length rational specializations for the three-box hook on \(SL_4\) and the primitive third column on \(Sp_6\), it constructs the complete inverse algebras from the map equations and verifies that the powers of the character give bases of lengths 56 and 48. The latter characteristic polynomial is even, as predicted by the pairing. The same algebras also test the [block trace identities](BLOCK_LOG_TRACE_THEOREM.md).

For \(\operatorname{Sym}^2\) on \(SL_3\) it computes the actual characteristic polynomial at sixteen points on the line of output differences \((s,4s)\) from the last coordinate, in the unnormalized log gradient. Every specialization has degree 12 and is squarefree. Interpolating each coefficient gives the predicted degree bounds already on this larger sample. The top form at \(s=1\) is
\[
                 (z-5/2)^4(z-1)^4(z+7/2)^4 .
\]
This matches the three facet orders independently. On the facet missing coordinate \(i\), the leading value of the quadratic character is half the sum of the active output differences from \(i\) by Euler homogeneity. The [symmetric-power compactification](A_SYMMETRIC_POWER_MONODROMY.md) gives four labels per facet. All checks passed. Finite samples alone would not give the general degree bound or separation theorem.
