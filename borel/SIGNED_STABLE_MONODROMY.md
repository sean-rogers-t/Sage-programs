# Signed classical groups in stable rank

## Result on effective inverses

Fix \(k\ge2\). For now assume \(n\ge\max(3k,4k-3)\). Take the simple simply connected group of type \(B_n,C_n,D_n\). The following covers two infinite sequences of irreducibles per type.

* Use highest weight \(k\omega_1\), the symmetric power of the defining symplectic representation or the traceless symmetric power of the orthogonal vector representation.
* Alternatively use \(\omega_k\), the primitive exterior representation in type C or the exterior power of the orthogonal vector representation in the range here.

Over the ordered Cartan let \(m\) be the effective degree of the Springer–Cayley map. Write \(A_p(C)=\ker(C^p\to C)\) for an abelian sum-zero group.

1. In type B for all \(k\), and in C and D for even \(k\), the effective group is \(S_m\). With the simply connected torus restored the group is \(A_m(C)\rtimes S_m\), for the translation kernel \(C\). In B this kernel has order two. In C and D for even \(k\) it is the entire center.
2. In C and D for odd \(k\), the effective inverses occur in \(p=m/2\) pairs by \(J(t)=-1/t\) in vector torus coordinates. Their group is \(A_p(\mathbb Z/2)\rtimes S_p\). Type C already uses the simply connected torus. Type D has an additional spin lift discussed separately.

The stable bound is sufficient. No optimality is claimed. The results below concern every nonconical branch divisor, allowing arbitrary conical ramification and nonproperness. They require no hypothesis of a generic choice of coefficients. We use the usual highest-weight identifications of symmetric and exterior tensors in the displayed range, the [trace construction](https://arxiv.org/abs/math/0109066), [torus formula](https://arxiv.org/abs/1701.01538), and the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). The main deduction is a signed interpolation and normal comparison, adapting the [type A exterior argument](A_EXTERIOR_MONODROMY.md).

## A single generating function

On the vector torus write \(x_i=t_i+t_i^{-1},\ y_i=t_i-t_i^{-1}\). Thus \(y_i^2=x_i^2-4\). Use \(\kappa=1\) for symmetric and \(\kappa=-1\) for exterior tensors. Then \(\chi=[z^k]H\), where
\[
 H(z)=\sum_{j\ge0} h_j z^j
 =B(z)\prod_i(1-\kappa x_i z+z^2)^{-\kappa}.
\]
In order \(B_n,C_n,D_n\), the factors \(B(z)\) are \(1+z,1,1-z^2\) in the symmetric case and \(1+z,1-z^2,1\) in the exterior case. These follow by removing the trace (or contraction) two degrees below and including the extra eigenvalue one for the odd orthogonal vector. Set
\[
 Q_j(X)=[z^j]\frac{H(z)}{1-\kappa X z+z^2},\quad Q=Q_{k-1},\quad
 T=XQ+(X^2-4)Q',\quad Y=(X^2-4)Q^2 .
\]
The logarithmic gradient is \(F_i=y_i Q(x_i)\). The \(Q_j\) are triangular of degree \(j\), leading coefficient \(\kappa^j\). Fixing \(h_1,\ldots,h_{k-1}\) is equivalent to fixing the first \(k-1\) power sums of the \(x_i\), by expanding \(\log H\), and equivalent to fixing \(Q\) with prescribed leading coefficient. The ordered target here uses \(F\) before trace normalization.

Effective lattices follow from root differences and the central character. In B it is \(\mathbb Z^n\). In C and D it is the even-sum lattice for even \(k\), otherwise \(\mathbb Z^n\). Thus the vector torus represents effective inverses up to simultaneous negation for even \(k\) in C and D. For odd \(k\) in these two types, \(J\) preserves \(F\) by the even generating prefactor and inversion symmetry.

## Kernel incidence off a conical set

Delete the hyperplanes \(F_i=0,\ F_i=\pm F_j\). Then \(x_i\) are distinct, \(y_i Q(x_i)\ne0\) and passing from the \(t_i\) to the \(x_i\) is étale. For a projective logarithmic kernel vector \([v]\) set \(\ell(U)=\sum_i v_i y_i U(x_i)\). Variation in direction \(v\) gives
\[
 \dot h_j=\ell(Q_{j-1}),\qquad
 A(X)=-\dot Q(X)\quad\text{(coefficient variation)},\qquad
 v_iT(x_i)=y_i A(x_i).
\]
The last equations are exactly the kernel equations. The polynomial \(A\) of degree at most \(k-2\) encodes the moments \(\ell(1),\ldots,\ell(X^{k-2})\) bijectively by triangularity, for fixed \(Q\).

We will show that on **each** component above a critical divisor in this open, the parameters \(Q,[A]\) are general, the determinant vanishes simply, and each \(x_i\) is transcendental over the parameter field. All dimension assertions below allow finite choices of coordinate orders and of the \(y_i\).

If \(A=0\), a nonzero kernel vector is supported at roots of \(T\). The \(k-1\) vanishing moments force at least \(k\) such coordinates, by Vandermonde. These are fixed up to finite choice given \(Q\), and the vector is projectively unique. The remaining coordinates have their first \(k-1\) sums prescribed. The monic polynomial on them therefore leaves dimension at most
\((k-1)+(n-k)-(k-1)=n-k<n-1\).

Otherwise the parameters have dimension \(2k-3\). Normalize one nonzero coefficient of \(A\). Define
\[
 R=\frac{(X^2-4)A}{T},\qquad
 l=\deg\gcd((X^2-4)A,T),\qquad b=k-l.
\]
The parameters on the stratum of loss \(l\) have codimension at least \(l\). Indeed each of the \(e\) common factors supplied by \(X^2-4\) costs one independent condition \(Q(\pm2)=0\). Both are impossible for \(k=2\), and independent for \(k\ge3\). For fixed \(Q\), divisibility of \(A\) by a selected remaining divisor of degree \(l-e\) costs another \(l-e\), including multiplicities. There are only finitely many such divisors.

Let \(h\le l\) coordinates be roots of \(T\), hence common roots with \(A\). Fix them and temporarily their \(h\) vector entries. Let \(f\) be the monic polynomial on the other \(n-h\) coordinates. Its first \(k-1\) coefficients below the leading coefficient are fixed and there are \(n-h-k+1\) free coefficients. At its roots \(v_i y_i=R(x_i)\). The remaining moment conditions impose exactly \(\min(k-1,b)\) independent conditions when consistent. Here is the interpolation argument.

For any test polynomial \(U\) of degree at most \(k-2\), the polynomial part of \(UR\) has degree at most \(k-2\) and hence a known sum over the roots of \(f\). The proper fraction part contributes the negative of the sum of the residues of
\[
 UR\, (f'/f)\,dX
\]
at the finite poles of \(R\), by the residue theorem applied after subtracting the polynomial part from \(UR\). These poles are disjoint from \(f=0\). At a pole of order \(s\), the jet of \(f'/f\) through order \(s-1\) is free on prescribing the jet of \(f\) through order \(s\) with its value nonzero. All these prescriptions are simultaneous by interpolation, since they cost at most \(2b\le n-h-k+1\). In jet coordinates the residue pairing with \(U\) is nondegenerate modulo the reduced **denominator after cancellation, retaining its multiplicities**. Locally this is extraction of the coefficient of degree \(s-1\) after multiplication by a unit. The rank on the indicated test polynomials is therefore \(\min(k-1,b)\), also scheme-theoretically. Further open conditions on \(f\) can discard solutions without increasing dimension.

Restoring the \(h\) free entries, the dimension is at most
\[
 (2k-3-l)+h+n-h-k+1-\min(k-1,k-l).
\]
This is \(n-1\) for \(l=0\), at most \(n-2\) otherwise. On the loss-free stratum the same calculation excludes every proper closed condition on the parameters at a divisorial component. It also shows generic smoothness of the kernel incidence there, since actual local equations solve for independent jet coordinates, with the parameter-to-moment and parameter-to-leading-coefficient changes invertible. Ordering distinct roots and lifting to the vector torus are étale. No component over a critical divisor can have positive-dimensional generic projective kernel since the total dimension is at most \(n-1\). At corank one elimination using an invertible minor identifies the projective kernel incidence locally with the **determinant scheme**. Thus the determinant is reduced there.

Finally \(f+cT^2\) is an allowed variation for arbitrary small \(c\) at general parameters. Here \(T\) has simple roots (clear by varying \(Q\), or take \(Q\) with distinct real roots in \((-2,2)\) and use Rolle on \(Y\)). The variation preserves all required jets and leading coefficients, since \(2k\le n-k\). No root of \(f\) stays fixed. Thus on each such component each individual \(x_i\) is transcendental over the parameters.

## Recovering the critical point from its target and normal

At a general point of any nonconical divisorial branch, there is no escape, by the [hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Equivalently use the normalization over the target. At geometric generic divisorial points all torus characters are units there, so it maps back into the torus by those coordinates. The map is locally finite over a general branch point. One may also see this by closing the graph in a projective torus compactification. Positive-dimensional torus fibers over a divisor would violate the dimension bound for a proper closed inverse image. Generic separability on the critical divisor and the simple determinant therefore give ordinary folds. The kernel of the logarithmic Hessian is also its cokernel normal under the coordinate pairing, by symmetry. Thus all critical inverses above this target have the **same** \([v]\).

Compare two such inverses using tildes for the second. Choose representatives to make their normals equal. On every coordinate we know the same two numbers
\[
 (F_i^2,v_i/F_i)
   = \left(Y(x_i),\,\frac{A(x_i)}{T(x_i)Q(x_i)}\right).
\]
They lie on the rational plane curves given by the two parameter sets. The curves must coincide. Otherwise the common coordinate pairs would be algebraic over the two sets of parameters and one relative nonzero scale for the normals, of combined transcendence degree at most \(4k-5\). This contradicts the target dimension \(n-1>4k-5\). In this count the first representative is normalized on a coefficient of \(A\). The common coordinate pairs determine the target up to finite choices.

Each parametrization is birational. Its two coordinate degrees \(2k,2k-1\) are coprime for general parameters and both must be divisible by the generic mapping degree onto the image. Thus the parameter change is Möbius. It fixes infinity as the unique pole of the first function. Its odd-order finite zeros are exactly \(2,-2\), so the change is \(X\mapsto\eta X,\ \eta=\pm1\). Equality of first functions and the prescribed leading coefficient give
\[
 \widetilde Q(\eta X)=\eta^{k-1}Q(X).
\]
Every individual pair of coordinates matches this parameter change. Indeed an exceptional point for the birational parametrization is algebraic over its own parameters, whereas each \(x_i\) and each \(\tilde x_i\) is transcendental over its own. We get
\[
 \tilde x_i=\eta x_i,\qquad \tilde y_i=\eta^{k-1}y_i .
\]
In B the coefficient of degree \(k-2\) of \(Q\) is \(\kappa^{k-2}h_1\), and \(h_1=1+\sum x_i\). Negating all \(x_i\) cannot negate \(h_1\), so only equality occurs. In C and D the sign \(-1\) gives simultaneous negation of \(t_i\) for even \(k\), already a translation kernel element, and \(J\) for odd \(k\). Conversely these symmetries preserve the map and folds. This proves that every nonconical branch value in general position carries just one free orbit of folds under the displayed deck transformations.

## Group conclusion and degree as an exact finite algebra

Apply the conical theorem to the simply connected inverses, using the translations in the unpaired case, and to effective inverses with \(J\) in the paired case. In each application the indicated deck group is nontrivial and abelian. The sheet count exceeds one, so a nonconical branch exists and we necessarily have at least two deck orbits. The matching theorem gives every block permutation and all sum-zero shifts. In the unpaired case inversion symmetry makes the sheet product constant, excluding any further ordered total. In the paired case even sign follows from the divisorial argument for \(J\), including escape. This proves both assertions without presupposing properness.

There is a direct degree algorithm even without a closed expression. Over \(K=\mathbb Q(b_1,\ldots,b_n)\) take indeterminates \(x_i\), compute \(Q\) as above, and form
\[
 K[x_1,\ldots,x_n]/(Y(x_i)-b_i^2:1\le i\le n).
\]
Its finite dimension equals the degree on the vector torus. Indeed all \(Q(x_i)\) are units by the equations, \(y_i=b_i/Q(x_i)\), and \(t_i=(x_i+y_i)/2\) give mutually inverse scheme maps to the generic vector fiber. Generic finiteness follows from the invertible trace differential at the identity, independently of the kernel incidence proof. Divide by two exactly for C and D with even \(k\) to obtain \(m\). This algebra is a specification of the degree and can become expensive. The proof above determines the group uniformly in that degree.

For odd \(k\) in D, choose a lift of the scalar minus sign to the simply connected center and compose with inversion to lift \(J\). It is an involution commuting with the spin translation of order two. The same theorem on the simply connected points yields all sum-zero shifts of this four-element group above the \(p\) pairs. The total in the \(J\) coordinate vanishes. The possible extra spin total and change on forgetting the marking require a further calculation. The present normal comparison alone does not settle them.

## What was needed

The signed moments control the entire divisorial critical locus outside central hyperplanes. The proof does not assert that the determinant is globally irreducible, that it is reduced on the removed hyperplanes, or that the degree is the polytope volume. Even a conical branch with many simultaneous folds causes no gap in the transitivity argument. The new class covered by the method includes arbitrary fixed symmetric and exterior tensor degree in sufficiently large classical rank. Further Schur functors require a different moment calculation when the coefficient-variation map loses rank.
