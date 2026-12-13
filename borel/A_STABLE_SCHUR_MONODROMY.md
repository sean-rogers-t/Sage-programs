# Every fixed Schur diagram in stable type A

## Theorem

Let \(\lambda\ne\varnothing\) be **any** partition of \(k\) and put
\[
 h=\lambda_1+\ell(\lambda)-1,\qquad n\ge4h+4.
\]
Take the irreducible representation of \(SL_n(\mathbb C)\) of diagram \(\lambda\), or its dual. Write \(d=\gcd(n,k)\). The effective determinant-one torus divides by \(\mu_d\). Let \(M\) denote the geometric degree there of the Springer–Cayley map.

**Stable classification (project deduction).**

1. On the effective inverses, geometric permutation monodromy is \(S_M\).
2. On the individual simply connected inverses it is
\[
 \left\{(c,\sigma)\in(\mathbb Z/d)^M\rtimes S_M:
                    \sum_i c_i\in B\right\},
\]
where \(B\subseteq\mathbb Z/d\) is determined by the norm calculation below.
3. Both descriptions hold on the ordered Cartan, the simultaneous Weyl quotient and the Lie base.
4. On the ordered Cartan the nonconical divisorial branch is nonempty and irreducible. A general point has one ordinary fold in the effective torus and no other ramification or escape.

The theorem is uniform in the diagram, subject to the displayed stable bound. The degree and norm tests below are finite algebra prescriptions. Closed numerical formulas remain separate questions. In particular \(B\) need not vanish, as seen in the [three-box calculation](A_THREE_BOX_HOOK.md). Stronger ranges are available for [hooks](A_HOOK_MONODROMY.md), [rows](A_SYMMETRIC_POWER_MONODROMY.md) and [columns](A_EXTERIOR_GLOBAL.md).

We use the [trace construction](https://arxiv.org/abs/math/0109066), [weight formula](https://arxiv.org/abs/1701.01538), classical Schur identities and the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). The proof below is a research deduction. No publication priority is claimed.

## The zero pole

Write \(x_i\) for determinant-one torus coordinates and \(p_j=\sum_i x_i^j\). Let \(S=s_\lambda\) be the Schur character. As a polynomial in the independent formal power sums over \(\mathbb Q\), it has weighted degree \(k\). Its largest occurring index is the maximal hook length \(h\). Indeed Jacobi–Trudi bounds the indices by \(h\), using \(\sum h_j z^j=\exp(\sum p_j z^j/j)\) for the complete functions. Only the upper right entry can involve \(p_h\), and its cofactor is up to sign the nonzero Schur function obtained by deleting the first row and column. Also \(S_1=\partial S/\partial p_1\) is nonzero. For example the coefficient of \(p_1^k\) is the positive number of standard tableaux divided by \(k!\), by the Frobenius formula.

Define
\[
 P(X)=\sum_{j=1}^h jS_j X^j,\qquad T(X)=XP'(X),\qquad
 B_{ij}=ijS_{ij},\qquad V_{ij}=x_i^j
\]
where subscripts on \(S\) indicate partial derivatives. In the proof the matrix \(B\) is unrelated to the final norm subgroup. With \(\Pi\) subtracting the coordinate average, the log gradient and its full log Hessian are
\[
 F=\Pi(P(x_i))_i,\qquad H=\operatorname{diag}(T(x_i))+VBV^t.
\]
We suppress an invertible scalar trace normalization. On sum-zero log directions the differential uses the restriction of the symmetric form \(H\), projecting the output. Weight differences generate the root lattice since some root acts nontrivially and roots are Weyl conjugate. The common central character is the scalar \(k\)-th power, giving the asserted kernel. The trace form gives an invertible derivative at the identity, so generic finiteness is automatic.

Consider a nonconical branch divisor on the ordered target. By the [logarithmic residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) there is no escape over its general point, so one can use a finite neighborhood there. This follows also from properness of the graph closure after deleting all boundary images and the dimension bound on positive-dimensional fibers over a divisor. For a ramified preimage over a general such target, the restricted Hessian has corank exactly one by generic separability on the corresponding source divisor. Its kernel line is the target conormal since the form is symmetric. Normalize a vector \(v\) on that line below. We can assume the target entries distinct by nonconicality, hence the \(x_i\) distinct.

Set \(\sigma=V^t v\), with \(\sum v_i=0\). The restricted kernel equation is \(Hv=K\mathbf1\). Thus
\[
 T(x_i)v_i=A(x_i),\qquad
 A(X)=K-\sum_{j=1}^h (B\sigma)_j X^j,\qquad
 nK=k\sum_i v_i F_i .                              \tag{1}
\]
The final identity follows by differentiating \(\sum P(x_i)=kS\) in direction \(v\). At a general point of a nonconical hypersurface the radial vector is not tangent. Otherwise its irreducible polynomial would divide its Euler derivative, forcing homogeneity. Consequently \(K\ne0\), and we choose \(K=1\) for the common conormal at **every** ramified inverse. The distinguished feature is
\[
 T(0)=0,\qquad A(0)=1.
\]
No invertibility or generic finiteness assumption on the coefficient map \(p\mapsto P\) is needed.

## Variation at fixed moments

An ordered distinct-coordinate configuration is an étale ordering of the roots of a monic degree-\(n\) polynomial with constant \((-1)^n\). Fixing \(p=(p_1,\ldots,p_h)\) fixes its first \(h\) lower coefficients and no others by Newton identities. We first prove that each relevant critical divisor dominates this parameter space. We then exclude any root of \(T\) among the generic \(x_i\) and prove simple determinant order.

At the general critical point under consideration let \(t=\deg T\ge1\), since \(T=0\) identically would give zero target. Hold fixed the coordinates that are roots of \(T\), at most \(t\) of them. Vary the others, keeping \(p\) and hence \(P,T,B\) fixed. For a dot denoting this variation in configuration, hold \(v\) fixed when computing the derivative of the restricted Hessian form. Direct differentiation gives
\[
 v^t\dot H v
 =\sum_i\big(v_i^2 T'(x_i)-2v_i A'(x_i)\big)\dot x_i
 =-\delta_f\sum_{\mathrm{moving}\ i}\frac{A(x_i)^2}{T(x_i)}.       \tag{2}
\]
On the right \(\delta_f\) differentiates only the roots of their monic coordinate polynomial \(f\), freezing \(A,T\) at initial values. The first equality differentiates \(VBV^t\) in its two occurrences of \(V\). The second uses (1) only at the initial point. Thus no assumption that the variation remains critical is being made.

We can choose this variation with (2) nonzero. To see this, fix also the power sums of the moving roots through degree \(2h-t\). This includes the required moments and fixes the sum of the polynomial part of \(A^2/T\). The proper fraction part contributes minus the sum of residues of \((A^2/T)(f'/f)dX\) at roots of \(T\), by the residue theorem after subtracting the polynomial part. The two polynomials \(f,T\) have no common roots. At a root of \(T\) of multiplicity \(s\) we can vary the jet of \(f'/f\) through order \(s-1\) arbitrarily by prescribing \(f\) through order \(s\), keeping its nonzero value fixed. These variations are simultaneous by Hermite interpolation. Indeed \(f\) has degree at least \(n-t\), and after fixing its leading and first \(2h-t\) lower coefficients we may vary terms through degree at least \(n-2h-1\). Jet lengths sum to at most \(2t\). The constant term is preserved since zero is one of the prescribed roots of \(T\). At zero the fraction \(A^2/T\) has a genuine pole by normalization. Thus varying its corresponding dual jet gives the required nonzero derivative.

There is also a single explicit variation. Write \(T=X^s U\) with \(U(0)\ne0\), and take \(\delta f=X^s U^2\). Its degree is \(2t-s\), so the same coefficient bound applies. This preserves the needed jets at every nonzero pole. At zero,
\(\delta(f'/f)=(\delta f/f)'\)
starts with \(sU(0)^2 X^{s-1}/f(0)\). The residue has the opposite sign to the root-sum derivative, giving the identity
\[
               v^t\dot H v = s A(0)^2 U(0)/f(0)\ne0 .          \tag{3}
\]

At corank one, (2) computes the derivative of the restricted determinant up to a nonzero factor, by the adjugate formula. Three consequences follow.

* The determinant vanishes simply. In a finite neighborhood this gives an ordinary fold generically on the critical divisor by separability and the characteristic-zero ramification index formula.
* If the divisor were over a proper moment locus, its general fiber would have to fill the remaining free coefficient space up to root ordering, by the constant dimension \(n-h-1\) of moment fibers on the distinct-coordinate open. Equivalently its general tangent space would contain every moment-preserving direction. This contradicts (2).
* At general \(p\), fixing two distinct roots of \(T\) among the coordinates costs two conditions on their polynomial, impossible on a divisor. Even a single fixed root would force the whole remaining coefficient space up to ordering by dimension, and (2) keeps that root fixed. This too is impossible. The argument allows multiple roots of \(T\), since for fixed parameters they are still finitely many choices of values.

Thus we can henceforth use general \(p\), \(\deg T=h\), and all \(T(x_i)\ne0\). In particular \(P'(0)\ne0\).

Every individual \(x_i\) is transcendental over the parameters \(p,A\) at the general point of its critical component. Indeed replace the full monic coordinate polynomial \(f\) by \(f+cT^2\). This fixes the prescribed leading coefficients and constant. It preserves all the sums of \(X^j A/T\) over the roots for \(0\le j\le h\), by the same residue computation and the bound \(h\) on polynomial part degrees. Thus (1) continues to hold with the same \(A\) by using \(v_i=A(x_i)/T(x_i)\) at the varying roots. Every root moves, with derivative \(-T(x_i)^2/f'(x_i)\ne0\). Through a general smooth point this variation remains on its determinant component, proving the assertion.

## Comparing all critical points above the same value

The rational parametrization
\[
             X\longmapsto (P(X),\,A(X)/T(X))                    \tag{4}
\]
is birational onto its image. Here is a proof that allows arbitrary cancellations away from zero. Map the projective parameter line to the smooth projective normalization of the image. At zero the first function is unramified and the second has a simple pole, so the map to the normalization is unramified there and the two image functions have the same respective properties at its image. Any other point over that image is finite because \(P\) has its pole at infinity. If its ramification index over the normalization were \(e\), then \(P\) there would have index \(e\) and \(A/T\) a pole of order \(e\). At any **nonzero** finite point, however, \(XP'\) vanishes to order only \(e-1\). This is impossible. The singleton unramified fiber proves birationality. The argument also singles out zero intrinsically on the parametrization, as the unique pole of the second function with first function unramified.

Now take two critical inverses over the general branch point, using tildes for the second. The \(n\) pairs \((P(x_i),v_i)\) belong both to (4) and to its tilde version with a common translation in the first output, accounting for the two coordinate averages. The second coordinates agree without any scaling thanks to (1). If the curves differ, their intersections are algebraic over the combined parameter field of transcendence degree at most
\[
 h+h+h+h+1=4h+1
\]
from the two \(p\)'s, the two normalized \(A\)'s and the translation. This would bound the transcendence degree of the whole target by the same number, contradicting \(n-2>4h+1\).

The curves therefore coincide. The resulting Möbius change of parameter preserves infinity by the pole of the first function and zero by the intrinsic test just proved. It is \(X\mapsto\zeta X\), and the translation vanishes. Every coordinate matches this change. Indeed the exceptional source parameters of each birational parametrization form a finite set algebraic over its **own** coefficients, unaffected by translation of the image. They cannot include any of the generic coordinates by the variation just proved. Hence \(\tilde x_i=\zeta x_i\) for all \(i\). The determinant gives \(\zeta^n=1\), and homogeneity of the original degree-\(k\) map gives \(\zeta^k=1\). We have recovered the same effective point.

## Why the nonconical branch is irreducible

We include this strengthening separately. The single-fold result already suffices for the group.

At general \(p\), use the full monic \(f\) and the linear functional
\[
 \mathcal L_f(W)=\sum_i W(x_i)/T(x_i),\qquad \deg W\le2h.
\]
Its polynomial part is controlled by the prescribed moments as above. The variable data are precisely contributions from log-derivative jets at the poles. At zero, now a simple root of \(T\), the contribution is
\[
 -\frac{W(0)}{T'(0)}u,\qquad u=f'(0)/f(0).
\]
Other jet data and extra free coefficients of \(f\) can be held fixed while varying \(u\). These data form an irreducible parameter space even as \(p\) varies. For precision, work over the function field of the moment space and list the distinct roots after passing to an algebraic closure. For a root of multiplicity \(s\), use its nonzero value of \(f\) (fixed at zero's prescribed constant when the root is zero) and its \(s\) log-derivative jet entries. The change from ordinary jets is invertible triangularly, and interpolation leaves the other coefficients free. This gives a product of tori and affine spaces before the extra open conditions. The coordinate \(u\) is distinguished without ordering roots.

Use unknowns \(K,\sigma_1,\ldots,\sigma_h\), and write \(A=K-\sum(B\sigma)_j X^j\). The linear equations
\[
 \mathcal L_f(A)=0,\qquad
 \sigma_j=\mathcal L_f(X^j A)\quad (1\le j\le h)
\]
test the restricted determinant. Their determinant equals that restricted determinant times a unit wherever all \(T(x_i)\ne0\). Indeed take the square system
\[
 \operatorname{diag}(T(x_i))v+VB\sigma-K\mathbf1=0,\quad
 \mathbf1^t v=0,\quad \sigma=V^t v .
\]
Eliminating \(v\) gives the displayed smaller system. Eliminating \(\sigma\) and the constant direction gives the restricted Hessian, proving the identity on schemes. In the smaller system \(u\) occurs in just one entry, the coefficient of \(K\) in the first equation. Its determinant is affine linear in \(u\), and the derivative there is nonzero at every general nonconical critical point by (2) with this precise jet variation. Thus the unordered critical points under consideration lie on one irreducible graph over the other jet data. In particular over general \(p\) the graph is geometrically irreducible. Conditions such as distinct coordinate roots may delete proper subsets.

Ordering \(f\) does not split this graph. Over an algebraic closure of the general parameter field take a squarefree member \(f_0\) of the graph. The pencil
\[
 f_0+T^2(c+eX)
\]
preserves all constrained jets, lower moments and the constant, since \(2h+1\le n-h-1\). On its simple-root open it has geometric permutation group \(S_n\). Indeed any two distinct roots determine \(c,e\) uniquely off the poles, so the ordered-pair incidence is irreducible. A double root corresponds to a line tangent to \(g=-f_0/T^2\), a rational function with \(g''\not\equiv0\). At general tangency parameter \(\xi\), the parameter curve \((c,e)=(g-\xi g',g')\) has tangent \(g''(-\xi,1)\), which recovers \(\xi\). Thus the general tangent has exactly one ordinary double contact, yielding a transposition. This proves full symmetry by double transitivity. These arguments over general parameters can equally be made in complex slices. Irreducibility of the ordering cover follows since its restriction to this pencil already connects all orderings (and every component of a finite étale cover dominates the base). Consequently all nonconical critical divisors come from the same component, proving irreducibility of their image closure.

## Groups, degrees and scope

There must be a nonconical branch. Apply the [local section argument](CONICAL_INERTIA_THEOREM.md) if necessary after a nontrivial connected torus isogeny. The identity still maps to zero with invertible derivative, and the lifted degree exceeds one. Since nonconical escape is impossible and the isogeny is étale, this supplies a branch already on effective points. Applying the same argument to the effective map, conjugates of nonconical meridians generate a transitive subgroup. Each is a single transposition, proving the symmetric group. On a connected lift they are matching swaps, yielding the sum-zero shift group together with every block permutation. Thus all that remains is the image of the total shift homomorphism.

For an exact prescription use the effective generic inverse algebra over the rational function field of the target. The full algebra is given by the \(n-1\) independent prescribed differences of \(P(x_i)\), with \(\prod x_i=1\), using the actual power sums of the variables. Its dimension is \(dM\). The effective algebra is its \(\mu_d\)-invariant part of dimension \(M\). By the [rotation formula](GENERAL_ROTATION_FORMULA.md), take field norms of a basis of effective torus characters and their orders along irreducible target hypersurfaces. These order vectors are cocharacters. Their classes modulo the simply connected cocharacter lattice generate exactly \(B\subseteq\mu_d\cong\mathbb Z/d\). Equivalently the calculation describes all extra total shifts beyond those generated by nonconical meridians.

No extra total is introduced by forgetting the Weyl marking, by the unchanged-coordinate argument in the [hook note](A_HOOK_MONODROMY.md). That argument uses only type A, the norm valuation theorem, and central translations. Weyl transformations also fix every central shift. Finally the Lie-base inverse group follows from the usual equivariant reduction to the simultaneous quotient, since a regular semisimple target forces every inverse into its centralizer torus and the generic adjoint orbit is geometrically integral.

The proof determines the nonconical part without assuming global finiteness, a reduced determinant on every cone, or uniqueness of all folds over special values. It covers every fixed partition eventually as rank grows. It leaves diagrams growing too quickly with rank, sharper thresholds, and the general closed degree and total-shift problems open.

## Internal checks

The [hook proof](A_HOOK_MONODROMY.md) establishes the overlapping result by a different loss count using finite coefficient fibers. The zero-pole identity removes that restriction. One can check it also in the smaller determinant system. Varying \(u\) changes only the first entry by \(-1/T'(0)\). Symmetry of the original restricted Hessian gives the same linear nonvanishing test after Schur elimination, since both right and left kernel coordinates paired with the constant direction are nonzero by (1).

Run the [direct test](tools/audit_stable_schur.py) from this directory.

~~~sh
sage -python tools/audit_stable_schur.py
~~~

It uses the first nonhook diagram \((2,2)\) for \(SL_{16}\), generating 3620 distinct weights independently in the Weyl character ring. Modulo \(65537\) it finds a simple sectional critical point with nonzero radial pairing and kernel cubic. The full weight sums check the target and kernel against the power-sum formulas. It then computes the third derivative directly from the weights in two kernel directions and the remaining direction given by the actual root velocities. The result is \(54304\) for \(\delta f=T^2/X\), exactly (3), and zero for \(\delta f=T^2\). Both directions preserve the required low moments and move every root. The test passed. Simplicity permits lifting the witness to characteristic zero. This tests the formulas at one ordinary point. The all-divisor result, including repeated poles and special moments, rests on the argument above.
