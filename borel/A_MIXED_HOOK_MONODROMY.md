# Stable mixed type A characters with a hook and a dual vector

The all-diagram [polynomial theorem](A_STABLE_SCHUR_MONODROMY.md) fixes a diagram and allows the rank to grow. It does not cover a fixed weight label near each end of the Dynkin diagram. Here is a family with exactly that behavior, together with a criterion useful for other Laurent characters.

## Theorem

Let \(\lambda=(a+1,1^b)\) with \(a,b\ge0\), \(k=a+b+1\ge2\). Suppose \(n\ge4k+8\). Take the irreducible representation of \(SL_n\) corresponding to the dominant Laurent weight
\[
 (\lambda_1,\ldots,\lambda_{\ell},0,\ldots,0,-1)
\]
or its dual. Thus the labels are those of the hook plus \(\omega_{n-1}\), or the reversed labels. Put \(d=\gcd(n,k-1)\). Work over \(\mathbb C\) and denote by \(M\) the effective degree of the Springer–Cayley map.

**Project deduction.** The effective inverse group is \(S_M\). On the simply connected inverse points the group is
\[
 \{(c,\sigma)\in(\mathbb Z/d)^M\rtimes S_M:
                       \sum_i c_i\in B\},
\]
where \(B\) is the [norm subgroup](GENERAL_ROTATION_FORMULA.md). Both groups apply on the ordered Cartan, the simultaneous Weyl quotient and the Lie base. Every nonconical branch component has a single ordinary effective fold over a general value. The bound is sufficient, with no optimality claim. Closed formulas for \(M\) and \(B\) are not asserted.

We use the [trace construction](https://arxiv.org/abs/math/0109066), the [weight formula](https://arxiv.org/abs/1701.01538), Pieri, and the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). No priority claim is intended.

## Laurent gradient and moment parameters

Use determinant-one coordinates \(x_i\), power sums \(p_j=\sum x_i^j\) and \(u=p_{-1}\). Put \(f=s_\lambda\), \(w=f\), and use subscripts for partials in the power sums. The mixed character is
\[
 S=u f-f_1.
\]
Indeed tensoring with the dual vector gives the indicated mixed weight and all diagrams obtained by deleting one removable box, once each by Pieri. The latter sum is \(\partial f/\partial p_1\) by the adjoint Pieri identity. Equivalently one may twist the tensor product by the determinant and use the exterior power of index \(n-1\). The Laurent degree is \(k-1\). Weight differences generate the root lattice by a nontrivial root action and Weyl conjugation. Thus the effective torus divides by \(\mu_d\).

For any power-sum polynomial \(g\) use \(P_g(X)=\sum j g_j X^j,\ T_g=XP_g'\), with \(j\) including the negative indices present. Set
\[
 P=P_S=uP_f-P_{f_1}-w/X,\qquad
 T=T_S=uT_f-T_{f_1}+w/X .
\]
The target is \(F=\Pi(P(x_i))\) where \(\Pi\) centers the vector and we absorb an invertible scalar. We will use the following hook properties, also valid for a row or column. Write \(m=\max(a,b),\ c=(-1)^b\).

* \(P_f=cX^k+\sum_{j=1}^m q_jX^j\), where the \(q_j\) depend only on \(p_1,\ldots,p_m\) and give a dominant map in those variables. Indeed \(P_f/X\) is the product of the two hook factors in the [hook theorem](A_HOOK_MONODROMY.md), with a factor one allowed. Recover the longer factor up to finite choice and then the first \(m\) moments. In particular \(w=f\) replaces \(p_k\) as an independent parameter since \(f_k=c/k\).
* \(\partial_1 q_m\) is generically nonzero. In the two-factor formula the first truncated convolution gives \(q_m=e_{b+1}\) if \(a>b\), \(-c h_{a+1}\) if \(a<b\), and \(e_{a+1}-c h_{a+1}\) if \(a=b\). Differentiation in \(p_1\) lowers the respective indices by one. In the equal case the result cannot cancel, by the sign for \(a=1\) or by distinctness of the two symmetric functions for \(a\ge2\).
* With \(u\) general, the coefficients \(u q_j-\partial_1 q_j\) again give a dominant map in the first \(m\) moments. Its Jacobian has leading term in \(u\) given by the generically nonzero original Jacobian times \(u^m\).

In particular for general moments \(XT\) has nonzero constant and leading coefficient and has only simple roots, since \(w\) is an independent constant term. More generally the terms of \(T\) have indices in \(\{-1,1,\ldots,m,k\}\).

## A criterion for excluding nongeneral moments

Take a general point above a nonconical branch divisor. As in the [polynomial proof](A_STABLE_SCHUR_MONODROMY.md), there is a finite neighborhood by absence of nonconical escape, the coordinates are distinct, and the restricted log Hessian has corank one by separability. The kernel vector \(v\) is its common target conormal. In the same proof's notation, now with powers \(-1,1,\ldots,k\), we have
\[
 H=\operatorname{diag}(T(x_i))+VBV^t,\quad
 V_{ij}=x_i^j,\quad B_{jl}=jl S_{jl},
\]
where the letter \(B\) locally denotes a matrix. Equation (1) there becomes
\[
 v_i T(x_i)=A(x_i),\quad A=K-\dot P,\qquad
 nK=(k-1)\sum_i v_i F_i .
\]
The dot on \(P\) means coefficient variation in logarithmic direction \(v\). Normalize \(K=1\) by nonconicality. The allowed indices of \(A\) are those of \(T\) together with zero. Its constant coefficient is one.

A vertical divisor means a divisor over a proper locus of the moment space \(p_1,\ldots,p_k,u\). These parameters prescribe exactly the \(k\) top coefficients below the leading term and the linear coefficient of the monic root polynomial, by Newton and the fixed product. Passing between remaining coefficients and an ordering of distinct roots is étale. Hence a vertical divisor lies over a moment divisor and includes general remaining coefficients up to ordering. In particular no coordinate is a root of \(T\) there. The case \(T\equiv0\) is excluded by the target. At general moments, a divisorial configuration has at most one coordinate pinned to a root of \(T\), by independent evaluation conditions, and if one is pinned then the others are again general subject to that.

Hold the moments and any pinned coordinate fixed. As in the polynomial proof, for a variation \(\delta\) the restricted determinant derivative is proportional with nonzero multiplier to
\[
 v^t(\delta H)v
 =-\delta_{\rm roots}\sum_{\text{unpinned }i}\frac{A(x_i)^2}{T(x_i)} ,
\]
where the right side freezes the polynomial coefficients at their initial values. This follows directly by differentiating the diagonal term and the two occurrences of \(V\). For a vertical or pinned divisor it must vanish for every such variation, since these are tangential directions at its general point.

Here is the resulting test. Vanishing for all those variations implies
\[
 Z=A^2/T \ \in\ \operatorname{span}\{X^{-1},1,X,\ldots,X^k\}.       \tag{*}
\]
Indeed write \(g\) for the monic polynomial on unpinned roots. The rational function \(Z\) has polynomial part of degree at most \(2k+1\) and denominator dividing \(X(XT)\). By the residue formula for root sums, all principal parts at finite nonzero poles are detected by freely varying the corresponding jets of \(g'/g\). At zero only the value of \(g'/g\) is fixed by the negative moment, so a simple pole alone is allowed. At infinity all power sums above \(k\) through degree \(2k+1\) can also be varied independently. For clarity, prescribe these first \(2k+1\) top coefficients, and jets through multiplicity at roots of \(X(XT)\), including zero. The summed jet lengths are at most \(2(k+2)\), and these data include the fixed constant and linear coefficient. Since \(\deg g\ge n-1\), Hermite interpolation on its remaining low coefficients is available. The jets of \(g'/g\) vary triangularly from those of \(g\) with values kept nonzero. Distinct-root and nonvanishing conditions are open. This proves the test.

At general moments \(T\) has \(k+1\) distinct nonzero roots. Condition (*) forces \(A\) to vanish at all of them, including any pinned root where it already vanishes by the kernel equation. Thus \(A\) is proportional to \(T\), contradicting its constant coefficient. This rules out pinned divisors and also proves simple determinant order over general moments. We must still exclude vertical divisors.

## The vertical cases

**First suppose \(w=0\) generically on the moment divisor.** The polynomial \(T\) then has degree \(k\), a simple root at zero, and distinct nonzero remaining roots. Indeed the lower coefficients are general by dominance and taking just a nonzero linear term besides the leading term already gives simplicity. Condition (*) forbids a negative term in \(A\), since otherwise \(Z\) would have a triple pole at zero. At the other roots \(A\) must vanish. Thus
\(A/T=c_0+c_1/X\) with \(c_1\ne0\), and \(v_i=c_0+c_1/x_i\).
The missing coefficient of \(X^{-1}\) in \(A\) says \(\dot w=0\). But
\[
 \dot w=\sum_i v_i P_f(x_i)=c_0 k w+c_1\sum_i\partial_{x_i}f .
\]
The last sum is a nonzero polynomial in the moments through \(k-1\), by positivity at the identity and its degree. These moments are general even on \(w=0\), a contradiction.

**Next suppose \(u=0\).** Now \(T\) has highest exponent \(m\) by \(\partial_1 q_m\ne0\), lowest exponent \(-1\), and only simple nonzero roots by the free constant \(w\) in \(XT\). If \(A\) had a degree \(k\) term, \(Z\) would grow with degree \(2k-m>k\). Thus its exponents are confined to \([-1,m]\). Vanishing on all the roots again forces proportionality, impossible.

**Finally suppose \(uw\ne0\).** Unless \(XT\) has a repeated root the same proportionality argument applies. Write
\[
 XT=W(X)+w,\qquad
 W(X)=cku X^{k+1}+\sum_{j=1}^m j(uq_j-\partial_1 q_j) X^{j+1}.
\]
For fixed parameters other than \(w\), only finitely many \(w\)'s can give repetitions. Hence on any such moment divisor the parameters other than \(w\) are general. In particular so are the indicated lower coefficients of \(W\), for general \(u\).

Except for \(k=3,m=1\), the nonzero critical points of this general \(W\) are simple with distinct nonzero values. To see it, first retain just the leading and quadratic terms. Its nonzero critical points are simple and the values are proportional to their squares. The only possible coincidences are opposite pairs. If these occur and \(m\ge2\), a cubic perturbation separates each pair by its first derivative in the perturbation parameter. For \(m=1\) the only other case is \(k=2\), with a single nonzero critical point.

In the exception \(k=3,m=1\), \(W\) is even quartic, so a nonzero repeated-root level gives two double roots \(r,-r\). Condition (*) forces \(A\) to vanish at both. But \(A\) consists of its constant one plus odd Laurent terms, excluding this possibility.

In all other cases \(XT\) has one double root \(r\ne0\) and all others simple. Condition (*) forces vanishing of \(A\) at every root, hence
\[
 A/T=c_0+c_1/(X-r),\qquad c_1\ne0 .
\]
If \(m<k-1\) this gives a forbidden term of degree \(k-1\) in \(A\). Thus only a row or column remains.

For these shapes fix the moments on the divisor and vary the configuration. Since \(A\) has constant term one and \(T\) has none, \(c_1\) is determined by \(T,r\) and is fixed. In contrast \(c_0\) varies, since
\[
 n c_0=-c_1 D,\qquad D=\sum_i1/(x_i-r)
\]
by \(\sum v_i=0\), and this log-derivative value varies freely. Compare the degree \(k\) coefficient of \(A\) with that of \(K-\dot P\). Since the leading coefficient of \(P\) is \(cu\), the identity reads
\[
 c_0 ku=\sum_i v_i/x_i=c_0 u+\frac{c_1}{r}(D-u).
\]
Comparing varying parts forces \(r=-n/((k-1)u)\). This cannot be a critical point of \(W\) identically in the general parameters. Put \(C=-n/(k-1)\), substitute \(r=C/u\) in \(W'\), and compare the leading pole as \(u\to0\) with the other moments fixed. The coefficient of \(u^{1-k}\) is
\[
 k C^{k-1}\big((k+1)cC-(k-1)\partial_1 q_{k-1}\big).
\]
It is nonzero because \(c,\partial_1 q_{k-1}\) are signs and \(|C|>1\). This excludes the final vertical case.

## Recovering one effective fold

We have shown dominance over the moments, no pinned coordinates generically, and simple determinant order, hence ordinary folds generically on every nonconical branch. Every individual coordinate is transcendental over the parameters consisting of the \(k+1\) moments and the \(k+1\) nonconstant coefficients of \(A\) at the general point of its critical component. Indeed vary the monic root polynomial by a scalar times \(X^2(XT)^2\). This preserves the top coefficients through index \(k\), constant and linear coefficient and all root sums of \(X^j A/T\) for \(j=-1,0,\ldots,k\). For these sums the polynomial part has degree at most \(k\) and the only finite poles are at roots of \(XT\) with at most a simple additional pole at zero. The required jets are thus fixed. Consequently the same kernel equations persist with the same \(A\) on setting \(v_i=A(x_i)/T(x_i)\) at the new roots. Every root moves by simplicity and nonvanishing of the perturbation there.

Consider the rational plane curve
\[
 X\longmapsto \big(P(X),R(X)\big),\qquad R=A/T .
\]
This parametrization is birational. In fact \(P\) has precisely two poles, at zero of order one and infinity of order \(k>1\). It admits no nontrivial composition with two factors of degree greater than one. If the outer rational function has just one pole, its multiplicity divides the two pole orders, impossible. If it has two poles, the inner map is totally ramified (for degree greater than one) above each, also impossible. By Lüroth, failure of birationality could therefore occur only if \(R\in\mathbb C(P)\). Yet \(R\) is nonconstant (compare constant coefficients), regular at zero and infinity, and at a finite nonzero point of ramification index \(e\) for \(P\), including \(e=1\), its pole order is at most \(e-1\) by \(T=XP'\). A pullback pole would have order at least \(e\). This contradiction proves the assertion.

Two ramified inverses at a general nonconical branch value have the same conormal normalized by \(K=1\). Therefore their \(n\) pairs of values \((P(x_i),v_i)\) lie on both rational curves after a common translation of the first output of one curve. If distinct, the intersection coordinates are algebraic over the two parameter sets and this translation, of total transcendence degree at most \(4k+5\). But then so is the full target after centering, whereas its dimension is \(n-2>4k+5\). Thus the curves coincide. Their Möbius correspondence must fix the two poles separately by order, so it is a scaling \(X\mapsto\zeta X\). All coordinates satisfy this correspondence, since the exceptional parameters for a birational parametrization are algebraic over its own parameter field and invariant as a set under translating the image. The individual transcendence argument excludes exceptions. It follows that \(\zeta^n=1\), and homogeneity of the original map forces \(\zeta^{k-1}=1\). These points coincide on the effective torus, proving the single-fold assertion.

The group conclusion is now exactly as in the [general polynomial result](A_STABLE_SCHUR_MONODROMY.md). Conjugates of nonconical meridians are transitive even on connected lifts by the section at the identity, so nonconical ramification exists (use a nontrivial lift if necessary). Single effective swaps give the symmetric group. Matched swaps on lifts give every sum-zero shift, leaving the norm test. The [unchanged-coordinate test](A_HOOK_MONODROMY.md) excludes any further total on Weyl return. Conjugation over regular semisimple Lie targets finishes the transfer. One computes \(dM\) as the dimension of the generic inverse algebra given by the \(n-1\) independent differences of \(P(x_i)\) and the determinant constraint. The \(\mu_d\)-invariant subalgebra gives the effective norms.

### Limits of the method

The Laurent test (*) and its proof by a fixed-moment derivative are useful outside this family. Here a general \(P\) has two poles with one simple, giving an especially short recovery argument. With larger negative diagrams both pole orders can exceed one. Also the leading coefficients can vanish on more complicated moment divisors. Those cases require their own exclusion of persistent kernels. We have not proved a stable classification for arbitrary pairs of diagrams.

## Scope update

The [general stable mixed theorem](A_STABLE_MIXED_SCHUR.md) now covers arbitrary pairs of partitions, with an additional irreducibility statement and [independent character checks](tools/audit_mixed_schur.py). In particular the check for \(SL_{16}\) with diagrams \((2),(1)\) compares the first mixed row gradient and Hessian with the direct Weyl alternant at a transverse critical point. The explicit divisorial analysis here gives an alternative proof for the hook and dual vector.
