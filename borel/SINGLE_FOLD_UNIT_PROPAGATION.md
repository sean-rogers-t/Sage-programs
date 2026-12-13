# Separating the Weyl terms in a bounded scalar correction

## Role in the vertex proof

The [moving comparison](SINGLE_FOLD_SURROGATE.md) bounds the degree of a **sum** measuring the first unaccounted correction to a vertex fold. Its summands can have signs, and only a directional derivative of the character is visible. Here we recover a uniform bound on every individual monomial in that sum. This also deals with an exact cancellation on the entire limiting support.

All root systems below are fixed irreducible reduced systems of rank \(r\ge3\). The argument includes type A and weights approaching walls in direction. The key is that a bounded cluster of equal-height Weyl differences cannot span a whole regular height hyperplane along an unbounded sequence. The height estimate on curves is classical function-field unit theory, in particular [Brownawell and Masser, *Vanishing sums in function fields*](https://doi.org/10.1017/S0305004100066184). We give the needed weaker version directly. The application and root-span argument are project deductions.

## Precise lemma

Use simple-root coordinates. Write \(\lambda=\sum_i a_i\alpha_i\) for a strictly dominant integral weight, \(a=(a_1,\ldots,a_r)\), \(A=\sum_i a_i\), and \(q=\operatorname{ord}(\lambda\bmod Q)\). Denote the Weyl vector by \(\rho\) and put
\[
       d(w)=\lambda+\rho-w(\lambda+\rho),\qquad
       c_w=\det w .
\]
Here \(d(w)\) denotes the integral coordinate tuple. All these tuples are distinct. The number of terms is bounded by \(|W|\).

On a smooth complete irreducible complex curve use nonzero rational functions \(z_1,\ldots,z_r,R\), satisfying
\[
              \sum_i a_i^2/z_i=0,\qquad
                \left(R\prod_i z_i^{a_i}\right)^q=1 .
                \tag{1}
\]
The second equation means \(R^q\prod z_i^{qa_i}=1\). In the vertex argument \(z_i=X_i/R\). For a subset \(J\subset W\) whose \(d(w)\) have the **same height** \(\sum_i d(w)_i\), put
\[
  L_d(z)=\sum_i d_i a_i/z_i,\qquad
  F_J(z)=\sum_{w\in J} c_w z^{d(w)} L_{d(w)}(z).
                 \tag{2}
\]
This is \(\partial_a\sum_{w\in J}c_w z^{d(w)}\) with ordinary partial differentiation. We require the following generality condition for every subset of \(J\), including singletons.

> If its sum (2) vanishes identically on the curve then the sum already vanishes identically on the torus hypersurface \(\mathcal H_a:\sum a_i^2/z_i=0\).

It is enough that the curve contain a point avoiding all nonidentical subsum zeros. For fixed weight there are only finitely many exclusions across *all* the height levels. These are legitimate exclusions on any general limiting support germ. Indeed reciprocals identify \(\mathcal H_a\) with the open linear hyperplane having all coordinates nonzero. Even on fixing \(R=1\), every projective reciprocal direction on this open has a lift satisfying the product, and the sums are homogeneous. The normal parameters give precisely the general directions. Thus these finitely many conditions can be imposed at the start and retained on a small open neighborhood when selecting a special graph component. No countable intersection uniform in the weight is required.

For a nonzero rational function let its height be the degree of its pole divisor. Give zero height zero. Suppose the genus and the heights of \(R,z_1,\ldots,z_r,F_J\) are bounded by a constant \(B\).

**Lemma.** For each \(w\in J\), the height of \(z^{d(w)}\) is bounded in terms of \(B\) and the root system alone.

Bounds on the degree of the relevant affine curve graph, including these functions, suffice for these hypotheses. Indeed on its smooth projective model every affine coordinate has pole divisor bounded by the pullback of the hyperplane at infinity. The geometric genus is bounded by the plane genus bound, using general birational plane projection for a nonlinear curve. One can also work on a cover with bounded genus provided the projection degrees used in the height comparisons are uniformly bounded. For a function already defined on the underlying curve there is **no cost** to descend an upper bound from a finite cover, since height multiplies by the covering degree.

## A curve estimate with no independence assumption

Take at most \(m\) nonzero functions on a smooth complete curve of genus \(g\), with zeros and poles in a finite set \(S\). Suppose their sum vanishes and no proper nonempty subsum vanishes. Then the height of the ratio of any two is bounded in terms of \(m,g,|S|\).

For a minimal **linearly dependent** subset of \(k+1\) functions over the constants, use the Wronskian of any \(k\) of them in a local parameter, with derivative rows of orders \(0,\ldots,k-1\). Omitting a different function changes it by a nonzero constant. This gives a nonzero meromorphic differential of tensor degree \(b=k(k-1)/2\), by triangular change of derivative rows. Nonvanishing follows for instance by taking constant linear combinations with distinct leading orders at a regular point, giving a nonzero Vandermonde. Outside \(S\) this tensor is regular. At each \(p\in S\), omit a function of **minimum order** at that point. The order of the tensor is at least the sum of the remaining \(k\) orders minus \(b\). Sum over \(p\) and use the degree \(b(2g-2)\) of the tensor and degree zero of each principal divisor. This gives
\[
      -\sum_p\min_j\operatorname{ord}_p f_j
                         \le b(2g-2+|S|),
\]
where \(j\) ranges over the minimal linear dependence. The left side bounds the height of each pairwise ratio within it, by subtracting the pointwise minimum from the order of the denominator and summing.

Finally join functions belonging to the same minimal linear dependence. The spans of the connected components form a direct sum, since otherwise taking bases in the components would give a minimal dependence crossing components. The vanishing sum with no proper vanishing subsum therefore forces connectedness, even if unrelated constant linear dependences exist. A chain of at most \(m-1\) pairs gives the assertion by subadditivity of height. This proves exactly the unit estimate we use.

## Separate the visible sum and the invisible sums

On the given curve, the nonzero terms in (2) are units away from a set of **bounded size**. Include the zeros and poles of all \(z_i\). Their powers introduce no new places, however large the exponents. Each nonzero \(L_d\) has height bounded by the sum of the heights of the \(z_i\), so add its zeros and poles too. Include \(-F_J\) and its zeros and poles when nonzero.

Decompose this vanishing sum of nonzero functions into minimal vanishing subsums. In the part containing \(-F_J\), the curve estimate bounds the height of every term by comparison with that one. Dividing out \(c_w L_d\) proves the lemma for those terms.

If a single term vanishes identically, generality forces \(L_d=0\) on \(\mathcal H_a\), hence \(d=t a\) for a scalar \(t\). The ratio \(\|d\|/A\) is bounded since \(d\) is a Weyl difference and \(\rho\) is fixed. Thus \(t\) is bounded. Taking orders in (1) gives
\(\operatorname{ord} z^d=-t\operatorname{ord}R\), as required.

It remains to treat a minimal vanishing group consisting solely of nonzero terms from (2). By generality it is a genuine identity on the reciprocal hyperplane. Minimality there follows since any smaller identity there would restrict to the curve.


### On the hyperplane, all exponents in such a group cluster

Restrict the identity to a general affine line in **reciprocal** coordinates \(1/z_i\). The \(r\) coordinates are nonconstant affine linear polynomials with distinct roots, possible since \(r\ge3\) and the hyperplane equation has all coefficients nonzero. Generality preserves nonzero terms and the absence of proper vanishing subsums. The other factors \(L_d\) are affine linear too. Use the curve estimate again, now on the projective line with at most \(r+|W|+1\) exceptional points. Dividing out the linear factors shows that all ratios \(z^{d-d'}\) in this identity have bounded heights on that line. At the distinct coordinate roots one reads off each individual exponent difference. Hence every \(d-d'\) is bounded by a constant depending only on the root system.

### Why a large common factor cannot hide an unbounded monomial

Suppose no uniform bound exists and pass to a sequence violating it. The weights must be unbounded. Pass to a subsequence with \(A\to\infty\), a fixed subset of Weyl elements in the invisible group, and fixed differences of their exponents. Choose one \(d_0\) and write
\[
    \sum c_w z^{d(w)}=z^{d_0} B_0(z),
        \qquad B_0=\sum c_w z^{d(w)-d_0}.
\]
This fixed Laurent polynomial is nonzero. Take a limit \(a/A\to a^*\). **Every entry of \(a^*\) is positive**, even on the walls of the dominant chamber, by strict positivity of the inverse Cartan entries and \(\sum a_i^*=1\).

We claim \(B_0\) does not vanish identically on \(\mathcal H_{a^*}\). Indeed \(w(a^*)=w_0'(a^*)\) for every \(w\) in this group, where \(w_0'\) is the chosen index for \(d_0\), by bounded differences after division by \(A\). The stabilizer of the nonzero dominant vector \(a^*\) is generated by simple reflections at zero labels. Hence all differences
\[
           w_0'(\lambda+\rho)-w(\lambda+\rho)
\]
lie in the \(w_0'\)-translate of the corresponding proper root span. They also have height zero. Height vanishes on **no root**, so these differences span at most \(r-2\) dimensions (trivially also for the zero span). The Newton polytope of \(B_0\) therefore has dimension at most \(r-2\). But vanishing on \(\mathcal H_{a^*}\) would require divisibility in the Laurent ring by the irreducible reciprocal linear polynomial with Newton dimension \(r-1\). This contradicts the Minkowski sum formula for products. This step works equally when the limiting direction is proportional to a root or some of its simple-root coordinates coincide.

Let \(d_0=t a+b\) be Euclidean orthogonal decomposition in the coordinate tuples, so \(b\perp a\) and \(|t|\) is uniformly bounded. The invisible identity is
\[
      B_0(z)\sum_i b_i a_i/z_i+\partial_a B_0(z)=0
                                       \quad(z\in\mathcal H_a),
\]
since the \(t a\) term vanishes there. If \(\|b\|\to\infty\), pass to \(b/\|b\|\to b^*\). Divide the identity by \(A\|b\|\) and take the limit. Every torus point of the limiting reciprocal hyperplane is a limit of such points on the varying hyperplanes, by solving for the last reciprocal coordinate. This gives
\[
                 B_0(z)\sum_i b_i^* a_i^*/z_i=0
                                       \quad(z\in\mathcal H_{a^*}).
\]
The first factor is not identically zero there. Hence the second linear form in reciprocals is proportional to the defining one, implying \(b^*\) proportional to \(a^*\). This contradicts perpendicularity and unit norm.

It follows that \(b\) is bounded along the proposed sequence. Now on the original curve at every place (1) gives
\[
      \operatorname{ord} z^{d_0}
        =-t\operatorname{ord} R+\sum_i b_i\operatorname{ord} z_i .
\]
This bounds the height using the bounds on \(R,z_i\), with no need to interpret rational or real powers as single-valued functions. All other exponents in the invisible group differ by bounded amounts. This contradicts the proposed violation and finishes the lemma.

## Why propagation to all Weyl terms forces bounded weights

Apply the lemma once at each distinct height of a Weyl difference, whenever the [comparison](SINGLE_FOLD_SURROGATE.md) has bounded the height of the corresponding derivative sum. The number of stages is at most \(|W|\), independently of the labels. At the end suppose, towards contradiction, that there is a sequence with \(A\to\infty\), all \(z^{d(w)}\) of uniformly bounded height, and \((R,z)\) nonconstant on each curve.

Choose on each curve a place with \(b=(\operatorname{ord}z_i)_i\ne0\). It exists by (1) and completeness. The possible integer vectors are bounded by the height hypotheses. Pass to a fixed \(b\ne0\) and \(a/A\to a^*\). Then for every Weyl element
\[
                b\cdot(a^*-w a^*)=0
\]
by dividing the bounded orders by \(A\). But the differences from the orbit of any nonzero vector span the whole irreducible reflection representation. Indeed the orbit barycenter is zero and its span is invariant. This is impossible.

Thus after propagation only finitely many strictly dominant integral weights can remain in any fixed root system. This is a uniform finiteness argument. It is not a list of exceptions, and it gives no example in which the expected single critical packet actually fails.

