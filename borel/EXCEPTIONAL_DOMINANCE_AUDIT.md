# Independent dominance check and the \(F_4\) extension

## Outcome

I found no gap in the [exceptional dominance theorem](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md), taking the individual group theorems as inputs. Below is a second derivation of its main comparison, including a different uniform inequality verified by univariate Sturm tests. This is an internal proof check. It does not resolve arbitrary incomparable weights.

**Extension.** All three pairwise separation criteria there also apply to strictly dominant weights of **one fixed group of type \(F_4\)** for which the individual one-divisor hypothesis holds. In particular take any finite list satisfying the [three-node gcd conditions](F4_THREE_NODE_DETERMINANT.md) individually. Delete duplicates. If every pair is comparable in the real dominance order, or has unequal normalized compact peak heights on \(a=2e_1\), or has ratio of larger to smaller axis standard deviation at least \(16/15\), then the simultaneous inverse group is the **full direct product of symmetric groups** on each of the three bases. Different pairs may pass different tests. The scalar peak order itself holds for **all** strictly dominant \(F_4\) weights. The individual ramification and group hypotheses matter in passing to simultaneous permutations.

Run the original checker and the [second verifier](tools/audit_exceptional_dominance.py) with

~~~sh
sage -python tools/audit_exceptional_order.py
sage -python tools/audit_exceptional_dominance.py
~~~

Both passed. The first does the E-type directional coefficient comparisons. The second adds the \(F_4\) directional comparisons, the missing compact estimates and an independent common analytic check.

## Why the specialization still works between two different covers

For the \(F_4\) extension use the same compact axis, \(S\)-action and full effective torus as in [the odd-meridian proof](F4_WEYL_PARITY.md). The individual theorem gives odd sign on the unique nonconical branch. The compact peak will be verified even for its ten small exceptions below.

In all the stated types the target coordinate along \(ia\) is
\[
       \frac{E[X\sin(\theta X)]}{E[X^2]},\qquad X=(\mu,a).
\]
This follows directly by pairing with \(a\) in the trace equation. In particular the same comparison would be invalid for unnormalized gradients. Let \(H_\lambda\) be the maximum of this coordinate. If the nonconical branches of two maps agree and \(H_\lambda>H_\nu\), specialize the inverses of the **second** at the compact maximizing fold of the **first**. At that point take the source-selected smooth branch germ and its limiting normal. The germ is preserved by the test group for the second map. Indeed the first source argument is on the very axis fixed by this group, and the compact conjugation fixes that argument as well. In self-dual \(E_6\) the diagram involution acts for both maps. The odd generic count for the second applies after base change into the germ field, including when the algebraic branch has multiple germs at the special point.

In the unpaired cases the [specialization proof](WEYL_PARITY_AUDIT.md) produces an invariant limiting point. On a compactified graph the compact involution negates every nonzero boundary cone. Thus there is no fixed boundary orbit. The relevant fixed compact subgroup is just the main circle. Its peak bound excludes this point.

### Separate check of paired \(E_7\)

It is essential to work on **pairs** when the second weight is paired. Compact conjugation followed by deck inversion would not itself exclude a boundary limit. The [paired proof](E7_REGULAR_SYMMETRIC.md) continues to apply, for the following reasons.

* An odd number of generic pairs leaves an invariant field factor for the specified elementary two-group, including compact conjugation. The completed sign-coordinate valuation tower extends uniquely on finite extensions. Any semilinear comparison preserving the base orders preserves the full rational orders upstairs, since the enlarged value lattice contains the original one with finite index. Transport of one geometric embedding back to the chosen one is allowed. Actual group lifts on a chosen point are unnecessary.
* Nonzero orders lie in a single sign eigenspace. Along the axis their leading row contradicts the log-residue pairing with the **nonzero** target. In a block eigenspace, simultaneous reversal of the first six coordinates would require inversion of the deck pair. Choose the half-weight \(\xi\) with signs balanced against that eigendirection and with total minus parity even, adjusting one sign on the other block if necessary. It is in the odd central coset. Its order is zero. At its nonzero final residue simultaneous reversal would require \(v^{-1}=-v^{-1}\), impossible. This eliminates boundary orders without assuming the two highest weights have equal central characters.
* At a torus limit the same reversal must fix the representative by testing the odd half-weight \(\eta\) of all plus signs. Its value is \(\pm1\), also ruling out compact conjugation taking that representative to its deck mate. For a generator acting by the deck exchange, use any untouched position of the opposite block. The odd weight \((e_i,1)\) there forces the axis root value to be \(-1\), by the reversal-fixed sign calculation. The compact \(SU_2\) bound excludes this.
* On the remaining pointwise fixed set, if block signs disagree, the four orthogonal half roots in the paired proof have equal phases because each reversed pair has equal signs. Reversing one starting sign in each block negates the common phase. The estimate using one of these frames bounds the normalized component by \(0.60/\sigma_\nu\). If signs agree, the two circles are exchanged by the deck map and give the same maximum \(H_\nu\).

Every bound just used is at most \(H_\nu\). No argument assumes that the selected first-map target actually belongs to the second circle image. Rather its excess height is exactly the contradiction. If only the first weight is paired, use the unpaired test for the second. This completes the geometric audit.

Distinct nonconical branches give independent permutation signs by generic meridians. The [joint alternating lower bound](ALTERNATING_DECK_LIFTS.md) supplies the direct product of all remaining kernels, and the individual total groups are trivial. This is also immediate for \(F_4\) since its entire deck group is trivial. Thus distinct peak heights suffice for joint independence in the claimed range.

## The \(F_4\) compact check

The uniform small-angle proof in the [\(F_4\) note](F4_WEYL_PARITY.md) applies up to \(t=\sigma\theta=1.96\) even when \(\sigma^2<15\). For the ten small cases that note used a complex test instead of bounding the rest of the compact circle. We supply the compact test as follows.

Write the actual axis character as \(\sum c_k z^k\), with \(c_{-k}=c_k\), and set
\[
      A(u)=\frac{2}{\sum c_k}\sum_{k\ge1} k c_k U_{k-1}(u)
\]
using Chebyshev polynomials of the second kind. Thus \(f(t)=\sin\theta\,A(\cos\theta)/\sigma\) in the usual notation. For \(1.96/\sigma\le\theta\le\pi\), putting \(s=(1.96/\sigma)^2\), we have
\(-1\le u=\cos\theta\le1-s/2+s^2/24\).
In each of the ten cases the second verifier computes the character by the previously checked transverse alternant and tests
\[
                    (9/25)\sigma^2-(1-u^2)A(u)^2>0
\]
on this entire rational interval by Sturm sequences. All passed. Thus in \(F_4\) too the peak is unique on the compact fixed circle, of height \(H_\lambda>0.60/\sigma_\lambda\), reached at \(0<t_*<1.08\). It gives an ordinary fold by the same transverse quartic argument. Under the one-divisor hypothesis it therefore belongs to the branch with odd multiplicity.

## A different proof of the directional estimate

Use the [Harish-Chandra formula](https://arxiv.org/abs/1712.03995) as in the main theorem. With \(Y=\operatorname{Ad}(k)a\) for compact Haar \(k\), write
\(Z=(Y,x)\), \(B_j(x)=E Z^{2j}\), \(V=B_1\), \(x=\lambda+\rho\). On all four axes
\[
 E\cos(\theta Z)=b(\theta)\phi_\lambda(\theta),\qquad
 b(\theta)=\prod_{\beta>0}\operatorname{sinc}(\theta(a,\beta)/2),\qquad
 V(x)=\sigma_\lambda^2+V(\rho),
\]
where \(\phi_\lambda\) is the normalized compact character. This holds at the integral endpoints, where the Weyl formula is used. Along a real segment of shifted weights only the orbital moments are needed.

Let \(x\) be interior dominant and \(\partial\) differentiation along a simple root \(\alpha\). Write \(c=\langle x,\alpha^\vee\rangle>0\), \(R=(Y,\alpha)\). Reflection sends the pair \((Z,R)\) to \((Z-cR,-R)\) without changing its law. Hence \(\partial V=c E R^2>0\). For smooth \(G\), pairing the two reflected derivatives gives the exact identity
\[
 \frac{2\partial E G(\theta Z)}{\theta^2\partial V}
 =\frac{E\left[R^2\int_0^1 G''(\theta(Z-scR))\,ds\right]}{E R^2}.
 \tag{1}
\]
All differentiations are on bounded random variables. In particular for this **positive** averaging operation the moment of order \(2j\) of \(Z-scR\) equals
\[
 \frac{\partial B_{j+1}}
 {(j+1)(2j+1)\partial V}=R_j V^j.
\]
For nonnegative combinations of simple roots, (1) mixes these averages with positive weights proportional to each variance derivative. This includes the diagram-paired directions on the \(E_6\) fixed subspace.

The original exact coefficient comparison supplies the bounds for \(R_j\) in E. In \(F_4\), calculate the same ratios from its orbital moments \(B_j\) before dividing by the Weyl denominator. A derivative along simple root \(i\) uses Cartan **column** \(i\) in the convention \(C_{ji}=\langle\alpha_i,\alpha_j^\vee\rangle\). The second script verifies positive denominator coefficients on the support and no extra numerator monomials. The extrema of the numerator-to-denominator coefficient ratios are

| \(j\) | lower | upper |
|---:|---:|---:|
| 1 | \(26/27\) | \(26/27\) |
| 2 | \(25012/9639\) | \(26702/9639\) |
| 3 | \(7399496/671517\) | \(53121263/4029102\) |
| 4 | \(53923168/863379\) | \(149631079/1726758\) |

We can thus use the common bounds \(R_0=1,\ R_1\ge0.96,\ R_2\le2.93,\ R_3\ge11,\ R_4\le97\).

## A univariate check of the strict inequality

On all four axes the normalized peak satisfies \(0.60<\sigma H<0.64\). The upper bound follows by testing the degree-nine sine Taylor majorant on \(0\le t\le1.08\) using the individual moments. The \(F_4\) verifier uses the looser one-sided inputs \(M_4\ge2.814,\ M_6\le13.58,\ M_8\ge71.39,\ M_{10}\le728\). Hence a standard deviation ratio at least \(16/15\) already separates two heights.

For the remaining comparable case let \(+\) denote the larger weight. Put
\[
  t=t_{*,+},\quad\theta=t/\sigma_+,\quad
  d=V(\rho)/\sigma_+^2,\quad r=(V(x)-V(\rho))/\sigma_+^2,
  \quad w=t^2(r+d),\quad \delta=-\theta b'/b .
\]
Along the segment \(0\le d\le1/3\), \((15/16)^2\le r\le1\), \(w\le1.56\). These hold also in \(F_4\) since \(V(\rho)=3,\ \sigma^2\ge9\). The root pairings with the axis have absolute value at most two there. Thus the same sinc estimates give
\(b\ge1-dt^2/2>0,\ 0\le\delta\le1.03dt^2\).
Use \(G(y)=y\sin y-\delta\cos y\). Then \(EG(\theta Z)=-\theta b\,\phi'_\lambda(\theta)\) at the endpoints. The degree-eight Taylor majorant of
\(G''(y)=(2+\delta)\cos y-y\sin y\)
is globally valid by the alternating sine and cosine inequalities. Apply it inside (1). This bounds the left side there by
\[
 L=\sum_{j=0}^{4}\frac{(-1)^j(2+2j+\delta)R_j w^j}{(2j)!}.
\]
There is a convenient one-dimensional verification. Substitute the four common one-sided bounds. On \(0\le w\le1.56\) direct subtraction gives
\[
       L\le P(w)+\delta Q(w),\qquad
       P(w)=2-1.92w+0.733w^2-0.084w^3,\qquad Q(w)=1-0.28w.
\]
Both functions decrease and \(Q>0\). Split \(d\) into four pieces \([h-1/12,h]\) with \(h=1/12,2/12,3/12,4/12\). Put \(v=((15/16)^2+h-1/12)t^2\le w\). It now suffices to test only four polynomials in \(t\):
\[
          t\big(P(v)+1.03 h t^2Q(v)\big)
                          <1.2(1-h t^2/2),\qquad 0\le t\le1.08.
\]
The rational Sturm check passes in every case. This proves \(t L<1.2 b\), independently of the original tensor Bernstein computation and with the weaker common ratio bounds.

Finally (1) and integration along the segment give
\[
  \frac{E G_+-E G_-}{\sigma_+^2-\sigma_-^2}
        <0.60\,b\theta^2/t
        <\frac{E G_+}{\sigma_+^2}.
\]
The expectations here use the same fixed angle and the endpoint orbital variables. The last inequality is the strict lower peak bound at \(+\). Rearranging and dividing by \(\theta b>0\) shows the smaller weight already exceeds the larger weight's peak at this common angle. Maximizing can only increase it. This proves the claimed strict order and the \(F_4\) extension.
