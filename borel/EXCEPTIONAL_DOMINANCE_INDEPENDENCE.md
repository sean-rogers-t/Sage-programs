# Ordered highest weights give independent inverse permutations

**Later results.** See the [independent proof and F4 extension](EXCEPTIONAL_DOMINANCE_AUDIT.md) and the [joint intermediate-field theorem](JOINT_INTERMEDIATE_FIELDS.md).

## Theorem

Fix **one** type among E8, E7 and E6. In E6 restrict to self-dual weights. In every case take a finite list of strictly dominant integral weights. Assume the distinct weights form a chain for the real dominance order, so each successive difference is a nonzero **nonnegative real combination of simple roots**. This includes every strictly increasing chain of Dynkin labels, with some positions allowed to stay fixed. No common central character is required.

Put all trace-projection Springer–Cayley maps over the **same normalized target**, with \(d\theta(1)=1\). Then the simultaneous geometric permutation group is the direct product of the individual groups, on each of the three bases. This includes simply connected lifts. See the precise factors in [E8](E8_REGULAR_SYMMETRIC.md), [E7](E7_REGULAR_SYMMETRIC.md) and [self-dual E6](E6_SELF_DUAL_SYMMETRIC.md).

The result also holds for a list in which **each pair** either is comparable, has distinct normalized compact peak heights as defined below, or has larger axis standard deviation at least \(16/15\) times the smaller. These sufficient tests need no inverse degree computation. In particular, along any fixed strictly dominant ray, even arbitrarily many different positive multiples have independent inverse permutations. Here all statements are project deductions.

## A measurable invariant of the branch

Use the axis \(a\) and compact parity involutions for the relevant type in the three cited proofs. In E7 **use the subgroup for the weight whose critical inverses are being counted**. The source fold on the other map lies on the same circle and is fixed by every such Weyl subgroup.

Recall \(\sigma_\lambda^2=E(\mu,a)^2\), sampling weights by normalized multiplicity. Write \(f_\lambda(t)=E[U\sin(tU)]\) with \(U=(\mu,a)/\sigma_\lambda\). Set
\[
                H_\lambda=\max_t f_\lambda(t)/\sigma_\lambda .
\]
In the common Lie target the component along \(ia\), as coefficient multiplying \(ia\), is exactly \(f_\lambda(t)/\sigma_\lambda\), with \(t=\sigma_\lambda\theta\) on the circle \(\exp(i\theta a)\). Indeed the trace form evaluated on \(a,a\) is \(\dim(V_\lambda)\sigma_\lambda^2\). This is why individual changes of target scale would invalidate the comparison.

**Equal nonconical branch implies equal \(H\).** Suppose \(H_\lambda>H_\mu\) and the two divisors coincide. Take the smooth local branch sheet through the compact maximizing fold for \(\lambda\). Over its generic point, \(\mu\) has an odd number of critical inverses modulo deck by the individual proof. Thus the invariant-field specialization in [Weyl parity](WEYL_PARITY_THEOREM.md) must have an invariant factor for \(\mu\), using its own symmetries. The same real eigenparameter flag exists because the chosen \(\lambda\) fold is on the fixed axis. Its germ is stable and the selected target is nonzero on that axis. In the unpaired cases an invariant factor would give a compact fixed point at that target, exceeding the maximum for \(\mu\). In paired E7, the [pair specialization proof](E7_REGULAR_SYMMETRIC.md) again gives an interior compact pair. Any additional fixed circles or twisted possibilities have absolute component at most \(0.60/\sigma_\mu<H_\mu\), and the two main circles give the same image up to the deck identification. This is again impossible. The argument applies even if other local branch sheets pass through the selected point.

Distinct nonconical branches give independent signs on deck orbits. Indeed a meridian at a general point of one such branch affects just that factor. Other affine divisorial bad values can be avoided since escape is conical and each map has only one nonconical divisorial branch. The [simultaneous lower bound](REGULAR_LIFT_AND_SIGN.md) gives the independent even permutations and trivial-total shifts. None of these weights is a distinct even-order dual of another in these lists. All individual total groups are trivial. This proves the theorem once we establish strict decrease of \(H\) in dominance order.

## Strict decrease by a compact orbital comparison

The analytic input is [Harish-Chandra's integral formula, in McSwiggen's proof](https://arxiv.org/abs/1712.03995). For a Haar random element \(k\) of the compact group and \(x=\lambda+\rho\), let
\[
  Z_x=(\operatorname{Ad}(k)a,x),\qquad
  V(x)=E Z_x^2,\qquad b(\theta)=\prod_{\alpha>0}
                   \operatorname{sinc}(\theta(a,\alpha)/2).
\]
Use the invariant metric extending the root metric and \(\operatorname{sinc}(s)=\sin(s)/s\). By that formula and the Weyl character and dimension formulas,
\[
 \psi_x(\theta)=E\cos(\theta Z_x)
    =b(\theta)\,\phi_\lambda(\theta),\qquad
 \phi_\lambda(\theta)=E\cos(\theta(\mu,a)).
\]
Indeed the normalized alternating exponential sum divided by both discriminants is the orbital transform. Take the ratio for \(x\) and \(\rho\), and extend to the singular axis by continuity. The \(\rho\)-transform is exactly \(b\) by the Weyl denominator. Thus \(V(x)=\sigma_\lambda^2+V(\rho)\), and the polynomials \(B_j(x)=E Z_x^{2j}\) are exactly the homogeneous moments in the three axis calculations. In particular \(V\) is a positive multiple of squared length.

Take a larger weight and a smaller one, denoting quantities for them by \(+\) and \(-\). The variance strictly increases along their segment because the direction is in the positive root cone and the segment stays strictly dominant. The individual proofs give
\[
             0.60<\max f_\lambda<0.64,\qquad 0<t_*<1.08
\]
where the last upper endpoint may be used also in E7 and E8. For the upper height bound use the degree-nine sine Taylor bound at the maximum with the common loose moments in the verifier below. In particular the theorem already holds when \(\sigma_+/\sigma_-\ge16/15\). In the other case evaluate both maps at the **same** angle \(\theta=t_*/\sigma_+\) maximizing the larger weight's height. It suffices to prove
\[
               \frac{-\phi'_-(\theta)}{\sigma_-^2}
                 >\frac{-\phi'_+(\theta)}{\sigma_+^2} .
\]

Put \(d=V(\rho)/\sigma_+^2\in[0,1/3]\), \(t=t_*\), and \(\delta=-\theta b'/b\). Here \(b\ge1-dt^2/2>0\) by its interpretation as a cosine transform. Also
\[
                      0\le\delta\le1.03\,d t^2 .
\]
Indeed each sinc argument \(u\) has \(|u|\le0.36\) by the root lists and variance bounds. Use
\(1-u\cot u\le(u^2/3)/(1-u^2/6)\),
by integrating \(u\sin u\) for the numerator. The sum of the \(u^2/3\) is \(\theta^2 V(\rho)\).

Write \(G(y)=y\sin y-\delta\cos y\). Then \(E G(\theta Z_x)=-\theta b\,\phi'_\lambda(\theta)\) at either endpoint. We will bound its increase per unit increase of \(V\). This avoids estimating a difference between two nearly equal heights by a fixed additive error.

Let \(P\) be the even polynomial with zero constant whose second derivative is
\[
          P''(y)=\sum_{j=0}^4
                     \frac{(-1)^j(2+2j+\delta)y^{2j}}{(2j)!}.
\]
Then **\(P-G\) is convex on the whole line**. Indeed
\(G''=(2+\delta)\cos y-y\sin y\).
Use the degree-eight cosine upper and degree-seven sine lower Taylor bounds on the positive half-line, then evenness. Accordingly the increase of \(EG\) is bounded above by the increase of \(EP\). To verify this precisely, \(x\mapsto E(P-G)(\theta Z_x)\) is convex and Weyl invariant. At a dominant \(x\) its derivative in each simple root direction is nonnegative by reflection symmetry and convexity on that line. Integrate along the segment.

### Polynomial bounds used on the segment

Write \(\partial\) for the directional derivative along the segment. Set
\[
       R_j=\frac{\partial B_{j+1}}
                     {(j+1)(2j+1)V^j\partial V}.
\]
The following one-sided bounds suffice.
\[
        R_0=1,\quad R_1\ge0.975,\quad R_2\le2.93,\quad
        R_3\ge12.43,\quad R_4\le97 .
\]
The [exact checker](tools/audit_exceptional_order.py) calculates these by rational coefficient comparison, importing the proven moment polynomials of [E6](E6_AXIS_MOMENTS.md), [E7](E7_AXIS_MOMENTS.md) and [E8](E8_AXIS_MOMENTS.md). Here are reproducible details. Use the positive Dynkin coordinates of \(x\) as indeterminates. For each simple-root derivative use the corresponding Cartan row. In self-dual E6 use the sum with its diagram mate, then restrict to four coordinates. These span the required cone since the direction is diagram invariant there. Compare each numerator coefficient with the corresponding denominator coefficient. Every nonzero denominator coefficient is positive and there is no other numerator support. For example for \(R_1\) this gives exactly \(39/40,133/135,124/125\) respectively. Positivity and linearity in the direction prove all the inequalities.

Put \(r=(V-V(\rho))/\sigma_+^2\in[(15/16)^2,1]\), \(w=t^2(r+d)\). Integrating the monomials defining \(P''\) twice and differentiating the resulting moments gives
\[
 \frac{2\partial E P(\theta Z_x)}{\theta^2\partial V}
       =\sum_{j=0}^4
          \frac{(-1)^j(2+2j+\delta)R_j w^j}{(2j)!}\le L,
\]
where \(L\) is that sum with the displayed bounds substituted. On the entire box of \(t,d,r\),
\[
                 t L<1.2(1-dt^2/2).
\]
For a short exact verification take \(\delta=0,1.03dt^2\) in turn (the expression is affine), divide the \(t\)-interval into four equal parts and scale each box to the unit cube. All tensor Bernstein coefficients of the right minus left side are strictly positive. The same checker implements the monomial conversion directly. It also checks the upper height bound on \([0,1.08]\).

Integration and convexity now bound the increase of \(E G\) per unit of \(V\) strictly below
\[
        \frac{0.60\, b\,\theta^2}{t}
        <\frac{\theta b(-\phi'_+)}{\sigma_+^2},
\]
where the last step uses the lower height bound. Since the increase in \(V\) equals the increase in \(\sigma^2\), rearranging gives exactly the desired strict comparison. This proves the joint result.

## Limits

This gives a structural independence theorem even for adjacent comparable weights where the intervals from separate height estimates overlap. It does not order arbitrary incomparable weights. Equality of two peak heights would only defeat this particular separation test. Nor does the proof resolve whether several simultaneous folds lie over each nonconical branch. The parity calculations, alternating containment and joint lift theorems are separate essential inputs.
