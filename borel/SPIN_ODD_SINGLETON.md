# The remaining singleton in odd B rank

The [later determinant proof](BC_SPECIAL_END.md) gives the required lower bound throughout this range. See the [independent audit](SPIN_QUARTER_SINGLETON_AUDIT.md) and the [joint sign theorem](SIGNED_JOINT_BRANCH.md).

## Result

Take a **strictly dominant half-integral weight** in \(B_n\) with \(n\ge5\) odd. The nonconical vertex branch has odd general critical degree and an odd meridian on the effective deck pairs. Together with [quarter turns in even rank](SPIN_QUARTER_TURNS.md), this removes the extra pin-row conditions of the [paired spin theorem](SPIN_PLANE_PARITY.md) in its full B range. Where the alternating lower bound applies, including under the [double-bond determinant hypotheses](BC_EDGE_GCD_DETERMINANT.md), the group on pairs is symmetric. This argument does not give that lower bound by itself or assert a single critical pair.

This is a project deduction. We use the existing ordinary real plane comparison, including the curvature test, and the specialization argument as in the even-rank proof. We treat the one new source of possible terms. A particular ordering of the Laurent specializations reduces that problem to a three-letter alternant. The gradient, its conormal and the different growth rates of their pairings then exclude all of those terms, including arbitrarily high orders of vanishing.

## 1. Specialize the singleton output last

Let the first two vector coordinates be the initial plane, with highest entries \(a=\lambda_1>b=\lambda_2\), and put \(A=2a+b\). Keep the positive trace scale fixed and omit it throughout, writing \(F=D\chi\). Work at the real plane vertex fold of the [spin proof](SPIN_PLANE_PARITY.md) with both initial vector letters negative. Write \(h=(h_1,h_2)\) and \(N=(N_1,N_2)\) for its target and chosen bounded normal in the initial plane, with other entries zero. We use these facts as the vertex parameter \(\epsilon>0\) tends to zero.
\[
  \|h\|\asymp \epsilon^{-A},\qquad
  [h]\to[a:b],\qquad N\to N_0\ne0,\quad N_0\perp(a,b),
  \qquad |N\cdot h|\asymp\epsilon^{1-A}.
  \tag{1}
\]
They follow from the two first lowerings in the plane chart. In particular both entries of \(h,N\) are nonzero and the entries of \(N\) have different absolute values for small \(\epsilon\). The target direction varies, so choose very general small \(\epsilon\), avoiding perpendiculars to nonzero rational vectors in the initial plane. The fold is ordinary on the full torus, and is disjoint from the fixed set of the deck involution \(j(t)=z/t\). Here \(z\) is central minus on spin letters and trivial on the integer vector letters.

Single out one tail index \(l\). Let \(S_0\) consist of independent quarter turns on pairs of the other \(n-3\) tail coordinates. Use \(S=S_0\times\langle s_l\rangle\) with \(s_l\) the individual sign flip. Include the semilinear involution \(\kappa=w\circ\text{conjugation}\) where \(w\) swaps the two positions within each rotated pair. Exactly as in the [even-rank proof](SPIN_QUARTER_TURNS.md), this finite 2-group fixes the selected pair and permits a complete invariant Laurent flag at its specified smooth image germ. Use one planar tangent parameter, all rotated transverse parameters in simultaneous eigenvectors real for \(\kappa\), and the singleton target coordinate \(s=F_l\). **Keep \(s\) as the innermost Laurent variable**, so it is specialized last. The target at the very end is \((h,0)\). The normal on the chosen sheet specializes to \((N,0)\).

We spell out the effect on the generic critical inverse algebra of the quotient by \(j\). The selected ordinary fold contributes exactly one invariant section, also when weighting by \(e-1\) for generic divisorial ramification \(e\). This is the local implicit inverse on the critical locus. If either asserted parity failed, after removing that contribution there would be some invariant field factor of **odd degree**, since all nontrivial symmetry orbits have even size. Follow this factor down the Laurent flag. Every extended outer valuation is unique, symmetry invariant, and gives odd residue degree by the degree formula in characteristic zero. The target stays finite throughout. The generic conormal annihilates the source differential by tangency and separability. We use this identity also over intermediate fields after reduction whenever the source stays in the torus. As in the earlier proof, we are following the closure over the specified smooth ambient sheet.

At any one step a nonzero order vector on the torus lift would have to span an \(S\)-stable **real** line. Indeed a nonsplit degree-two lift over the complete field would have conjugate points exchanged by \(j\), hence opposite order vectors, but the unique valuation extension would give them identical vectors. Thus in the nonzero case there are two lifts in the field and the action preserves the two opposite vectors as a set. At each step the logarithmic residue identity requires the specialized finite target to annihilate the vector, by differentiating the scalar in the valuation parameter and comparing constant terms. Without escape the quotient point simply reduces inside the quotient torus variety. One can see this by lifting to a finite extension and reducing all unit coordinates. Images of the finitely many fixed points of \(j\) are avoided by our final target.

Every real sign eigenspace is fixed by the squares of \(S_0\). The only possibilities for a nonzero order vector are therefore the initial plane and the singleton axis, the latter with exchange character nontrivial exactly on \(s_l\). The former is impossible on final reduction by the choice of \(h\). The latter is impossible while \(s\) is still nonzero. Consequently **all earlier specializations are inside the torus quotient**.

Just before the last step, \(S_0\) acts trivially on the remaining base \(\mathbb C((s))\). It acts trivially on the odd-degree residue field as well, by the fixed-field theorem. Thus it fixes the unordered pair. A nontrivial exchange character on \(S_0\) would give only finitely many possible points, since its joint real eigenspace is zero. The corresponding translated fixing equations define at most one coset of a subgroup of dimension zero. This is impossible with \(s\) still free. Hence \(S_0\) fixes the points individually. Its difference lattice on spin weights gives all coordinate units on the rotated pairs, as in even rank. All those vector letters are therefore **exactly one** at this stage.

At an interior final limit, an exchange by \(s_l\) would force the first two vector letters to be signs and their product to be \(-1\), by testing also on a half-coordinate weight. In the B spin character each negative pin gives a vanishing factor \(t_i^{1/2}+t_i^{-1/2}\). Indeed the integral sine numerator is divisible in each letter by \(t_i-t_i^{-1}\), and after that division the remaining alternant is polynomial in \(t_i+t_i^{-1}\) and divisible by their Vandermonde. Thus the gradient there could have only one nonzero initial entry, impossible. Without exchange, the last letter is forced to one too by testing the singleton flip on a spin weight. On these fixed points \(\kappa\) acts as ordinary conjugation. It cannot exchange the two points since on a spin value this would give \(\bar u=-1/u\). This leaves just the ordinary real fixed plane, and its comparison in the [spin proof](SPIN_PLANE_PARITY.md) excludes any further contribution besides the selected section. This use retains its entire ambient germ condition, independent of the particular subgroup used to reach the same fixed plane.

It remains to rule out escape at the very last step.

## 2. Exact hypotheses on three letters

Choose the lift with singleton letter \(x\to\infty\) in magnitude. It is defined over the final complete field, as seen above. Its remaining free vector letters \(y,z'\) are the initial two coordinates. They tend to signs since \(s_l\) acts with exchange, so on these unit letters its fixing condition at the limit is inversion. Here the flip sends \(s\) to \(-s\) but acts trivially on the final complex residue field. The lifted point is real for \(\kappa\), since the swap fixes the spin value on the three-letter torus and conjugation preserves the orientation of the radial order. To be precise, the induced semilinear action on the field has square one and fixes \(s\). On the tautological coordinates it agrees with \(\kappa\)'s torus operation without coefficient conjugation, up to possible deck exchange. The radial choice removes the exchange. One may choose a uniformizer fixed by the semilinear action by multiplying by a complex constant and averaging to keep a nonzero leading coefficient. Expansions of the three letters and spin value have real coefficients in that uniformizer. Thus ordinary real size and sign comparisons are legitimate as formal Puiseux comparisons. In particular \(xy z'\) is positive on the real arc, being the square of a real spin value.

Put \(r=1/x\), let \(u,v\to0\) be log displacements of \(y,z'\) from their limiting signs, and use \(D=-r\partial_r\). All other letters are one. On this three-letter torus write \(P=\chi\), \(F=(P_u,P_v,DP)\). We need
\[
     F\longrightarrow(h_1,h_2,0),\qquad
                N(s)\cdot D F=0,\qquad N(s)\to (N_1,N_2,0).
                  \tag{2}
\]
Indeed the ambient conormal kills even this one radial column. Derivatives in the rotated output coordinates contribute nothing since those outputs vanish identically on the restriction, by \(S_0\). The scalar \(P\) is bounded by the logarithmic derivative identity and boundedness of \(F\). We will prove that (2) cannot occur for arbitrarily small selected \(\epsilon\) in (1). This suffices since a parity failure would give a surviving factor for every such very general \(\epsilon\).

### The alternant

Write \(E_i=\lambda_i+n-i+1/2\), distinct positive integers, and \(D_t=t\,d/dt\). In the span of \(t^{E_i}-t^{-E_i}\) choose a nonzero \(f\) vanishing to order \(2n-1\) at one and put
\[
              g=(D_t^2-E_1^2)f,\qquad
              k=(D_t^2-E_2^2)g .
\]
The successive odd derivative rows at one are multiples of \(E_i\) times powers of \(E_i^2\). Thus \(f\) has every coefficient nonzero by Vandermonde, its order is exact, and \(g,k\) have respective orders \(2n-3,2n-5\). Their largest frequencies are \(E_2,E_3\). All three functions are odd in log displacement at **either** sign.

Put \(T=t+t^{-1}\) and
\[
                B(t)=(T-2)^{n-3}(t^{1/2}-t^{-1/2}).
\]
Taking the confluent limit of the \(n-3\) positive fixed letters in the Weyl formula gives the three-row alternant with rows \((f,g,k)\) evaluated at \(x,y,z'\), divided by \(B(x)B(y)B(z')\) and the Vandermonde in \(X,Y,Z\), the corresponding letter sums, up to a nonzero constant. Indeed confluence uses the first \(n-3\) odd derivative rows, with exactly this three-dimensional kernel. Square roots only express the Weyl denominator locally, and their combined sign is set by the spin lift.

Factor \(f(x)\) from the radial row. Its ratios are
\[
 R=g(x)/f(x)\sim R_0 r^\delta,\quad
 S'=k(x)/f(x)\sim S_0 r^\Delta,\qquad
 \delta=E_1-E_2,\quad \Delta=E_1-E_3 .
\]
Both leading constants are nonzero. The radial prefactor after removing the two Vandermonde factors involving \(X\) is \(|r|^{-a}\) times an analytic unit. Signs can be absorbed into a fixed unit. We have
\[
                 2\le\delta<\Delta<a,
\]
the last inequality using \(\lambda_3>2\) for strict spin in rank at least five. At two positive pins the radial leading character is nonzero by positivity on the end face. That would give a scalar pole.

### One negative pin

Take it first, with displacement \(u\). The three positive-letter evaluations after \(B\)-division have orders \(4,2,0\) in \(v\). By subtracting radial multiples of the first column, the equation up to the radial prefactor and an analytic unit becomes
\[
              g(u)-R f(u)-K(r,v)\big(k(u)-S'f(u)\big),
                    \qquad K(r,v)=v^2\cdot\text{unit},
                    \tag{3}
\]
now using \(f,g,k\) for the negative log germs. Explicitly \(K=(g(z')-R f(z'))/(k(z')-S'f(z'))\). The fixed-sign branch of the outside unit is even in both angular variables. Neither displacement can vanish identically, by the two nonzero target limits and the separate odd and even parities.

Order one of \(g\) is impossible by the first angular derivative in (3). Otherwise write \(m\ge3\) for its odd order, so \(k\) has order \(m-2\). The two leading same-radial terms inside (3) are nonzero multiples of
\[
                           u^m,\qquad u^{m-2}v^2 .
\]
Their gradients cannot cancel to smaller size than both. If the second monomial has larger derivative size in the first component it dominates there. If the first dominates there and the second component is larger, that second component is alone. At comparable sizes in the first component the displacements are comparable and the second gradient component is of the same size too. When \(|v|\ll |u|\), the second component is in any case smaller than the first monomial's derivative. These comparisons include all relative orders.

If \(f\) has order greater than one, it has order \(m+2\) by the differential relation. All other gradient terms are negligible against the larger displayed gradient size, including the unit derivatives since every undifferentiated monomial is smaller by a vanishing angular factor. The same error bounds hold after up to two radial log derivatives, which preserve analytic powers. Boundedness forces both gradient sizes including the prefactor bounded. Thus \(D F\to a(h_1,h_2,0)\), contrary to (1)–(2).

If \(f\) has order one, include the extra term a nonzero multiple of \(r^\delta u\). Its first derivative including the prefactor has unbounded magnitude since \(\delta<a\). The remaining errors are again little-oh of the maximum of the three gradient sizes, before or after radial differentiation. By the no-cancellation observation on the first two terms, boundedness requires that the gradient contribution from the third monomial have that maximum order. In \(D F-a F\) this last contribution survives with multiplier \(-\delta\), only in the first angular component, up to a smaller error. The last, radial, component is smaller since no angular derivative is taken there. This contradicts (2) since \(N_1\ne0\).

### Two negative pins and their minors

Now \(r>0\). For odd germs use
\[
           [L,M]=\frac{L(u)M(v)-M(u)L(v)}{u^2-v^2}.
\]
The quotient extends across equal squares. The potential is
\[
          P=r^{-a}\,W(r,u,v)
                \big([g,k]-R[f,k]+S'[f,g]\big),
                  \tag{4}
\]
where \(W\) is an analytic unit even separately in both displacements. Neither displacement vanishes identically. Indeed each minor is odd in each letter, and a zero displacement would kill the other angular output.

Write \(H_j(U,V)=\sum_{i=0}^j U^i V^{j-i}\). For orders \(2i+1<2j+1\) the lowest homogeneous term of the minor is a nonzero multiple of
\[
                    (uv)^{2i+1} H_{j-i-1}(u^2,v^2).
                    \tag{5}
\]
All errors are smaller uniformly in the relative orders of \(u,v\). More precisely, after removing the displayed common monomial, the error is of higher degree by at least two, and \(H_d\) is comparable to \(\max(|u|,|v|)^{2d}\) on real arguments. These bounds hold for angular logarithmic displacements differentiated by \(u\partial_u,v\partial_v\) as well. Both such derivatives of (5) have magnitude comparable to (5) since every exponent in each variable is positive. Thus its ordinary gradient size is comparable to its magnitude divided by \(\min(|u|,|v|)\). To handle equal orders subtract a constant multiple first.

If there is only one leading minor term at radial level zero which dominates all others in gradient size, (2) again fails by \(D F\to a(h_1,h_2,0)\). All remaining possibilities have two competing terms
\[
                  r^{-a}\big(L(u,v)+r^\sigma M(u,v)\big)
                    \tag{6}
\]
as follows. Nonzero real multipliers, including the leading unit, are understood separately on \(L,M\). Write \(d,e\) for their homogeneous degrees. In both rows \(d>e\ge2\) and \(\delta\le\sigma\le\Delta\).

| Case | \(L\) | \(M\) |
|---|---|---|
| I, odd \(m\ge5\) | \(uv H_{(m-3)/2}(u^2,v^2)\) | \(uv\) |
| II, odd \(m\ge5\) | \((uv)^{m-2}\) | \(uv H_{(m-5)/2}(u^2,v^2)\) |

Here are the reductions, including cases where leading coefficients elsewhere vanish.

* If \(f\) has order at least five, \(g,k\) have orders successively lower by two. The first minor dominates by (5).
* If \(f\) has order one and \(g\) has order \(m\ge3\), then \(k\) has order \(m-2\). For \(m=3\) the first minor dominates, and otherwise this is II with \(\sigma=\delta\).
* It remains that \(g\) has order one. Write \(f=cg+f_0,\ k=b_0g+k_0\), the remainders of order at least three. If \(f_0\) has order \(j\ge5\), \(c\ne0\) since otherwise \(g\) could not have order one. From \((D_t^2-E_1^2)f=g\) and \(k=(D_t^2-E_2^2)g\) we get order \(j-2\) of \(k_0\). The first minor dominates again. Otherwise \(f_0\) has order three. Set \(m=\operatorname{ord} k_0\). Use
  \[
         [f,k]=c[g,k]+b_0[f,g]+[f_0,k_0].
  \]
  The last term is smaller than \([g,k]\) by (5), even when the two remainders both have order three. For \(m=3\) only the first minor matters. Otherwise we have I, with \(\sigma=\delta\) for \(b_0\ne0\) and \(\sigma=\Delta\) for \(b_0=0\).

In (6) let \(B_*\) be the larger gradient size including radial powers. The gradient error is \(o(B_*)\) and the undifferentiated scalar is \(O(B_*\min(|u|,|v|))\). By (4)–(5) these estimates persist after radial log derivatives. In particular \(D^2P=o(B_*)\). We use these bounds also if the two displayed terms cancel.

## 3. The competing homogeneous gradients

By (2) both terms must have comparable gradient size. If one dominated it would have bounded nonzero limiting gradient and \(D F\) would tend to \((h_1,h_2,0)\) times \(a\) or \(a-\sigma\), both nonzero. Also \(|u|,|v|\) must be comparable. Otherwise each gradient tends in direction to the coordinate of the smaller displacement by (5). For bounded \(B_*\) this contradicts the two nonzero target entries. For unbounded \(B_*\) the terms must cancel to leading order, and radial differentiation breaks that cancellation by their distinct radial powers. The resulting dominant direction cannot be annihilated by the limiting normal.

Write \(u\sim r^p U,\ v\sim r^p V\) with nonzero reals \(U,V\). The forced balance and gradient bound are
\[
             p=\frac{\sigma}{d-e},\qquad
                     \alpha=(d-1)p-a\le0 .
\]
In what follows evaluate homogeneous polynomials at \(U,V\).

If \(\alpha<0\), the leading gradients cancel and \(N\) annihilates each separately by the radial test. Except in II with \(m=5\), one term is a power of \(UV\) and the other involves a nonconstant \(H_j(U^2,V^2)\) times \(UV\). Parallel gradients force
\[
                  (U\partial_U-V\partial_V) H_j(U^2,V^2)=0 .
\]
Pairing terms in reverse order shows the sign is strictly that of \(U^2-V^2\) when these squares differ. Equal absolute values in turn force equal absolute values of the entries of \(N\), impossible.

In II with \(m=5\), \(d=6,e=2,\sigma=\delta=4p\). Cancellation of gradients gives \(3L+M=0\), so \(L+M\ne0\). Boundedness of the scalar implies \(6p-a\ge0\). In (4) the terms of size \(r^{6p-a}\), and every correction below relative order \(2p\), depend on the displacements only by their product. Indeed the two leading minor monomials are proportional to \((uv)^3,uv\), all angular corrections cost at least two degrees by parity, and the third minor starts at degree four with radial multiplier of order \(\Delta>\delta\). Pure radial corrections do not change product dependence. Consequently
\[
       (u\partial_u-v\partial_v)P=O(r^{6p-a+2p})=o(r^p).
\]
Thus \(U h_1=V h_2\). Both the target and the leading gradients are parallel to \((V,U)\), contradicting \(N\cdot h\ne0\).

Finally if \(\alpha=0\), the output and radial equations become
\[
    h=\nabla L+\nabla M,\qquad
    N\cdot\big((d-1)\nabla L+(e-1)\nabla M\big)=0.
                    \tag{7}
\]
Here \(a=(d-1)p,\ a-\sigma=(e-1)p\). All polynomials and constants are fixed independently of the selected \(\epsilon\), up to finitely many choices. Suppose (7) held along a sequence \(\epsilon\to0\) in (1), passing to one choice. The size \(R_*=\max(|U|,|V|)\) tends to infinity.

If the absolute ratio of the two entries tends to zero or infinity along a subsequence, both gradients again point asymptotically along the same coordinate axis, up to sign, by (5). Since \(N\) tends to a normal with both entries nonzero, the second relation in (7) forces the two dominant components to have limiting ratio \(-(e-1)/(d-1)\) in the order \(L\) to \(M\). They cannot cancel in the first relation. This contradicts the limiting direction of \(h\).

Otherwise both entries are comparable. Then \(\|h\|\asymp R_*^{d-1}\), and (7) gives
\[
               |N\cdot h|=O(R_*^{e-1})
                      =O\big(\|h\|^{1-\sigma/a}\big).
\]
But (1) has exponent \(1-1/A>1-\sigma/a\). This final contradiction rules out the singleton boundary contribution and proves the result.

## What was essential

The ordering of the Laurent flag puts every rotated letter exactly at one **before** any possible escape. This makes the ordinary odd derivative rows at one available without a simultaneous positive/negative pin-minor hypothesis. The real structure then supplies the sign-free size comparisons in (5) since the squared displacements are real and nonnegative. A general complex pair of displacements would not permit that step. Finally just the limits of target direction and normal would miss the last case. The strict comparison of their pairing growth is needed.


For an independent exact comparison of ordinary Chebyshev confluence with the three-row alternant and checks of the minor identities, run [the Python and SymPy checker](tools/check_spin_singleton_alternant.py).
