# Odd packet monodromy in E6 with arbitrary non-self-dual support

## Theorem

Let \(G\) be simply connected of type \(E_6\) over \(\mathbb C\). For **every** nonzero dominant integral \(\lambda\) the geometric inverse action of its Springer–Cayley map on effective points contains an odd permutation, already over the ordered Cartan. A meridian about a nonconical branch divisor realizes it. This persists under simultaneous Weyl quotient and on the full Lie algebra. In the root-lattice case effective points are central triples upstairs. Otherwise the original points are already effective.

The [compact argument](WALL_FOLD_E7_PARITY.md) supplies this for self-dual weights. The [triangle proof](WALL_DET_E6_RAY_PARITY.md) supplies it for the two non-self-dual end rays. We treat the remaining non-self-dual weights below. Combined with the [E7](WALL_FOLD_E7_PARITY.md) and [E8](WALL_FOLD_E8_PARITY.md) proofs, **every nontrivial irreducible in all three E types now has an odd packet permutation with no weight-size exclusion**.

This is a project deduction. We extend the [strict D4 plane proof](E6_SIGNED_SESSION.md) by tracking exactly which strictness assumptions it needs, and give the extra boundary checks when the first Weyl numerator loss is only one. We use [Rogers's weight formula](https://arxiv.org/abs/1701.01538) for the [Kostant–Michor map](https://arxiv.org/abs/math/0109066), the Weyl character formula and ordinary root theory. We also use the project [D5 edge bound](E6_AXIS_SESSION.md), including its proof for weights with zero labels. Only the shorter bound three there is needed. The conclusion supplies the missing permutation whenever alternating containment holds. It gives no general proof of that containment or of a lone transposition.

## 1. A plane fold with arbitrary nonzero support off the two end rays

Use the notation and fixed-subgroup calculation of the [signed plane](E6_SIGNED_SESSION.md). In Bourbaki numbering let \(l_i\ge0\) be the labels. The even sign changes in the central \(D_4\) on nodes \(2,3,4,5\) have as their entire fixed subgroup on the effective torus a connected two-torus. The projected end roots \(\beta_1,\beta_2\) have scaled \(A_2\) geometry. Its Weyl group acts through ambient Weyl elements preserving the plane. In the coordinates \(x_i=t^{-\beta_i}\) every real point has a unique real effective lift, by the odd index. The leading projected vertex is \(\eta=a\beta_1+b\beta_2\) with
\[
 3a=4l_1+3l_2+5l_3+6l_4+4l_5+2l_6,\qquad
 3b=2l_1+3l_2+4l_3+6l_4+5l_5+4l_6 .
\]
These expressions give \(a/2<b<2a,\ A=a+b>1\) except for the already treated one-end supports where one of the ratio inequalities is an equality. Thus the projected hull is still the orbit hexagon. Write \(U=t^\eta\), and normalize by the dimension \(c>0\) of the top \(D_4\) module. The restriction of the full character is
\[
 \Phi=cU(1+b_1 x_1+b_2 x_2+O((x_1,x_2)^2)),\qquad b_i>0 .
\]
Do not impose \(b_i=8\) when an end label vanishes. Positivity is enough. For an active end its simple lowering suffices. For a missing end there must be an active inner node in the cases now under consideration. Lower once along the simple path from that node to the missing end. The pairing with the next simple coroot is strictly positive at each step. This gives a weight projecting to the required single deficit, and all coefficients add positively.

Take a real conormal \(v=v_0+\epsilon v_1\) on the plane, with \(v_0\ne0,\ \eta(v_0)=0,\ \eta(v_1)=1\). Write \(u_i=\beta_i(v_0)\), nonzero and of opposite signs. The kernel equations for \(F=D\Phi\) are
\[
 x_i\partial_i f=a_i f,\qquad f=(v\cdot F)/(cU),\qquad(a_1,a_2)=(a,b).
\]
At leading order \(f=\epsilon-\sum b_i u_i x_i+O((x,\epsilon)^2)\). The equations have invertible linearization since \(b_i u_i\ne0,\ A\ne1\). Their unique small real solution has
\[
 x_i=\frac{a_i\epsilon}{(A-1)b_i u_i}+O(\epsilon^2),\qquad
 f=-\frac{\epsilon}{A-1}+O(\epsilon^2).
\]
The plane Hessian divided by \(cU\) limits to the rank-one tensor \(\eta^{\otimes2}\). Its normalized cubic along the kernel starts with \(-\epsilon\sum a_i u_i^2/(A-1)\ne0\). Also \(v_0\cdot F/(cU)=-A\epsilon/(A-1)+O(\epsilon^2)\). Thus the target direction changes to exactly first order, the pole orders of \(F\) and \(v\cdot F\) are \(A,A-1\), and the image germ is nonconical.

Mixed directions into the perpendicular space vanish by symmetry. The perpendicular Hessian divided by \(U\) is nonsingular when any inner label is nonzero, since the top \(D_4\) module is then nontrivial and its weights have positive definite second moment. If all inner labels vanish, both ends are active, with unequal labels by non-self-duality. The first two nonconstant contributions are the two eight-dimensional triality sums, since the shifted end labels are at least two and the top module is trivial. Hence \(b_1=b_2=8\) and the perpendicular Hessian divided by \(U\) begins with a common positive scalar times \((x_1+x_2)\) times the identity. This leading coefficient is nonzero since \(x_1/x_2\to-a^2/b^2\ne-1\). This finishes the **full** ordinary fold test.

## 2. Why only another real plane point could change parity

Choose a very general small positive \(\epsilon\), so the image is off every proper rational line of the plane. Apply the [weighted specialization argument](WEYL_PARITY_AUDIT.md) to the specified smooth image germ with the sign subgroup and ordinary conjugation. In brief, count all generic critical inverses on this branch with weights \(e-1\) for ramification index \(e\). There is no escape over a general point by the residue identity \(d\Phi=F\cdot d\log t\), since the branch is nonconical. Consequently this weighted count gives the meridian sign exponent. Pass to the iterated Laurent field of simultaneous real sign parameters on the smooth branch germ. Nonfixed orbits of field factors contribute even degree with the weights included. A first nonzero order vector in successive valuation reductions of an invariant factor would be rational, invariant in the plane and perpendicular to the limiting target by the same residue identity. The target choice forbids this.

Hence every invariant contribution limits at a real plane point above that target. Tangency on the generic ramification component and symmetry of the log Hessian force the prescribed normal into its kernel, also at this limit. The indicated ordinary fold contributes exactly one by simple lifting of its critical section. It suffices to exclude every other real plane inverse with those target and kernel data. Any such competitors for arbitrarily small positive parameters yield a real Puiseux arc by semialgebraic curve selection, as all equations and the selected local solution are algebraic before taking local logarithms.

## 3. Equal growth and the edge alternatives

Move a competitor into a projected chamber, transporting the normal and the target. Its two simple orders \(w_i=\operatorname{ord}_\epsilon x_i\) are nonnegative and its height \(a w_1+b w_2\) is at least \(A\).

If equality holds then \(f\) has order one, so the same stationarity equations force \(w_i\le1\). Both are therefore one. The leading target line identifies the vertex up to sign. The original vertex gives only our solution by implicit uniqueness. The opposite requires \(a=b=L\) and the opposite chamber frame negates and interchanges the two simple directions. In this frame the \(b_i\)'s are the same original coefficients, potentially different from each other. The evaluations of \(v_0\) become \((-u_2,-u_1)=(u_1,u_2)\), while the vertex evaluation changes sign. Thus **each** small coordinate changes its leading sign, preserving the product. The inverse Cartan formula gives integral \(L\) in this balanced case. Indeed
\[
 2(l_1-l_6)+l_3-l_5=0,\quad
 2L=2(l_1+l_6+l_2+2l_4)+3(l_3+l_5).
\]
So \(U=(x_1x_2)^{-L}\) has the same leading coefficient, making the opposite target impossible.

Above height \(A\), a vertex cannot work and an edge must have a singular real torus zero of its leading polynomial. This follows by dividing the gradient by its vertex term. In an edge frame omit node 1, relabeling ends as needed. Use \(x\to0\) for the radial lowering variable, \(u\to0\) for the log angular displacement from its real nonzero limiting value, and local power choices. With \(s=-\log x\) meaning \(\partial_s=-x\partial_x\), write \(P=x^{-a}p(x,u)\). The series for \(p\) is analytic with integral \(x\)-powers. Grouping the Weyl numerator by left cosets of the retained \(D_5\) gives analytic-unit denominator after its Levi cancellation. The first two shifted losses are \(0,h=l_1+1\). Every later loss is at least \(h+l_3+1\), since in the \(\omega_1\) orbit the first lowering is at 1 and the second at 3. These facts, and specialization to the \(D_5\) vector axis, use strict positivity only of the **shifted** labels.

By the [D5 proof](E6_AXIS_SESSION.md) there are the following possibilities, with \(V,W\) analytic units.

* At multiplicity \(m=2,3\) one has \(p=u^m V+O(x^h)\). In particular \(h\) can equal one.
* At multiplicity eight all five retained labels are odd, the limiting angular value is \(-1\), and \(p=u^8 V\) if \(h\) is even. In this case all shifted labels are even, giving the squared-argument factorization by the Weyl formula.
* In the same eightfold case with \(h\) odd,
  \[
              p=u^8 V+x^h u W+O(x^{h+2}).
  \]
  Indeed the second coset changes the shifted spin label by \(h\), so its \(D_5\) coefficient has half-integral coordinates and an exact simple zero. The later gap is at least two since \(l_3\) is odd.

The remainders are analytic divisibilities, so angular differentiation preserves the indicated \(x\)-order. The formulas include \(h=1\).

## 4. Nonparallel edges

The [strict nonparallel proof](E6_SIGNED_SESSION.md) works unchanged. Here are the order checks that explain why. Write \(d>0\) for the pole order in \(x\) of the nonzero leading radial component \(P_s\). Then \(r=\operatorname{ord}_x\epsilon=d/A<a/A<1\). The ratio \(P_u/P_s\) must change from its limit to exactly order \(r\). Differentiating along the arc by \(x\,d/dx\) shows that \(P\) itself has pole order \(d\), since \(P_u=O(x^{-d})\) and \(x u'(x)=o(1)\). Testing both Hessian rows against the arc velocity and the moving kernel normal bounds all entries by \(O(x^{-d})\), since the two test vectors are independent in the limit. Thus \(p\) has order \(a-d>0\), with \(p_u,p_{uu}=O(p)\).

This excludes multiplicity two immediately. At multiplicity three, center \(w=u-u_0(x)\) on the analytic zero of \(p_{uu}\), writing \(p=A_0(x)+B_0(x)w+w^3 C\) with \(C\) a unit. Then \(w=O(p)\), \(B_0=O(p)\), \(A_0=p+O(p^2)\). The order of \(p\) is a positive integer. Consequently \(p_u/p\) and \(x p_x/p\) each equal a constant plus \(O(x)\), since the change from differentiating at fixed \(w\) to fixed \(u\) costs \(O(xp)\) before division. This makes \(P_u/P_s\) constant to that same precision, contradicting order \(r<1\). For a pure eightfold factor the first angular derivative already violates its bound unless the gradient vanishes. For the deformed eightfold factor let \(q=\operatorname{ord}_x u\), possibly infinite. Unless \(7q=h\) the first derivative has strictly smaller order than \(p\). At equality the second derivative has strictly smaller order. This exhausts the nonparallel edges.

## 5. Parallel edges, including a missing omitted label

Parallelism can occur only when \(a=b=L\). Non-self-duality and the balance relation in Section 3 then imply \(l_1\ne l_6,\ |l_3-l_5|\ge2\), hence \(L\ge4\). The first-order changes of target and normal give exactly the [parallel-edge orders](E6_PARALLEL_EDGE.md),
\[
 \operatorname{ord}P_u=-d,\qquad \operatorname{ord}P_s=-d+r,\qquad
 D^2P(1,\eta)^t=0,\qquad \operatorname{ord}\eta=r,
 \qquad d=2Lr,\quad 0<r<1/2.
\]
Orders are in \(x\). Here \(\eta\) is the angular entry of the moving kernel vector in the edge frame, and \(r=\operatorname{ord}\epsilon\). Write \(q=\operatorname{ord}u\), including infinity.

### Small multiplicities with only one order of gap

Suppose \(q\le r\). If \(mq<1\), the leading log Hessian determinant comes entirely from the edge term and is
\[
             -m L^2 x^{-2L} u^{2m-2} V(0,0)^2 ,
\]
impossible. This already disposes of \(m=2\). For \(m=3\) it remains to allow \(1/3\le q<1/2\). Write \(p=u^3V+x C(x,u)\).

* If \(C(0,0)=0\), the same edge terms still lead in all three entries, since \(1+q>3q\) and \(2q<1\).
* If \(C(0,0)\ne0\) and \(q>1/3\), the radial entry after stripping \(x^{-L}\) has order one, with coefficient \((L-1)^2 C(0,0)\ne0\). The angular and mixed entries have orders \(q,2q\) from the cubic. Since \(1+q<4q\) the determinant cannot vanish.
* At \(q=1/3\), the same mixed and angular orders force \(r=q\) from the kernel equation. The angular gradient has order \(2q-L\) from the cubic, so \(2/3-L=-2L/3\). This would require \(L=2\), excluded by balance.

Thus \(q>r\). Along the arc, with a dot for \(x\,d/dx\), use
\[
       \dot P=-P_s+\dot u\,P_u,\qquad
       \dot P_u=(\eta+\dot u) P_{uu}.
\]
Hence the orders of \(p,p_u,p_{uu}\) must be \(L-d+r,L-d,L-d-r\). At \(m=2\) the last is zero, so \(p_u\) has order \(r\), impossible since it is \(O(u)+O(x)\). At \(m=3\) center again on \(w=u-u_0(x)\). The order \(Q=L-d-r\) of \(w\) is greater than \(r\). The formula for the centered cubic forces \(B_0,A_0\) of respective orders \(Q+r,Q+2r\). These are integers, impossible since \(0<r<1/2\).

This entire small-multiplicity argument can independently be shortened by using the stronger bound two proved later in the D5 note. We retained the cubic calculation so that the longer divided-difference sign analysis is unnecessary.

### Eightfold multiplicity

The pure factor is excluded by the same leading determinant (or the gradient vanishes on the pin itself). In the deformed case \(h\) is odd, \(L>h\) by the inverse Cartan expression with five odd retained labels, and \(L\) is even by that same expression for \(3L\).

* If \(7q<h\), the angular and mixed entries after scaling by \(x^L\) have orders \(6q,7q\), so \(q=r<1/2\). Since then \(8q<h+1\), the radial entry is also led by the pure term and the determinant is nonzero.
* If \(7q>h\), the mixed entry has order \(h\) from \((L-h)x^h W(0,0)\). The kernel forces radial and angular orders \(h+r,h-r\). If \(q\ge1\) the radial order is at least \(h+1\), impossible. Otherwise it is \(h+q\), forcing \(q=r\). The angular order below \(h\) can only be \(6q\), again impossible.
* If \(7q=h\), the angular and mixed bounds give \(r\ge q\). Thus \(h=1\) or 3. With \(c\ne0\) the first coefficient of \(u\), write \(Z=V(0,0)c^7/W(0,0)\), \(b=L-h\). At orders \(h+q,h,h-q\) the radial, mixed and angular entries after common scaling and division by \(W(0,0)\) have coefficients
  \[
       c(L^2 Z+b^2),\qquad 8LZ+b,\qquad 56 Z/c .
  \]
  If \(r>q\) both of the first two must vanish, forcing \(7L=8h\), impossible. Thus \(r=q\). The determinant condition is
  \[
           56 Z(L^2 Z+b^2)-(8LZ+b)^2=0 .
  \]
  Cancellation of the leading angular gradient would require \(Z=-1/8\), where the left side is \(-(7L-8h)^2/8\ne0\). Therefore \(d=L-h\), so \((L-h)/(2L)=h/7\). For \(h=1\) this requires \(L=7/5\), and for \(h=3\) it requires \(L=21\). Neither is an even integer.

This excludes all extra real fixed competitors, hence proves oddness by Section 2.

## What has changed from the strict proof

The argument needs a strictly interior **projected** vertex and positive linear coefficients. The only boundary projections on nonzero support are the one-end triangles treated separately. A vanishing highest \(D_4\) moment is harmless here because the two triality terms give a nonzero first correction at unequal end labels. When a shifted end label is one, the old two-order gap on the competing edge is unavailable. Section 5 treats exactly the new cancellations, using the numerical constraint from non-self-dual balance. No interpolation from strictly dominant representations or transfer of a monodromy group by continuity is involved.
