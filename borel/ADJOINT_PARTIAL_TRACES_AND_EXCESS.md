# What can actually vary in a regular conjugacy family?

Let \(G\) be simple, simply connected and complex. For its adjoint generalized Cayley map fix a proper Levi \(K\), its connected center \(Z\), and a generic centralizer-exact target \(h\). Set \(c(H)=B(h,H)\) for \(H\in\mathfrak z\), with \(B\) the Killing form. The [branching and normal derivative theorem](BRANCHING_CRITICAL_VALUE_NORMALS.md) gives a finite structural test for the existence and dimensions of regular conjugacy families. Here is a description in terms of traces of the original adjoint action of what its surviving parameters do.

Let \(\mathfrak g=\bigoplus_{a\in A}\mathfrak g_a\) be the weight-space decomposition for \(Z\), with the zero weight included. For \(g\in K\) put
\[
F_a(g)=\operatorname{tr}\big(\operatorname{Ad}(g)|_{\mathfrak g_a}\big).
\]
The spaces are \(K\)-stable, so each partial trace is a regular conjugation-invariant function on the *original* Levi. On the cover \([K,K]\times Z\) these are \(z^aP_a(x)\), where \(x\) are the derived fundamental characters. In particular changing the lift does not change any \(F_a\). The ambient character on central translates of \(g\) is
\[
\chi_{\mathrm{Ad}}(v g)=\sum_{a\in A} v^a F_a(g),\qquad v\in Z.
\]
Its first derivative at the identity in direction \(H\) is \(\sum_a a(H)F_a(g)=B(\theta_{\rm Ad}(g),H)\). This follows directly by differentiating the trace that defines [Kostant and Michor’s generalized Cayley map](https://arxiv.org/abs/math/0109066).

## The two contributions to excess

Apply the structural criterion over a smooth stratum \(S\) in the central source where the relative critical scheme is flat. Write \(d=\operatorname{codim}_Z S\). On a contributing irreducible component \(W\) of the vertical critical scheme at a geometric generic point of \(S\), let \(t=\dim W\) and \(\rho=\dim\overline{F(W)}\), where \(F=(F_a)\). Introduce a linear map with one column per central weight,
\[
M:\mathbb C^A\to \mathbb C\oplus\mathfrak z^*,\qquad M e_a=(1,a).
\]
After extending scalars to the generic point, the geometric generic family of regular conjugacy classes arising from this branch has
\[
\boxed{e=(t-\rho)+(\rho-d).}
\]
The first summand is the number of independent parameters that keep **every partial trace** fixed. The second is the number along which the partial traces change while their sum and all their first central moments stay fixed. Both are nonnegative. The latter variations lie among the affine linear dependencies of the central weights. An affine dependency is a vector \((v_a)\) satisfying \(\sum v_a=0\) and \(\sum a v_a=0\). This assertion concerns the vector space of relations and does not assume each minimal relation can be realized by an actual family.

Here is the geometric content. On \(W\) the scalar \(\psi=\chi_{\rm Ad}\) is constant and \(z\) is fixed. Over \(c\) the subfamily on \(W\) is the inverse image under \(F\) of the linear conditions \(M F=(\psi,c)\). Its image in \(\overline{F(W)}\) therefore lies in a translate of \(\ker M\). In characteristic zero, at a general point of a dominating branch, \(d_WF\) has rank \(\rho\), and \(M\,d_W F\) has rank \(d\) by the normal derivative theorem (its scalar row is zero). The generic central target fixes the central source and scalar on each irreducible conjugacy family. This also follows from the earlier [central rigidity theorem](CENTRAL_RIGIDITY_FIBERS.md), independently of the normal derivative calculation. The tangent space of the family **after conjugation** is therefore \(\ker(M\,d_W F)\). Restricting \(d_WF\) gives an exact sequence
\[
0\longrightarrow\ker d_WF\longrightarrow\ker(M\,d_WF)
\longrightarrow\operatorname{im}(d_WF)\cap\ker M\longrightarrow0.
\]
This proves the formula and interprets both summands. Generic separability and the fiber dimension theorem also give the same two dimensions by composing the maps \(W\to\overline{F(W)}\to\overline{MF(W)}\). The smoothness and realization assertions are on the common target open of the structural theorem. Fixed-center assertions on a special target require their own proof. Finite étale covers can permute components. These dimension and trace statements descend.

A concrete consequence uses only the weights active on \(W\). Let \(A_W=\{a:d_W F_a\ne0\}\). If the columns \((1,a)\) on \(A_W\) are linearly independent, the second summand vanishes. More generally it is at most \(|A_W|-\operatorname{rank}\{(1,a):a\in A_W\}\). A sharper version first writes the nonconstant \(P_a\) as linear combinations of a basis modulo constants. The resulting columns of the matrix of the scalar and first central derivatives may be independent even when the original weight configuration has relations. A zero column of the packet Jacobian along a free derived coordinate is a direct witness for the first summand.

## Which higher central derivatives detect the second contribution?

For a single integral cocharacter direction \(H\) with all \(a(H)\) distinct, define
\[
T_j(g;H)=\operatorname{tr}\big(\operatorname{Ad}(g)(\operatorname{ad}H)^j\big)
=\sum_a a(H)^j F_a(g),\quad 0\le j<|A|.
\]
Such a direction exists since the excluded hyperplanes form a finite union. This is a Vandermonde system, so the \(T_j\) determine every partial trace. On a generic conjugacy family the zeroth and first moments are fixed. The remaining moments have collective differential rank exactly \(\rho-d\). Hence a positive-dimensional family is invisible even to **all central translates of the adjoint character** if and only if \(\rho=d\). Otherwise a finite list of higher trace derivatives detects exactly its remaining partial-trace variation. The total excess can exceed this rank by \(t-\rho\), the dimension of a general common partial-trace fiber. These higher central derivatives refer to translation in the group, with the representation unchanged.

## Controls and the remaining root-specific question

* For the nonempty exceptional single-\(A_5\) family, the three remaining coordinates are \(x_2,x_3,x_4\) after the paired endpoints have been fixed. In \(E_6\), \(x_2,x_4\) are absent from every graded character. In the occupied \(E_7\) embedding, \(x_3\) is absent. All three appear in \(E_8\). The active coefficients have independent central gradients at their common zeros. Consequently \((t,\rho,d)=(3,1,1),(3,2,2),(3,3,3)\) respectively. Even translating by every central element cannot distinguish the two free parameters in \(E_6\) or the one in \(E_7\) by adjoint traces. [Root computation](SINGLE_A_LEVI_BRANCHING.md) For the mixed \(E_7/A_5+A_1\) case the vertical critical scheme at its contributing central point has dimension two: the derivative in the additional \(SL_2\) trace first fixes one combination of \(x_2,x_4\). The central derivative fixes the other. Hence \((t,\rho,d)=(2,1,1)\), and only \(x_3\) remains free. [Direct calculation](E6_E7_TWO_FACTOR_EXCESS.md)
* All occupied classical generic fibers and all occupied \(A_2^t\) generic fibers have \(e=0\), so \(t=\rho=d\) for every contributing branch. The cubic degree of a branching character by itself forces neither kind of excess. [Classical proof](CLASSICAL_ADJOINT_FIBERS.md) · [Two-factor proof and boundary exclusions](A2_PAIR_BOUNDARY_AUDIT.md)
* To see the need for both summands in the polynomial argument, take \(\Phi=(z-1)x+(z-1)^2 y^3\) and a third unused variable \(w\). Its relative critical ideal is exactly \((z-1)\). At \(z=1\) the moment equation is \(x=c\). The coordinate \(w\) is invisible to every packet. Varying \(y\) changes the three partial coefficients by a multiple of \((1,-2,1)\), the affine dependence of the weights \(0,1,2\). The second central derivative detects it. This example is a polynomial control. The [all-type classification](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) rules out this second mechanism on every contributing adjoint branch. Each of the three positive-excess cases has an absent fundamental character, including the mixed \(E_7/A_5+A_1\) Levi. Thus \(\rho=d\) on every contributing adjoint branch. The excluded \(E_6/A_4\) locus in the [independent audit](ADJOINT_NORMAL_PACKET_AUDIT.md) illustrates why dominance is needed for that conclusion.

The [exact check](tools/audit_adjoint_partial_traces.py) verifies these rank statements for the exceptional positive-excess controls and the nonlinear polynomial control. The normal derivative theorem supplies the structural existence test. The trace filtration and exact sequence describe the surviving dimensions and do not assert publication priority.
