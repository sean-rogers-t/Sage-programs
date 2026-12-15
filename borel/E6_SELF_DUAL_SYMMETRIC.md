# Diagram folding settles every strictly dominant self-dual E6 weight

Take a simple simply connected group of type \(E_6\) over \(\mathbb C\). Let the positive Dynkin labels in Bourbaki order satisfy \(\lambda_1=\lambda_6,\ \lambda_3=\lambda_5\). Write \(m\) for the effective generic degree of the trace-projection Springer–Cayley map. Then the effective geometric inverse group is \(S_m\). On the \(3m\) actual points the group is
\[
        \ker((\mathbb Z/3)^m\xrightarrow{\sum}\mathbb Z/3)\rtimes S_m .
\]
Both results hold with and without the Weyl marking, hence the latter is also the Lie algebra answer. This is an internal deduction.

Self-duality forces trivial central character since the center has order three. Thus the effective torus has lattice \(Q\) and is unpaired. By [the regular theorem](REGULAR_LIFT_AND_SIGN.md) we have every even permutation with all shifts of trivial total. By [the total rules](UNIFORM_MONODROMY_TRANSFER.md) the total stays trivial, including after Weyl return. We prove oddness. The [weight formula](https://arxiv.org/abs/1701.01538) allows us to use the log gradient of the actual character. We retain its transverse derivatives in the full six-dimensional space.

## An extra symmetry from the diagram

Let \(\delta\) be the nontrivial diagram automorphism. The character is invariant under it, hence its gradient is equivariant. This is the extra ingredient that currently requires self-duality. The [Weyl parity proof](WEYL_PARITY_THEOREM.md) applies unchanged to commuting involutions among these enlarged symmetries. The whole fixed subgroup \(T^\delta\) is a torus since the simple roots form a basis permuted by \(\delta\). Its character lattice identifies with the orthogonal projection of \(Q\) to the fixed space.

Identify projected simple roots at \(2,4,\{3,5\},\{1,6\}\) respectively with
\[
         e_2-e_3,\quad e_3-e_4,\quad e_4,\quad
                        (e_1-e_2-e_3-e_4)/2 .
\]
These have the correct Gram matrix, giving the F4 lattice. Each long root lifts to one fixed root. Each short root lifts to two orthogonal roots exchanged by \(\delta\), whose sum is twice their projection. One can check the statements directly by listing the 72 roots, as in the [folding and inequality verifier](tools/audit_e6_peak.py). Each folded simple reflection lifts to the product of the corresponding commuting reflections. On the subgroup they generate the fixed-space action is faithful because its kernel fixes the regular Weyl vector. Thus the three commuting sign changes on positions \(2,3,4\) lift to commuting involutions also commuting with \(\delta\).

For these four involutions the **entire** common fixed subgroup is the single torus with primitive axis
\[
                         a=\omega_1+\omega_6=2e_1 .
\]
Indeed on the folded lattice the sign-change differences generate the ordinary integral lattice in the last three coordinates (use half roots). This is the whole kernel of pairing with \(a\), which takes value one on a half root. The compact circle has period \(2\pi\).

## A peak for the restricted character

Use the notation of the [compact E7 proof](E7_REGULAR_SYMMETRIC.md) with this new axis. Sample a weight \(\mu\) according to normalized multiplicity, put \(X=(\mu,a)\), \(\sigma^2=E X^2\), \(U=X/\sigma\), \(M_j=E U^j\). The gradient is on the fixed line and its normalized compact component at \(\exp(i\theta a)\) is \(f(t)=E[U\sin(tU)]\) with \(t=\sigma\theta\). The [E6 moment proof](E6_AXIS_MOMENTS.md) gives
\[
 \sigma^2\ge12,\qquad 2.875\le M_4\le2.925,\quad
 13.20\le M_6\le13.967,\quad81.32\le M_8\le91.8,\quad M_{10}\le765.
\]
Now \(f(1)\ge1-M_4/6+M_6/120-M_8/5040>0.60\). Also \(f'(0)=1\), and \(f''(t)\le-t(M_4-t^2M_6/6)<0\) through \(1.08\) for positive \(t\). From \(1.08\) to \(1.5\),
\[
       f'(t)\le1-2.875t^2/2+13.967t^4/24-81.32t^6/720+765t^8/40320<0 .
\]
From \(1.5\) to \(1.91\) the sine majorant proved in the E7 note gives
\[
       f(t)\le t-2.875t^3/6+13.967t^5/120
                -0.87\cdot81.32t^7/5040+765t^9/725760<0.60 .
\]
The verifier checks the polynomial inequalities by Bernstein coefficients and independently counts real roots. On the whole interval \(0\le t\le1.91\) use \(f(t)\ge-t/4>-0.60\).

For \(1.91/\sigma\le\theta\le\pi/2\) use the diagonal of the two commuting root groups at \(e_1\pm e_2\). The [sine kernel bound](E8_REGULAR_SYMMETRIC.md) gives
\[
                   |f(t)|\le1.08/(\sigma\sin\theta)<0.60
\]
by the cubic sine lower bound at the left endpoint.

For \(\pi/2\le\theta\le\pi\) take the eight projected half roots with positive first coordinate. The average of their **doubled** vectors is \(a\). Each doubled vector is a sum of two commuting E6 root directions. Both evaluate to one on \(a\), so the compact \(SU_2\) angles for their product have sine of absolute value at least \(1/\sqrt2\). Complementary phases are constant along their sum. We bound the normalized character derivative along each sum by \(1.60\), before dividing by \(\sigma\). Indeed it is enough by restriction to bound the derivative of a product of two normalized sine kernels, both arguments moving at unit speed.

* A trivial factor leaves at most \(1.08\sqrt2\). A dimension-two factor has value of modulus at most \(1/\sqrt2\) and derivative at most one. Every factor of higher dimension has modulus at most \(\sqrt2/3\) and derivative at most \(1.08\sqrt2\).
* For two nontrivial factors the resulting bounds are respectively \(\sqrt2,\ 1.08+\sqrt2/3,\ 4(1.08)/3\), each below \(1.60\).

Averaging these directional derivatives gives \(|f(t)|<1.60/\sqrt{12}<0.60\). Oddness now shows that the large strict maximum is unique on the entire circle.

## Return to the E6 map

As in E7, polarize the fourth moment on the **full E6 space**. Its invariant quartics are multiples of the square of the quadratic form, by the [basic degrees](https://arxiv.org/abs/1808.01966). At the maximum \(0<t_*<1.08\), the transverse second moment with cosine factor in any variance-one direction is at least \(1-M_4t_*^2/6>0\). Mixed terms with the axis vanish by the common fixed-space property. Thus the maximum gives an ordinary fold in the full problem. Compact parity gives an odd number of general folds over this nonconical branch. The [simply laced determinant proof](ADE_REGULAR_DETERMINANT.md) supplies the ramification hypotheses and escape is conical. Therefore the meridian is odd, proving the result.

This uses the actual E6 character on the folded torus. There is no assertion that it is irreducible there or that its original Springer map has the inverse degree of an F4 representation. A non-self-dual weight need not admit the extra involution, so the same fixed-circle proof does not apply to all E6 weights.
