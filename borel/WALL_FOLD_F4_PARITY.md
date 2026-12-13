# An odd meridian for every nonzero F4 highest weight

**Theorem.** For the Springer–Cayley map attached to **any** nontrivial irreducible of complex \(F_4\), the geometric inverse group on the ordered Cartan contains an odd permutation. A meridian about a nonconical branch realizes it. The conclusion persists on the simultaneous Weyl quotient and Lie algebra bases. There are no central packets to restore. Together with [E6](WALL_FOLD_E6_PARITY.md), [E7](WALL_FOLD_E7_PARITY.md), [E8](WALL_FOLD_E8_PARITY.md) and the [rank-two results](RANK_TWO_JOINT_MONODROMY.md), this removes the sign obstruction for individual exceptional irreducibles in all types.

The following is a project deduction extending the [strict F4 argument](F4_WEYL_PARITY.md). The representation input is the Weyl formula and [Rogers's weight formula](https://arxiv.org/abs/1701.01538) for the [Kostant–Michor map](https://arxiv.org/abs/math/0109066). Use covector coordinates \(F=D\chi\), differing by fixed trace normalization. Oddness suffices wherever alternating containment is available. This argument does not supply alternating containment or isolate a single fold over the general point of the branch.

## How the strictness hypothesis is removed

In the standard Euclidean coordinates take the short coroot \(a=2e_1\) and the independent sign changes on the last three coordinates. Their whole fixed torus is the axis circle complexified. Indeed sign differences on half roots generate the entire perpendicular intersection with the character lattice, and the cocharacter \(a\) is primitive. The compact period is \(2\pi\). On this circle the gradient lies on the axis and the mixed Hessian entries vanish. All representations here are self-dual.

For weights \(\mu\) chosen with multiplicity divided by dimension, set
\[
 X=(\mu,a),\quad \sigma^2=EX^2,\quad U=X/\sigma,\qquad
 M_j=EU^j,\quad t=\sigma\theta,\quad f(t)=E[U\sin(tU)] .
\]
We claim that the positive maximum of this normalized axial gradient is unique on the full compact circle, attained at \(0<t_*<1.35\), with \(f''(t_*)<0\) and nonsingular transverse Hessian. Here is the exact verification.

* For the moment polynomials use the [F4 derivation](F4_WEYL_PARITY.md). In particular
  \(\sigma^2=((\lambda+\rho,\lambda+\rho)-39)/13\).
  The raw moment identities are polynomial identities from the alternating expansion. Replacing a label by zero in them is legitimate. Transferring an old inequality proved on a smaller cone by mere substitution would require a new justification.
* Use the [common initial interval tests](WALL_FOLD_E7_PARITY.md) with \(h=1.07,\ c=0.605,\ T=2.22\). Recompute all their polynomial inequalities by multiplying by \((\sigma^2)^5\) and using the Bernstein and coefficient checks there. For the first three labels in turn use the chart where the indicated label is one plus a nonnegative variable and the remaining labels are nonnegative. For the fourth label use **two** plus a nonnegative variable instead. The only nonzero weight omitted is \(\omega_4\), included in the finite check below. Starting this last chart at one fails the uniform derivative test. Every required polynomial on the four specified charts has nonnegative coefficients and strictly positive constant.
* For \(\sigma^2\ge15\), these tests give a unique nondegenerate positive maximum on \(0\le t\le T\), of value greater than \(c\), attained before \(h\). Negative values there have smaller absolute value. Also \(1-h^2M_4/6>0\), so the transverse estimate by quartic polarization is positive. For the remaining half-circle use the two tail bounds of the F4 proof. Up to \(\theta_0=2\arccos(1/4)\), starting at \(T/\sigma\), the root \(SU_2\) bounds \(|f|\) by \(1.08/(\sigma\sin\theta)<0.60\), using the two endpoints. From \(\theta_0\) to \(\pi\) use the eight half roots with positive first coordinate. Their coroots sum to \(4a\). Projecting onto each such line gives half its coroot. Bound each directional derivative separately by restriction to that root subgroup with a commuting transverse phase, then add. This gives \(2(1.08)/(\sigma\sin(\theta/2))\le8(1.08)/15<0.60\). Oddness of \(f\) gives the assertion on the full circle.
* There are exactly 183 nonzero weights with \(\sigma^2<15\), enumerated recursively by adding fundamental weights in nondecreasing index order until the strictly increasing quadratic quantity reaches the cutoff. The smallest variance is \(12/13\). For these cases compute the full axial character by transverse alternant cancellation. Use the Chebyshev test in Section 4 of the [E7 argument](WALL_FOLD_E7_PARITY.md). Exact real algebraic comparison of all stationary candidates gives a unique positive maximum with negative second derivative. It checks \(M_4<3\) and
  \[
       \cos\theta_*>1-w/2+w^2/24,\qquad w=1.35^2/\sigma^2 ,
  \]
  with \(0<\theta_*<\pi\). Hence \(t_*<1.35\) and \(1-t_*^2 M_4/6>0\), again enough for the transverse estimate.

The full critical point is an ordinary fold by transverse elimination, and its axial normal pairs nontrivially with its value. The [weighted compact parity argument](WEYL_PARITY_AUDIT.md) now proves the assertion. In detail, count every generic ramified inverse over this branch with weight \(e-1\). The sign subgroup and compact conjugation preserve the chosen smooth image germ. Nonfixed orbits in successive specialization contribute even degree. A fixed escaping contribution would have a nonzero invariant order perpendicular to the limiting target by the residue of \(d\chi=F\cdot d\log t\), impossible on this axis. Thus every fixed contribution reduces to a compact fixed preimage. The unique maximum supplies the sole possibility, and simple lifting from that fold supplies multiplicity one. Nonconicality excludes divisorial escape over a general point by the same residue calculation. Therefore the weighted degree is exactly the meridian sign exponent and is odd.

## Independent check

The [verifier](tools/check_wall_fold_f4.py) uses Sage exact arithmetic. The common interval code is shared with E6 and E7. Its moment input compares the grouped alternant with an independent sum over the 1152 Weyl elements on all interpolation rows.

~~~sh
sage -python tools/check_wall_fold_f4.py
sage -python tools/check_wall_fold_f4.py --independent
~~~

The second run tests the 183 small weights again for the odd-meridian conclusion, using [the earlier algebraic routine](tools/audit_f4_axis.py). It computes transverse derivatives independently, eliminates the critical argument by a rational resultant to isolate a simple nonzero value, and tests a simple residue-field witness with no other critical argument over that value. These tests may identify different folds from the compact maximum.
