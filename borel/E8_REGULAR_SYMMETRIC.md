# Every strictly dominant E8 character has symmetric inverse monodromy

## Statement

Let \(G\) be complex of type \(E_8\). Let every Dynkin label of \(\lambda\) be positive, and let \(N_\lambda\) be the generic degree of the corresponding [Springer–Cayley map](https://arxiv.org/abs/math/0109066). Then its geometric inverse group is
\[
                              S_{N_\lambda}
\]
on the ordered Cartan, on the Weyl quotient and over the full Lie algebra. In particular there is no proper intermediate field. The unique nonconical divisorial branch in the ordered problem has an **odd** number of folds over a general point. The proof leaves their exact number open in general.

This is a project deduction. [Rogers's weight formula](https://arxiv.org/abs/1701.01538) identifies the torus map up to a linear target change with \(F=D\chi_\lambda\). The [determinant theorem](ADE_REGULAR_DETERMINANT.md) and [alternating containment](REGULAR_ALTERNATING_THEOREM.md) give all even permutations already. There are no deck identifications, since the center is trivial. The new point is a proof of oddness which uses **one circle**, independently of the number and types of singular faces. It uses the [Weyl parity theorem](WEYL_PARITY_THEOREM.md) and the [uniform character moment bounds](E8_AXIS_MOMENTS.md). See also the [independent geometric audit](WEYL_PARITY_AUDIT.md).

## One fixed circle

Use the usual roots \(\pm e_i\pm e_j\) and the half-sign vectors of even minus parity. Put \(a=2e_8=\omega_1^\vee\) in the numbering with the long D7 subsystem on nodes 2 through 8. Take \(S\) to be all even changes of sign on the first seven positions. These are commuting Weyl involutions. Their fixed line is \(\mathbb R a\). **Their whole fixed torus subgroup is connected.** Indeed for each pair \(i,j\le7\) the difference of a half root and its sign change on this pair can be any \(\pm e_i\pm e_j\). Thus the difference lattice contains the D7 root lattice. Conversely it lies in the intersection of the E8 lattice with the first seven positions, precisely that D7 lattice (integral entries with even sum). The quotient is infinite cyclic by pairing with the primitive \(a\). Hence the compact part of the fixed subgroup is exactly \(t=\exp(i\theta a)\), of period \(2\pi\).

Choose a weight at random with probability its multiplicity divided by dimension. Put \(X=\mu(a)\), \(\sigma^2=E X^2\), \(U=X/\sigma\), \(t=\sigma\theta\) for the rest of this note. By symmetry the mean vanishes. Up to a nonzero constant the restricted log gradient is
\[
                   f(t)=E\big[U\sin(tU)\big] .
\]
It is odd because the spectrum is symmetric. The character is self-dual. We shall find one simple maximum, achieved at only one point of the entire compact circle, at nonzero height.

The [moment proof](E8_AXIS_MOMENTS.md) gives the following rational bounds, with decimal endpoints exact. Write \(M_j=EU^j\).
\[
 \sigma^2\ge30,\qquad
 2.959\le M_4\le2.977,\quad
 14.40\le M_6\le14.65,\quad
 96.89\le M_8\le100.10,\quad
 M_{10}\le873 .
\]
The key simplification in obtaining them is the small number of low-degree Weyl invariants. See [Talamini, E8 basic degrees](https://arxiv.org/pdf/1808.01966#page=11). The bounds are uniform polynomial inequalities in the eight labels. The analytic proof below only needs the displayed bounds.

## A strict extremum near the identity

It suffices to work on \(0\le\theta\le\pi\) and exclude any equally large negative value there. First take \(0\le t\le1.88\).

* The global alternating Taylor bounds for sine give
\[
 f(1)\ \ge\ 1-M_4/6+M_6/120-M_8/5040>0.60 .
\]
  They follow by integration starting with \(1-\cos x\ge0\) on the positive half-line. Symmetry or absolute values handle negative \(U\).
* Up to \(t=1.06\), for \(t>0\),
\[
 f''(t)\le-t(M_4-t^2 M_6/6)<0.
\]
  Also \(f'(0)=1\).
* On \([1.06,1.5]\) the cosine upper bound gives
\[
 f'(t)\le 1-2.959t^2/2+14.65t^4/24-96.89t^6/720+873t^8/40320<0.
\]
* On \([1.5,1.88]\) the sine upper bound gives
\[
 f(t)\le t-2.959t^3/6+14.65t^5/120-96.89t^7/5040+873t^9/362880<0.60 .
\]
* On all of \([0,1.88]\) use \(\sin y\ge-y/\pi\) for \(y\ge0\), obtaining \(f(t)\ge-t/\pi>-0.60\).

The two interval inequalities can be checked entirely over the rationals by the [short verifier](tools/audit_e8_peak.py), by converting the polynomials to Bernstein form on subintervals. There is consequently a unique positive maximum in this range at \(0<t_*<1.06\), of height greater than \(0.60\), and \(f''(t_*)<0\).

## Controlling the rest of the circle without any truncation

Every normalized compact \(SU_2\) character \(p_d(s)=\sin(ds)/(d\sin s)\) satisfies
\[
           |p'_d(s)|\le 1.08/\sin s,\qquad 0<s\le\pi/2.
\]
Indeed multiply the derivative by \(\sin s\). With \(x=ds\) this is \(\cos x-(s\cot s)\sin x/x\). The multiplier \(s\cot s\) lies in \([0,1]\). At the endpoint one and \(x\ge2.5\), Cauchy gives a bound \(\sqrt{1+1/2.5^2}<1.08\). For \(0\le x\le2.5\) the nonnegative difference in the other order is \(x\int_0^1 u\sin(xu)\,du\), at most \(x^2/3-x^4/30+x^6/840<1.08\) by Taylor and monotonicity of this polynomial there.

**First half.** The axis \(a\) is the sum of the two orthogonal roots \(e_8\pm e_1\). Their root \(SU_2\)'s commute since neither sum nor difference is a root. On the diagonal \(SU_2\), the normalized character is a convex combination of the \(p_d(\theta)\). Thus for \(1.88/\sigma\le\theta\le\pi/2\),
\[
 |f(t)|\le\frac{1.08}{\sigma\sin\theta}<0.60,
\]
using \(\sigma\sin(1.88/\sigma)\ge1.88-1.88^3/(6\cdot30)\).

**Second half.** Take eight mutually orthogonal half roots summing to \(2a\). For example use the rows of the order-eight Sylvester Hadamard matrix divided by two, with the constant column last. Each row has even minus parity. The eight root \(SU_2\)'s commute. Now the normalized character is a convex combination of products \(\prod_j p_{d_j}(\theta/2)\). Each nontrivial factor has absolute value at most \(1/(2\sin(\theta/2))\le 1/\sqrt2\) for \(\pi/2\le\theta\le\pi\). With \(k\ge1\) nontrivial factors the product derivative in \(\theta\) has bound
\[
            \frac{1.08}{\sqrt2}\,k(1/\sqrt2)^{k-1}.
\]
The largest right side occurs at \(k=3\). Dividing by \(\sigma\ge\sqrt{30}\) gives less than \(0.60\). A trivial product has zero derivative. This second decomposition prevents a spurious loss of control near the half-turn.

## Transverse regularity and conclusion

Take any real transverse unit vector and write \(V\) for that weight coordinate normalized to variance one. By Weyl invariance of the degree-two and degree-four moment forms, both are scalar multiples of the respective powers of the Euclidean norm. Polarizing the quartic gives \(E(U^2 V^2)=M_4/3\). Consequently at the maximum,
\[
           E[V^2\cos(t_* U)]\ \ge\ 1-t_*^2 M_4/6>0 .
\]
The transverse log Hessian is therefore nonsingular. The mixed block vanishes by \(S\)-symmetry. The simple maximum gives an ordinary fold of the full complex map. There is no other compact fixed point over that value, by the strict inequalities and oddness.

Apply compact Weyl parity. The involution there acts on complex solutions by \(t_{\rm torus}\mapsto1/\bar t_{\rm torus}\), so compactness was needed only on the fixed subgroup. Other solutions, including those degenerating at infinity, cannot change the parity. The branch is nonconical and generically consists of folds by the determinant theorem. There is no escape above its generic point. Its meridian is odd. Together with alternating containment this proves the symmetric group on all bases. Point stabilizers are maximal, which gives the intermediate-field assertion.

## A separate algebraic check

The [one-variable algebraic verifier](tools/check_e8_weyl_parity.py) uses the complex version of the theorem. It computes the axis restriction and transverse second derivative from a D7 Weyl quotient, then looks for one simple critical argument at a good prime with nonzero transverse value and a critical value distinguished even over the algebraic closure. For the gcd check clear Laurent powers. Both end coefficients of the critical polynomial are units at that prime, so no other characteristic-zero critical point can hide at zero or infinity. The simple root lifts uniquely, and uniqueness of its value follows by reduction. For example for labels \((2,2,2,2,5,2,2,2)\) it finds argument 907 modulo 1009. This is an independent check on specified inputs, not the reason for uniformity. The moment and compact arguments are essential to the present uniform proof.

For multiple weights the [simultaneous theorem](REGULAR_LIFT_AND_SIGN.md) supplies independent alternating actions. Whether the signs are independent requires comparing branch and escape characters between the maps. Individual surjectivity does not settle this.
