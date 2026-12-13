# An odd nonconical meridian for every regular \(F_4\) character

## Result

Fix the complex simple group of type \(F_4\), and let **every** Dynkin label of \(\lambda\) be positive. Then the inverse monodromy of the character's [Springer–Cayley map](https://arxiv.org/abs/math/0109066) contains an odd permutation, already on the ordered base. More precisely a meridian of a nonconical branch is odd. This needs **no** prior classification of the critical determinant.

Consequently the group is **symmetric on all three bases** wherever the [alternating theorem](REGULAR_ALTERNATING_THEOREM.md) applies. This includes all regular weights satisfying the [double-bond gcd conditions](BC_EDGE_GCD_DETERMINANT.md) and the regular family in the [stretched \(F_4\) theorem](STRETCHED_F4_DETERMINANT.md). With shifted labels \(P_i=\langle\lambda+\rho,\alpha_i^\vee\rangle\) numbered from the long end, the former conditions are
\[
 \gcd(P_2,P_3)=\gcd(P_1,P_2,P_3,P_4),\qquad
 \gcd(2P_2,P_3)=\gcd(2P_1,2P_2,P_3,P_4).
\]
There is no translation or inversion deck factor here. An odd permutation alone does not supply alternating containment, and does not count the folds exactly.

These are project deductions. We use [the torus formula](https://arxiv.org/abs/1701.01538), the [fixed-subgroup parity criterion](WEYL_PARITY_THEOREM.md) and its [weighted version](WEYL_PARITY_AUDIT.md), and the compact-moment strategy of the [\(E_8\) proof](E8_REGULAR_SYMMETRIC.md). The tail estimate here uses noncommuting root subgroups, one at a time. The [exact checks](tools/audit_f4_axis.py) are reproducible by running

~~~sh
sage -python tools/audit_f4_axis.py
~~~

## The fixed circle and why it suffices

Use the roots \(\pm e_i\), \(\pm e_i\pm e_j\), and all the half-sign vectors in four orthonormal coordinates. Let \(a=2e_1\), a short-root coroot. The elementary abelian subgroup of independent sign changes on coordinates two through four fixes exactly the axis of \(a\). Its fixed subgroup on the torus is connected. Indeed differences of a half root and its image under one such reflection include each \(e_i\) for \(i>1\). These span the lattice on the perpendicular hyperplane since every root-lattice vector is integral or entirely half-integral. The quotient lattice is detected by the primitive pairing with \(a\). Thus the whole fixed compact locus is the single circle \(\exp(i\theta a)\), of period \(2\pi\).

It suffices to find a nonzero scalar gradient value on this circle with a unique compact fixed preimage that is a simple critical point on the circle and has nonsingular transverse Hessian. Alternatively the complex version works if uniqueness holds just among critical arguments on the complex fixed one-torus, including noncompact ones. In both cases the specified point is an ordinary fold, with normal along the fixed axis and target transverse to the radial direction in the sense that the radial vector is not tangent to the branch.

Here one uses parity with **ramification weights** \(e-1\) on all components above the resulting branch. The specialization proof works on that invariant weighted zero-cycle. Every limiting torus point satisfies the same conormal condition by generic separability. The chosen ordinary fold contributes exactly one. Thus all other contributions together are even, including possible components not known to be generically ordinary. There is no divisorial escape at the general point of the branch, by the [logarithmic residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Hence the sign really is odd.

## Character moments

As in the [moment construction](E8_AXIS_MOMENTS.md), put \(x=\lambda+\rho\), let \(X=(\mu,a)\) with weights sampled by normalized multiplicity, and write
\[
    \sigma^2=\mathbb E X^2=\frac{(x,x)-39}{13}\ge9,\qquad
    U=X/\sigma,\qquad M_j=\mathbb E U^j .
\]
All characters here are self-dual. We detail how the checker obtains exact polynomial inequalities without bounding infinitely many weights by a finite sample.

Divide the formal Weyl alternant in \(x,y\) by the two positive root products, normalize the constant term to one, and put \(y=t a\). The resulting coefficients \(B_j(x)\) of \(t^{2j}/(2j)!\) are homogeneous invariants of degree \(2j\) by alternation. Through degree ten take monomials of the specified degree in \(Q=(x,x)\), \(S_6,S_8\), where \(S_k=\sum_{\beta>0,\ {\rm long}}(\beta,x)^k\). The standard [basic invariant degrees \(2,6,8,12\)](https://arxiv.org/pdf/2508.16156#page=4) give the required dimension. The evaluations on \(\rho,\rho+\omega_i\), \(1\le i\le4\), have full column rank in each degree. Thus these evaluations determine all coefficients exactly.

To obtain them, for the 24 conjugates \(u\) of \(a\), use
\[
 N_x(t)=\sum_u
    (-1)^{\#\{\beta>0:(\beta,u)<0\}}
    \left(\prod_{\beta>0,\ (\beta,u)=0}(\beta,x)\right)e^{t(u,x)}.
\]
This is the leading transverse alternant after grouping over the stabilizing \(B_3\), exactly as in the linked moment derivation. There are nine positive perpendicular roots, leaving exponent \(24-9=15\). Hence
\[
 B_j(x)=(2j)![t^{15+2j}]N_x/[t^{15}]N_x,
 \qquad
 m_j=B_j(x)-\sum_{k<j}\binom{2j}{2k}m_k B_{j-k}(\rho).
\]
Here \(m_0=1\) and \(m_j=\mathbb E X^{2j}\) by dividing the two normalized series in the Weyl formula. In particular \(B_1=Q/13\), and \(Q(\rho)=39\). The converse check evaluates ungrouped alternants as explained below.

In Dynkin coordinates \(x_i=2+y_i\), \(y_i\ge0\), every coefficient of \(\sigma^{2j}=m_1^j\) through degree \(2j\) is strictly positive by the inverse metric. The coefficient comparisons for \(m_j/m_1^j\) give, among others,
\[
 76/27\le M_4\le26/9,\qquad
 M_6\le14534/1071 .
\]
Every real transverse unit direction gives another weight variable \(V\) normalized to variance one. Since quadratic and quartic invariant forms are unique up to scale, polarization yields \(\mathbb E(U^2V^2)=M_4/3\).

## Unique compact peak when \(\sigma^2\ge15\)

On the compact fixed circle the scalar gradient up to a nonzero constant is
\[
              f(t)=\mathbb E[U\sin(tU)],\qquad t=\sigma\theta .
\]
First restrict to \(0\le t\le1.96\). The following are exact rational inequalities. Use the sine upper polynomial and its lower truncation
\[
 P(t)=\sum_{j=0}^4 \frac{(-1)^j M_{2j+2} t^{2j+1}}{(2j+1)!},
 \qquad P_-(t)=P(t)-M_{10}t^9/9!.
\]
Successive integration of \(1-\cos z\ge0\) on the nonnegative half-line gives the global alternating Taylor bounds, hence \(P_-\le f\le P\) and \(f'\le P'\). The checker proves the following inequalities jointly, keeping correlations among the moments.

* \(P_-(1)>0.612\).
* \(P'(t)<-0.074\) on \([1.08,1.45]\).
* \(P(t)<0.529\) on \([1.45,1.96]\).

To reproduce them multiply each by \(m_1^5\), replacing \(M_{2j}\) by \(m_j m_1^{5-j}\) in the numerator. Bound each coefficient in \(y\) after dividing by the corresponding strictly positive coefficient of \(m_1^5\). For an interval subdivide it into eight equal pieces and take every degree-nine Bernstein coefficient on each. Explicitly if \(p(A+(B-A)z)=\sum c_k z^k\), the coefficients on that piece are
\(\sum_{k\le i} c_k\binom i k/\binom9k\), \(0\le i\le9\).
The nonnegative binomial basis sums to one. The resulting upper and lower bounds therefore apply on the whole stated parameter ranges.

For \(0<t\le1.08\),
\[
 f''(t)\le-t(M_4-t^2 M_6/6)<0 .
\]
Since \(f'(0)=1\), there is one simple maximum before \(1.08\), higher than \(0.60\). Negative values cannot tie it on the tested interval. Indeed \(\sin y\ge-y/4\) for \(y\ge0\), by splitting at \(\pi,4\) and using \(\sin y\ge-(y-\pi)\) between. Thus \(f(t)\ge-t/4\).

For the rest of \(0\le\theta\le\pi\), use the elementary \(SU_2\) estimate from the [compact proof](E8_REGULAR_SYMMETRIC.md)
\[
    \left|\frac{d}{ds}\frac{\sin(ds)}{d\sin s}\right|
                \le 1.08/\sin s,\qquad 0<s<\pi,
\]
extended past \(\pi/2\) by symmetry. On a coroot circle this bounds the corresponding directional derivative of the normalized character. It still bounds that derivative **with an arbitrary extra compact torus element orthogonal to the root in the argument**. Such an element centralizes the root subgroup. It acts unitarily on the multiplicity spaces of the \(SU_2\) decomposition, so its trace has modulus at most their dimension.

1. For \(1.96/\sigma\le\theta\le\theta_0=2\arccos(1/4)\) use \(a\) itself. Then \(|f|\le1.08/(\sigma\sin\theta)<0.60\). For the lower endpoint use \(\sigma\sin(1.96/\sigma)\ge1.96-1.96^3/54\). At the upper endpoint \(\sin\theta_0=\sqrt{15}/8\), enough when \(\sigma^2\ge15\).
2. For \(\theta_0\le\theta\le\pi\) take the eight half roots \(\beta\) with positive first entry. Their coroots sum to \(4a\) and the orthogonal projection of \(a\) onto each such line is \(\beta^\vee/2\). Thus \(a\theta\) consists, for that derivative, of angle \(\theta/2\) on the coroot circle plus a commuting transverse term. By **adding derivative bounds**, with no simultaneous branching assumption, we obtain
\[
      |f|\le \frac{2\cdot1.08}{\sigma\sin(\theta/2)}
             \le\frac{8\cdot1.08}{15}<0.60 .
\]

Oddness of \(f\) now proves uniqueness on the whole circle. At this maximum \(t_*\) the normalized transverse Hessian in every tested direction is
\[
          \mathbb E[V^2\cos(t_*U)]\ge1-t_*^2 M_4/6>0.
\]
This proves the required compact fold test.

## The ten small cases, checked in two ways

If \(\sigma^2<15\), the gap \(Q(x)-Q(2\rho)\) is less than 78. Each unit increase of a label costs at least \(4\min_i(\rho,\omega_i)=22\). Thus enumerate labels one through four. The following exact tests exhaust the resulting possibilities.

On the complex fixed circle use Laurent coordinate \(z=e^t\). Compute the restricted character \(p\) and a transverse log Hessian entry \(u\) on a unit vector. The full transverse matrix is scalar by \(B_3\)-symmetry. For \(p\) divide \(N_x\) by \(N_\rho\). For \(u\) use the second derivative quotient rule, assigning to each summand of \(N_x\) its transverse second coefficient multiplier
\[
                \frac{Q(x)-(u'\!,x)^2/4}{21}
\]
where \(u'\) denotes that summand's orbit vector. Indeed after transverse root-product division the normalized quadratic term in the transverse alternant is isotropic. Applying the Euclidean Laplacian to that alternant multiplies it by the squared transverse length in the numerator here. The perpendicular root product is harmonic by alternation and has degree nine, so the factor for a unit second derivative is \(3+2\cdot9=21\). First derivatives of the divided transverse alternant vanish by symmetry. Use the same rule for the denominator.

Write \(g=z\partial_z p,\ j=z\partial_z g\). The table lists a prime and a nonzero argument modulo that prime where \(j\) has a simple zero, \(g,u\) are nonzero, and the gcd of \(j\) with \(g\) minus the indicated argument's value is linear, after clearing monomial denominators. Both ends of the cleared \(j\) remain nonzero. The simple root lifts in characteristic zero. Every competing root would reduce somewhere on this same nonzero torus, contradicting the gcd and simple reduction. Thus the complex fixed criterion applies.

| labels | prime | argument |
|---|---:|---:|
| \(1,1,1,1\) | 1013 | 729 |
| \(1,1,1,2\) | 1013 | 242 |
| \(1,1,1,3\) | 1019 | 229 |
| \(1,1,1,4\) | 1009 | 757 |
| \(1,1,2,1\) | 1019 | 530 |
| \(1,1,2,2\) | 1013 | 645 |
| \(1,2,1,1\) | 1009 | 855 |
| \(2,1,1,1\) | 1069 | 817 |
| \(2,1,1,2\) | 1033 | 622 |
| \(3,1,1,1\) | 1021 | 673 |

For an independent check, evaluate the full 1152-term alternant along \(ta+s b\), \(b=(0,1,2,4)\), using coefficients of \(s^9,s^{11}\) directly. Their ratio after the transverse division uses the factor \(2/(11\cdot10\|b\|^2)\) on the eleventh powers relative to the ninth. The checker verifies both arrays agree with the grouped calculation up to the same scalar independent of the argument. This also checks all interpolation samples above. Finally form the value resultant over \(\mathbb Q\) of the cleared \(j\) with \(z^h(g-v)\), \(h\) the Laurent pole order. Interpolation in \(v\) through degree \(\deg j_{\rm cleared}\) is exact by the product formula. Discard zero, repeated roots and values attained at zeros of \(u\) using another resultant. A positive-degree factor remains in **every** row. Thus the separation test also passes directly in characteristic zero, with no prime selection.
