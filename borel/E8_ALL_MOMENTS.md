# D6 fourth moments of the E8 corner function

## Result

Use the [E8 corner](E8_ALL_COMPETITOR.md) over the reals with
ordinary nonnegative integral Dynkin labels \(d_i\), retaining
D6 on \(2,\ldots,7\). Require its retained weight \(\mu\ne0\).
A weight with all its positive Dynkin labels supported only
on the two omitted nodes, has no invertible retained log gradient.
Use squared root length two and
\[
 a=(4,5,7,10,8,6,4,2)d,\qquad b=(2,3,4,6,5,4,3,2)d,\qquad A=a+b.
\]
Let \(H=\chi_\mu\), \(R=H U_1^a U_8^b\),
\(\xi=\nabla\log H(Z)\) and \(g(\xi)=R(Z)^{1/A}\).
The first layers \(H U_i\) are the two tensor sums of
[the D6 reduction](WALL_E8_JOINT.md), §1.

**Theorem.** If the quadratic term of \(g\) at zero vanishes,
its homogeneous quartic \(g_4\) has **strictly positive radial
coefficient** in the decomposition into a multiple of
\(\|\xi\|^4\) and a quartic harmonic for the D6 radial Laplacian.
In particular \(g_4\ne0\). For every retained nonzero weight,
\(g\) is nonconstant on the vector axis. This includes \(d\omega_7\),
where it tends to zero at the endpoint of that axis.

The quartic assertion does not require \(g\) to be minimized at
zero. A positive radial coefficient by itself permits an indefinite
quartic. We make no uniform assertion that its harmonic coefficient
is nonzero or that the quartic alone is nonzero on the vector axis.
The theorem concerns \(g\) as normalized above. Multiplying the
function by a negative scalar would reverse the stated sign.

The proof is a project deduction from the Weyl character and
dimension formulas, the minuscule tensor rule and the first-layer
description. It uses a small exact low-weight exclusion with two
independent checks.

## 1. Two Casimir moments

Use orthogonal coordinates in D6 with the chain \(7,6,5,4\),
tips \(2,3\) corresponding to \(e_5-e_6,e_5+e_6\). Put
\[
 \rho=(5,4,3,2,1,0),\qquad
 \nu_1=(1/2,\ldots,1/2),\quad \nu_8=e_1,\qquad
 \kappa_\tau=(\tau,\tau+2\rho).
\]
Write \(\kappa=\kappa_\mu\), \(q_i=\kappa_{\nu_i}\),
so \(q_1=33/2,\ q_8=11\). Put \(X=\mu+\rho\) and \(P(Z)=\|Z\|^2\).
The radial Laplacian is
\[
 \mathcal D=\Delta+2\sum_{\alpha>0}\partial_\alpha/\alpha(Z)
           =\pi^{-1}\Delta\,\pi,\qquad
 \pi(Z)=\prod_{j<k}(Z_j^2-Z_k^2).
\]
Here the right-hand operator multiplies by \(\pi\) before applying
\(\Delta\). The alternant \(\pi\) is harmonic by degree. Since
there are 30 positive roots, \(\mathcal DP=2D\) and
\(\mathcal D(P^2)=4(D+2)P\) for \(D=66\).

Normalize the alternating exponential
\[
 F_X(Z)=\mathrm{const}\,
 \frac{\sum_{w\in W(D6)}\det(w)\exp((wX,Z))}
      {\pi(X)\pi(Z)}
\]
to have constant one. The constant depends only on the type.
Indeed the numerator is alternating separately in both arguments,
with first nonzero homogeneous part proportional to
\(\pi(X)\pi(Z)\), as seen by applying \(\pi(\partial_Z)\) at zero.
Thus \(F_X\) is analytic, \(\mathcal D F_X=P(X)F_X\) and
\(\chi_\mu/\dim V_\mu=F_X/F_\rho\).

If \(F\) is a probability mixture of the \(F_X\)'s and \(p=P(X)\)
is the resulting random variable, then
\[
 \mathcal D\log F(0)=\mathbb E p,\qquad
 33\mathcal D^2\log F(0)=33\operatorname{Var}(p)-(\mathbb E p)^2 .
 \tag{1}
\]
Indeed the quadratic term of \(F\) is
\((\mathbb E p)P/(2D)\) by invariance. The fourth term of its
logarithm is the fourth term of \(F\) less half the square of
that quadratic. Apply the two displayed Laplacian formulas.
All odd terms vanish by \(-1\in W(D6)\).

For \(i=1,8\) decompose \(V_\mu\otimes V_{\nu_i}\), deleting
the top summand \(V_{\mu+\nu_i}\) exactly when \(d_i=0\).
Use the dimensions of the remaining summands as weights.
Let \(t_i,V_i\) be the mean and variance of
\(\kappa_\tau-\kappa\) for a remaining highest weight \(\tau\).
In particular an undeleted tensor has
\[
                 t_i=q_i,\qquad 33V_i=2\kappa q_i.              \tag{2}
\]
To verify (2), its normalized character is both the mixture
of normalized summands and the product of the two normalized
characters. Apply (1) to their logarithms and use
\(P(\rho)=55,\ P(X)=\kappa+55\).
After deletion let \(r_i\) be the dimension of the removed
summand divided by the total remaining dimension, and otherwise
set \(r_i=0\). With \(u_i=2(\mu,\nu_i)\), the top shift is
\(q_i+u_i\). Splitting the first two moments into that point
and its complement gives
\[
 t_i=q_i-r_i u_i,\qquad
 33 V_i=(1+r_i)(2\kappa q_i-33 r_i u_i^2).                    \tag{3}
\]

Write \(a_1=a,\ a_8=b\). Applying (1) to \(R\) gives
\[
 c=\mathcal D\log R(0)=\kappa+\sum_i a_i t_i.
\]
The inverse of the derivative of \(\xi\) at zero is
\((66/\kappa)I\), by (1) for \(H\). Thus the quadratic term
of \(g\) vanishes exactly when \(c=0\). Under that condition
\[
 \begin{split}
 J=33\mathcal D^2\log R(0)
 &= -\kappa^2-110\kappa+
       \sum_i a_i(33 V_i-2(\kappa+55)t_i-t_i^2)\\
 &=\kappa^2+\sum_i a_i(33V_i-t_i^2).                           \tag{4}
 \end{split}
\]
In degree four the invariant ring is spanned by \(P^2\) and
\(\sum Z_j^4\), by even sign changes and permutations.
A radial harmonic generator is
\(\sum Z_j^4-(23/68)P^2\), since the first term has radial
Laplacian \(92P\). Only the coefficient of \(P^2\) in this
decomposition contributes to (4), with positive multiplier
\(33\cdot8D(D+2)\). At \(c=0\), passing to \(g_4\) multiplies
the quartic of \(\log R\) by the positive number
\(g(0)(66/\kappa)^4/A\). It suffices to show \(J>0\).

## 2. Bounds independent of the Dynkin labels

The minuscule tensor shifts are \(\tau=\mu+\delta\) with
\(\delta\in W\nu_i\) and \(\tau\) dominant. Thus
\[
     \kappa_\tau-\kappa=2(X,\delta)+\|\delta\|^2 .
\]
In particular
\[
       t_i\le q_i,\qquad
       t_i<0\quad\Longrightarrow\quad
              t_i^2<4\|\nu_i\|^2(\kappa+55).                   \tag{5}
\]
The first inequality follows from (3), the second by
Cauchy–Schwarz. Always \(b<a<2b\). Work under \(c=0\).

* If both omitted ends have positive labels, (2) gives \(c>0\)
  and this case cannot occur.
* With \(d_1>0,d_8=0\), one has \(t_8<0\). Equations (2),
  (4) and (5) give
  \[
      J\ge \kappa^2+a(33\kappa-1089/4)-4b(\kappa+55)
        >\kappa^2+a(29\kappa-1969/4)>0
  \]
  for \(\kappa\ge17\).
* With \(d_8>0,d_1=0\), one has \(t_1<0\), so
  \[
       J\ge\kappa^2+b(22\kappa-121)-6a(\kappa+55)
         >\kappa^2+b(10\kappa-781)>0
  \]
  for \(\kappa\ge79\).
* If neither end has a positive label, put \(u=u_1,\ v=u_8\).
  Then \(a=2u+v,\ b=u+v\) by the D6 coordinates. Since
  \(u\le\sqrt{6\kappa},\ v\le2\sqrt\kappa\), both heights
  are less than \(7\sqrt\kappa\). For \(\kappa\ge576\) every
  negative \(t_i\) has magnitude less than \(3\sqrt\kappa\)
  by (5). At least one is negative. The sum \(M\) of the
  positive \(a_i t_i\) is at most \(119\sqrt\kappa\), since
  there is at most one and \(q_i<17\). The sum of absolute
  values on the negative side is \(\kappa+M\). Therefore
  \[
  \begin{split}
  J&\ge\kappa^2-3\sqrt\kappa(\kappa+M)-17M\\
   &\ge\kappa\left(\kappa-3\sqrt\kappa-357-2023/\sqrt\kappa\right)>0.
  \end{split}
  \]
  The parenthesis is positive at 576 and increasing thereafter.

## 3. Two exact low-weight exclusions

Positive outer labels are unbounded even in these small retained
ranges. Once it is specified whether each end is active, the
remaining moments depend only on \(\mu\). The expression for
\(c\) is then affine in the one positive outer label, if present.
The following checks use no upper bound on that variable.

| End labels | Retained range | Nonzero retained weights | Outcome |
|---|---:|---:|---|
| \(d_1>0,d_8=0\) | \(\kappa<17\) | 3 | Positive intercept and slope |
| \(d_8>0,d_1=0\) | \(\kappa<79\) | 90 | Positive intercept and slope |
| \(d_1=d_8=0\) | \(\kappa<576\) | 43110 | No zero |

The first [checker](tools/check_e8_all_moments.py) increases
the six retained Dynkin labels recursively until
\(2\kappa\) reaches 1152. This enumerates the entire range,
since increasing a label adds a fundamental weight and strictly
increases \(\kappa\) by positivity of the inverse Cartan matrix.
For \(z=2X\) the top probabilities before deletion are
\[
 p_1=\frac1{32}\prod_{j<k}\frac{z_j+z_k+2}{z_j+z_k},
 \qquad
 p_8=\frac1{12}\prod_{k=2}^6
             \frac{(z_1+2)^2-z_k^2}{z_1^2-z_k^2}.
\]
These are precisely the Weyl dimension ratios. The checker uses
\(r_i=p_i/(1-p_i)\) for a deleted top, clearing the positive
denominators. For the first two rows it evaluates the intercept
by continuation from positive labels, keeping the top in the
corresponding tensor.

The [independent checker](tools/check_e8_all_moments_review.py)
enumerates \(z\) instead, with integral coordinates of one parity,
\(z_1>\cdots>z_5>|z_6|\) and \(220<\sum z_j^2<2524\).
These are exactly the shifted nontrivial dominant weights in the
largest range. It visits all 32 even sign patterns on the half-spin
weight and all 12 vector shifts. Keep a shift if \(z+2\delta\)
is strictly dominant and assign it weight
\(\prod_{j<k}((z_j+2\delta_j)^2-(z_k+2\delta_k)^2)\).
The checker verifies the full dimension and both moments in (2)
before deleting any summand. It uses the **actual remaining sum**
to obtain the new means and compares the values of \(c\) at outer
labels one and two. Both computations find precisely two negative
values in the last row, at \(18\omega_7,19\omega_7\).
Together with §2 this proves \(J>0\) whenever \(c=0\).

## 4. The restriction to a vector axis

Write \(\mu=(m_1,\ldots,m_6)\) in the chosen orthogonal
coordinates. Then \(m_1\ge\cdots\ge m_5\ge |m_6|\) and
\(m_1>0\). On \(Z=t e_1\) as \(t\to+\infty\) the leading
exponential rate for \(H\) is \(m_1\). A summand with highest
weight \(\mu+\delta\) gives rate \(m_1+\delta_1\), since
\(e_1\) is dominant. All leading coefficients are positive.

For \(U_8\) the rate is 1 if \(d_8>0\), zero otherwise.
Indeed after deleting the top there is a dominant shift with
first component zero. If a strict drop occurs among the first
five coordinates, add one just after a drop. If they are all
equal, change the last coordinate by one toward zero, or from
zero to one if it is zero. Dominance is retained even in the
half-integral case.

For \(U_1\) the rate is \(1/2\) if \(d_1>0\). When \(d_1=0\)
inspect the shifts with first component \(1/2\). Their remaining
coordinates form the D5 half-spin orbit. Dominance at the first
inequality is automatic. If \((m_2,\ldots,m_6)\ne0\), the
D5 tensor with that nontrivial highest weight contains a summand
other than its top, so the rate is still \(1/2\). Indeed by
the dimension formula the dimension of the product strictly
exceeds that of the top. Compare the positive-root factors
one at a time, with strictness on a root meeting both weights.
If \(\mu=d e_1\) there is just the deleted top among those
shifts. The remaining rate is \(-1/2\), attained for example
by the shift \((-1,1,1,1,1,-1)/2\).

Thus \(\log R(t e_1)\) has positive asymptotic slope except
possibly for \(d_1=0,\ \mu=d e_1\). In this case
\(a=4d+2d_8,\ b=3d+2d_8\). The slope is \(2d+d_8\)
if \(d_8>0\), and \(-d\) if \(d_8=0\).
In particular it never vanishes. The stabilizer of the
vector axis forces \(\xi\) on that same line and the derivative
of the change at zero is invertible. By analytic continuation
\(g\) is nonconstant even as a germ on the vector axis. The
case \(d_1=d_8=0,\ \mu=d e_1\) is precisely \(d\omega_7\).

## 5. Fourth coefficient diagnostics

For reproducibility the checkers also compute the two independent
quartic components at particular weights. Put
\(T(X)=\sum X_j^4,\ h(X)=T(X)-(23/68)P(X)^2\).
For the normalized \(F_X\) of §1, its degree-four term in \(Z\)
is
\[
             \frac{P(X)^2P(Z)^2}{8D(D+2)} + B h(X)h(Z).
\]
Indeed the first term is fixed by (1) before taking the logarithm,
and symmetry in \(X,Z\) forces the harmonic part shown.
The constant \(B\) is determined from
\(F_\rho(t e_1)=(\sinh(t/2)/(t/2))^{10}\) by the Weyl denominator.
Its fourth log derivative is \(-1/12\). Substitution gives
\(24B h(e_1)=1/2002\). Thus the fourth derivative of \(F_X\)
on the vector axis is \((T(X)+P(X)^2)/2002\).
For a mixture \(F\), the harmonic and axial tests for its logarithm
are, up to the common nonzero factors,
\[
   \mathbb E h(X),\qquad
   \mathbb E(T(X)+P(X)^2)-\frac{91}{66}(\mathbb E P(X))^2.
\]
Here the latter equals 2002 times the fourth axial log derivative.
For a single orbital term the latter is \(T(X)-(25/66)P(X)^2\).
The two tests add with signed powers across products and quotients.
For \(R\) take the retained orbital term to power \(1-A\), the
\(\rho\) term to power \(-1\), and the two tensor mixtures to powers
\(a,b\). Equivalently compute each \(U_i\) from the full tensor
and removed top. In the latter procedure the axial log change of a
deleted-top mixture is \(1+r_i\) times the full test minus \(r_i\)
times the top test, with the additional subtraction
\((91/66)r_i(1+r_i)u_i^2\) for the squared mean.

Both programs give \(c=0\) and the following exact values.

| Weight | \(J\) | Harmonic test | Axial test |
|---|---:|---:|---:|
| \(20\omega_7+36\omega_8\) | 2058726 | \(-115478865/34\) | \(-36442456/11\) |
| \(135\omega_1+40\omega_2\) | 81465345 | \(1221927525/68\) | \(234004680/11\) |

The examples demonstrate that \(c=0\) genuinely occurs and the
two tests can have either sign. In particular positivity of \(J\)
does not give axial positivity. These computations supply checks
of the moment formulas independently of the finite exclusions.

~~~sh
python -B tools/check_e8_all_moments.py
python -B tools/check_e8_all_moments_review.py
~~~
