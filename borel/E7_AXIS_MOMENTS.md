# Uniform moments on a root axis in \(E_7\)

Fix an \(E_7\) root \(a\), normalized by \((a,a)=2\). For a strictly dominant integral highest weight \(\lambda\) sample a weight \(\mu\) with probability proportional to its multiplicity. Set \(X=(a,\mu)\), \(x=\lambda+\rho\), \(Q=(x,x)\), \(\sigma^2=\mathbb E X^2\), and \(M_j=\mathbb E(X/\sigma)^j\). The distribution is symmetric. All roots are conjugate, so use the highest root \(a=\omega_1\) in Bourbaki numbering.

**Result.** We have
\[
         \sigma^2=\frac{2Q-399}{133}\ \ge\ 9 .
\]
The following rational intervals hold simultaneously, with no claim of optimality.

| order | lower endpoint | upper endpoint |
|---:|---:|---:|
| 4 | \(79/27\) | \(133/45\) |
| 6 | \(3383/243\) | \(619115/43056\) |
| 8 | \(65983/729\) | \(14212280117/146390400\) |
| 10 | \(14537413/19683\) | \(49125413197/58556160\) |
| 12 | \(1273999169/177147\) | \(451305784019209/50943859200\) |

For example one may safely round out to \([2.92592,2.95556]\), \([13.92181,14.37930]\), \([90.51165,97.08479]\), \([738.57709,838.94527]\), \([7191.76259,8858.88489]\). Counting compact critical points requires separate arguments. These inequalities do not in themselves address deck identifications.

The bounds are deductions using the Weyl alternant and the standard basic degrees \(2,6,8,10,12,14,18\) of \(E_7\), also given in [Talamini, section on \(E_7\)](https://arxiv.org/pdf/1808.01966). The [exact checker](tools/audit_e7_axis_moments.py) derives the needed low-degree invariant polynomials twice. Run

~~~sh
sage -python tools/audit_e7_axis_moments.py
~~~

## Alternant derivation

Use the same normalized formal alternant as in the [\(E_8\) proof](E8_AXIS_MOMENTS.md), dividing by both root products **before** evaluating at \(ta\). Its coefficient \(B_j(x)\) of \(t^{2j}/(2j)!\) is a homogeneous invariant of degree \(2j\). Here it lies in the span of monomials of that degree in
\[
    Q,\quad S_6,\quad S_8,\quad S_{10},\quad S_{12},\qquad
    S_k=\sum_{\beta>0}(\beta,x)^k
\]
through order twelve. The degree list bounds the dimension. Full evaluation rank on the eight rows \(\rho,\rho+\omega_i\), \(1\le i\le7\), proves independence and sufficiency in each degree.

For these rows compute the numerator
\[
  N_x(t)=\sum_{u\ {\rm root}}
    (-1)^{\#\{\beta>0:(u,\beta)<0\}}
    \left(\prod_{\beta>0,\ (u,\beta)=0}(\beta,x)\right)e^{t(u,x)} .
\]
This is the leading transverse alternant along the singular axis, with a common scalar and transverse root product removed. Indeed one first alternates in the perpendicular \(D_6\), as in the \(D_7\) specialization of the linked proof. There are 30 positive perpendicular roots and \(63-30=33\) remaining positive roots. Therefore
\[
       B_j(x)=(2j)![t^{33+2j}]N_x/[t^{33}]N_x.
\]
Solving by full column rank determines the polynomials on the entire weight space.

## Independent derivation by the radial Laplacian

No orbit specialization is needed for this check. On invariant polynomials let
\[
       \mathcal L p=\Delta_{\rm Eucl}p+
             2\sum_{\beta>0}\frac{\partial_\beta p}{(\beta,x)}.
\]
For the positive root product \(D(x)\), its ordinary Laplacian vanishes since it is alternating of degree below the least possible nonzero alternating degree. Thus \(\mathcal L p=D^{-1}\Delta_{\rm Eucl}(Dp)\). The original alternant in \(x,y\) is an eigenfunction of the ordinary \(x\)-Laplacian with eigenvalue \((y,y)\). Divide by both root products and specialize at \(y=ta\) to obtain
\[
             \mathcal L B_j=2(2j)(2j-1) B_{j-1}.
\]

Starting with \(B_0=1\), impose this identity at just
\(\rho,\rho+\omega_1,\rho+\omega_2,\rho+\omega_7\).
Supply the values of \(B_j\) at the first two points independently. At \(\rho\) use
\[
         B(\rho,t)=\prod_{\beta>0}
         \frac{\sinh((a,\beta)t/2)}{(a,\beta)t/2},
\]
with unit factors for zero pairings. At \(\rho+\omega_1\) multiply this by
\((7+\sum_{\beta\ {\rm root}} e^{t(a,\beta)})/133\)
using the actual adjoint weights. The resulting linear system is again of full column rank at every step and gives identical coefficients through degree twelve. The code evaluates the Laplacian by product differentiation on ordinary Euclidean tensors. In particular for \(S_k\) its gradient is \(k\sum_{\beta>0}(\beta,x)^{k-1}\beta\) and its Laplacian is \(2k(k-1) S_{k-2}\).

## Coefficient inequalities

The common result begins \(B_1=2Q/133,\ B_2=4Q^2/5985,\ B_3=17Q^3/357903+S_6/8589672\). The checker prints all coefficients. To extract raw moments \(m_j=\mathbb E X^{2j}\), use the Weyl character and dimension formulas in the form
\(B(x,t)=B(\rho,t)\,\mathbb E e^{tX}\).
This gives \(m_0=1\) and
\[
     m_j=B_j(x)-\sum_{k<j}\binom{2j}{2k}m_k B_{j-k}(\rho).
\]
In Dynkin coordinates put \(x_i=2+y_i\), \(y_i\ge0\). The inverse Cartan form \(Q\) has all positive coefficients and \(Q(\rho)=399/2\). Hence \(m_1\) is the displayed variance, minimized at \(\lambda=\rho\). Every monomial through degree \(2j\) in these seven variables has positive coefficient in \(m_1^j\). The ratio \(m_j/m_1^j\) is therefore a weighted average of the corresponding coefficient ratios. Their exact minima and maxima are the entries of the table. The checker verifies the full monomial count \(\binom{7+2j}{7}\) and every comparison over the rationals. Both derivations and all bounds passed.
