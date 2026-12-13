# Sharp compact-axis moment bounds for self-dual regular \(E_6\) characters

## Result

Use Bourbaki numbering and root square length two. Take
\[
 a=\omega_1+\omega_6,\qquad (a,a)=4,\qquad
 x=\lambda+\rho,\qquad Q=(x,x).
\]
Assume \(\lambda\) strictly dominant integral and self-dual, with Dynkin labels \((b,c,d,e,d,b)\), all positive. Sample a weight \(\mu\) of the irreducible \(V_\lambda\) with probability its multiplicity divided by \(\dim V_\lambda\). Write
\[
 X=(\mu,a),\qquad \sigma^2=\mathbb E X^2,\qquad
 U=X/\sigma,\qquad M_j=\mathbb E U^j .
\]
The distribution is symmetric. The variance is \(2Q/39-4\ge12\). The following bounds are sharp over all these highest weights.

| Moment | Minimum | Supremum |
|---|---:|---:|
| \(M_4\) | \(23/8\) | \(117/40\) |
| \(M_6\) | \(1901/144\) | \(2925221/209440\) |
| \(M_8\) | \(562153/6912\) | \(6678772347/72765440\) |
| \(M_{10}\) | \(177833/288\) | \(22249429839/29106176\) |

All lower endpoints are attained at \(\rho\). The upper endpoints are approached together at \(\rho+N(\omega_1+\omega_6)\) as \(N\to\infty\).

For the compact gradient application one can retain the correlations. Let
\[
                         f(t)=\mathbb E[U\sin(tU)].
\]
The following hold uniformly, with all decimal constants exact.
\[
\begin{aligned}
 f(1)&>0.6102,\\
 f''(t)&<0 &&(0<t\le1.06),\\
 f'(t)&<0 &&(1.06\le t\le1.5),\\
 f(t)&<0.60 &&(1.5\le t\le2),\\
 f(t)&\ge-t/4 &&(0\le t\le2).
\end{aligned}
\]
Consequently on \([0,2]\) there is one strict positive maximum of height greater than \(0.6102\), at \(0<t_*<1.06\), with nonzero second derivative. The transverse normalized second-moment form weighted by \(\cos(t_* U)\) is positive definite. See the [self-dual theorem](E6_SELF_DUAL_SYMMETRIC.md) and [independent audit](E6_REGULAR_AUDIT.md) for global circle estimates and the parity step.

These are project deductions using the classical Weyl character and dimension formulas. We give two rational computations of the interpolation values and a direct reflection test for the invariant spaces. No classification of generators of the full invariant ring is needed.

## Computing the invariant polynomials

For general \(x,y\), consider the formal Weyl alternant
\[
                  \sum_{w\in W}\det(w)\exp((wx,y)).
\]
Each homogeneous term is alternating in both variables. Divide by the two products of positive-root linear forms before setting \(y=t a\). This is polynomial term by term. The common constant term is nonzero by the Weyl denominator evaluation at \(\rho\). Normalize it to one. Write \(B_j(x)/(2j)!\) for the coefficient of \(t^{2j}\). It is an invariant homogeneous polynomial of degree \(2j\). By the Weyl character and dimension formulas the resulting series at \(x=\lambda+\rho\) equals
\[
         \mathbb E e^{tX}
         \prod_{\alpha>0}
           \frac{\sinh(t(a,\alpha)/2)}{t(a,\alpha)/2}
\]
with unit factors at zero pairings. The second factor is the normalized series at \(\rho\).

Restrict to the four-dimensional label space \((b,c,d,e,d,b)\), here allowing arbitrary linear coordinates. Put \(S_k(x)=\sum_{\alpha>0}(\alpha,x)^k\). The computed coefficients are as follows, omitting basis elements of negative \(Q\)-exponent.

| \(j\) | \(Q^j\) | \(Q^{j-3} S_6\) | \(Q^{j-4} S_8\) |
|---:|---:|---:|---:|
| 0 | \(1\) | | |
| 1 | \(2/39\) | | |
| 2 | \(1/130\) | | |
| 3 | \(71/36465\) | \(-53/6891885\) | |
| 4 | \(6379/8868288\) | \(-982/93532725\) | \(23/88030800\) |
| 5 | \(21925/61034688\) | \(-10871/972740340\) | \(659/1296987120\) |

Here are exact certificate instructions for the table.

1. The four transformations \(s_1s_6,s_2,s_3s_5,s_4\) preserve the label space. On the monomials of each degree \(2,4,6,8,10\), stack the matrices of substitution minus identity. Their nullities over the rationals are respectively \(1,1,2,3,3\). Thus the listed invariants suffice if their evaluations have full column rank.
2. Use \(x=\rho,\rho+\omega_2,\rho+\omega_1+\omega_6,\rho+\omega_4\). The four-row matrices have full column rank. For the right sides, first multiply the denominator series above by the normalized actual weight series for the trivial representation and those three highest weights, respectively, computed in the Sage Weyl character ring.
3. Independently enumerate the 270 positions \(u\in W a\). At each use the 12 perpendicular positive roots and form
\[
  N_x(t)=\sum_u
   (-1)^{\#\{\alpha>0:(u,\alpha)<0\}}
       \prod_{\alpha>0,\ (u,\alpha)=0}(\alpha,x)\ e^{t(u,x)} .
\]
To see this specialization, perturb \(t a\) transversely in the original alternant. Within each stabilizer coset the perpendicular \(D_4\) alternant starts at transverse degree twelve with the product of the two corresponding root discriminants times one common nonzero constant. This follows by the same divisibility and Weyl-denominator calculation in that subsystem. Choose each coset representative taking the perpendicular positive system to the positive system at \(u\). The representative's sign counts crossings outside that system, as displayed. After this transverse division there are \(36-12=24\) remaining powers of \(t\) in the root product. Thus
\[
              B_j(x)=(2j)!
                \frac{[t^{24+2j}]N_x}{[t^{24}]N_x}.
\]
All lower coefficients through degree 23 vanish. The two computations agree at every row and degree. The resulting full-rank systems give the displayed table as identities on the entire label space.

## Coefficient bounds and sharpness

Put \(m_j=\mathbb E X^{2j}\), so \(m_0=1,\ M_{2j}=m_j/m_1^j\). Extract coefficients to obtain
\[
                 m_j=B_j(x)-\sum_{k<j}\binom{2j}{2k}m_k B_{j-k}(\rho).
\]
In particular \(m_1=2Q/39-4\). Translate the four independent shifted labels to \(2+y_i\) with \(y_i\ge0\). The inverse Cartan form makes every coefficient of \(m_1\) through degree two strictly positive and its constant term is twelve. Consequently every monomial of degree at most \(2j\) occurs positively in \(m_1^j\). The normalized moment is a weighted average of the corresponding coefficient ratios. The script compares them all over the rationals. The constant coefficients give the minima and the pure \(y_1^{2j}\) coefficients give the maxima. The former are actual evaluations, and the latter are limits along the ray stated above.

## A joint certificate around the maximum

Use a **common** denominator \(m_1^5\). The full tuple of normalized even moments through ten is a convex combination of the rational vectors
\[
 \left(
       \frac{[y^\alpha]\,(m_j m_1^{5-j})}{[y^\alpha]m_1^5}
 \right)_{j=0}^5,\qquad |\alpha|\le10,
\]
with identical weights for every coordinate. Among the 1001 vectors there are 874 distinct ones. Write their last four entries as \(A,B,C,D\).

The global alternating Taylor bounds for sine and cosine follow by integrating from \(1-\cos x\ge0\) on the positive real line. By symmetry they give the claimed inequalities if each coefficient vector satisfies the following rational inequalities.
\[
\begin{aligned}
 1-A/6+B/120-C/5040&>0.6102,\\
 A-1.06^2 B/6&>0,\\
 1-A t^2/2+B t^4/24-C t^6/720+D t^8/40320
     &<0 &&(1.06\le t\le1.5),\\
 t-A t^3/6+B t^5/120-C t^7/5040+D t^9/362880
     &<0.60 &&(1.5\le t\le2).
\end{aligned}
\]
Indeed \(f''(t)\le-t(M_4-t^2 M_6/6)\). The separate lower bound uses \(\sin y\ge-y/4\) for \(y\ge0\), by the tangent estimate \(\pi-y\) between \(\pi\) and four and the trivial estimates elsewhere. For the two intervals subtract the polynomial from the claimed upper bound and subdivide each interval into eight equal parts. Affinely rescale each part to \([0,1]\). Every Bernstein coefficient is strictly positive, computed for the rescaled polynomial \(P\) of degree \(n\) by
\[
               \sum_{i=0}^k [t^i]P\,
                      \binom{k}{i}/\binom{n}{i},\qquad 0\le k\le n.
\]
This proves the entire intervals. Since \(f'(0)=1\), the uniqueness and simplicity claimed near zero follow.

Finally the invariant quartics on the **full** six-dimensional space have dimension one, again by stacking simple-reflection substitutions minus identity. Thus the fourth weight moment form is a scalar multiple of squared Euclidean norm. Polarization gives \(\mathbb E(U^2 V^2)=M_4/3\) for any orthogonal transverse weight coordinate \(V\) standardized to variance one. Here the second form is scalar by irreducibility. Hence
\[
            \mathbb E[V^2\cos(t_* U)]\ge 1-1.06^2 M_4/6>0.
\]

## Reproduction

~~~sh
sage -python tools/check_e6_axis_moments.py
~~~

Run with assertions enabled. Both moment derivations, all dimension and coefficient tests and every joint inequality passed.
