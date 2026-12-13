# Uniform moments on the \(E_8\) axis

Use roots of squared length two, Bourbaki numbering, \(a=\omega_1=2e_8\). In the irreducible of **any strictly dominant integral** highest weight \(\lambda\), choose a weight \(\mu\) with probability its multiplicity divided by the dimension. Put
\[
     X=(a,\mu),\qquad \sigma^2=\mathbb E X^2,\qquad
     M_{2j}=\mathbb E(X/\sigma)^{2j}.
\]
The law is symmetric since \(-1\) is in the Weyl group. The following bounds are deductions from the Weyl formula and low-degree invariants. They do not require sampling large representations.

**Result.** For \(x=\lambda+\rho\), \(Q=(x,x)\), we have
\(\sigma^2=(Q-620)/62\ge30\). The variance on the half axis \(e_8\) is therefore at least \(7.5\), with the same standardized moments. One may use
\[
 \begin{array}{rcl}
  2.959 &\le M_4\le&2.977,\\
 14.40 &\le M_6\le&14.65,\\
 96.89 &\le M_8\le&100.10,\\
 826 &\le M_{10}\le&873,\\
 8510 &\le M_{12}\le&9228.
 \end{array}
\]
Run the [exact proof and independent checks](tools/audit_e8_axis_moments.py) as follows.

~~~sh
sage -python tools/audit_e8_axis_moments.py
~~~

The bounds through order ten were proved twice below, using different polynomial inequalities. The order-twelve supplement uses the first proof. No floating-point comparisons enter either calculation.

## Deriving the moment polynomials

Start with the Weyl alternant
\(\sum_w\det(w)\exp((wx,y))\).
Each homogeneous term of degree \(k\) in \(y\) has the same degree in \(x\) and is alternating separately. Divide each term by both root products \(\Delta(x)\Delta(y)\), where \(\Delta\) has degree 120. These are polynomial divisions since every reflecting linear form divides every alternating polynomial. Normalize by the nonzero constant term of the quotient, nonzero by the Weyl denominator at \(x=\rho\). On \(y=t a\) denote the resulting expansion by
\[
        B(x,t)=\sum_{j\ge0} B_j(x)t^{2j}/(2j)! .
\]
Thus each \(B_j\) is a homogeneous Weyl invariant polynomial of degree \(2j\) in \(x\). The division before evaluation at the singular direction matters. By the Weyl character and dimension formulas,
\[
         B(x,t)=\mathbb E e^{tX}\,B(\rho,t),\qquad
         B(\rho,t)=\prod_{\alpha>0}
            \frac{\sinh(t(a,\alpha)/2)}{t(a,\alpha)/2},
\]
where zero arguments give one. In particular \(B_j\) is also the even moment of \(X\) plus an independent sum of centered uniform variables of lengths \(|(a,\alpha)|\).

The basic degrees of the Weyl invariants are \(2,8,12,14,18,20,24,30\), a standard input also given in [Talamini, *Canonical bases of invariant polynomials for irreducible reflection groups of types \(E_6,E_7,E_8\)*, \(E_8\) section](https://arxiv.org/pdf/1808.01966#page=11). Consequently in these degrees at most twelve the dimensions equal the number of the following monomials of the specified degree:
\[
         Q^j,\quad Q^{j-4} S_8,\quad Q^{j-6} S_{12},\qquad
         S_k=\sum_{\alpha>0}(\alpha,x)^k ,
\]
omitting negative powers. Independence follows by full column rank on the three rows \(x=\rho,\rho+\omega_1,\rho+\omega_8\), checked over the rationals. Therefore evaluations there determine the polynomials **identically**.

For reproducibility their coefficients, in the displayed order, are

| \(j\) | \(Q^j\) | \(Q^{j-4}S_8\) | \(Q^{j-6}S_{12}\) |
|---:|---:|---:|---:|
| 0 | 1 | | |
| 1 | \(1/62\) | | |
| 2 | \(3/3875\) | | |
| 3 | \(1/16275\) | | |
| 4 | \(11959/1765233000\) | \(-1/10591398000\) | |
| 5 | \(4937/5178016800\) | \(-1/15534050400\) | |
| 6 | \(534847379/3282620225868000\) | \(-63943/1914861798423000\) | \(73/465777194211000\) |

There are two independent ways to obtain all required evaluations.

* The [orbit routine](tools/check_e8_weyl_parity.py) specializes the numerator on the 2160 conjugates of \(a\). To see the normalization, approach \(ta\) in a generic transverse direction and alternate over the stabilizing \(D_7\) first. Its leading alternating coefficient comes in degree 42 and is a common constant times the two transverse root products, by the same divisibility and denominator argument in that subsystem. Thus the specialized numerator, after the transverse division and dropping factors independent of \(t\), is
\[
       N_x(t)=\sum_{u\in W a}
       (-1)^{\#\{\alpha>0:(u,\alpha)<0\}}
       \prod_{\alpha>0,\,(u,\alpha)=0}(\alpha,x)\ e^{t(u,x)}.
\]
  The sign accounts for crossings outside the stabilizer. Equivalently choose the coset representative positive on the ordered perpendicular roots. The remaining denominator has degree \(120-42=78\) in \(t\), so use
  \(B_j=(2j)![t^{78+2j}]N_x/[t^{78}]N_x\).
* Independently use just the denominator product above and the **actual** weight multiplicities for the two fundamental modules, obtained in the Sage Weyl character ring. Multiply the resulting even moments by the denominator series with binomial convolution. All evaluations agree through degree twelve.

For the raw moments set \(m_0=1\) and use
\[
      m_j=B_j(x)-\sum_{k<j}\binom{2j}{2k}m_k B_{j-k}(\rho),\qquad
      M_{2j}=m_j/m_1^j.
\]
Here \(m_j=\mathbb E X^{2j}\), in particular \(m_1=(Q-620)/62\). Since every entry of the inverse Cartan matrix is positive, \(Q\) is minimized when every shifted label is two, giving \(Q=2480\).

## First bound by positive coefficients

In Dynkin coordinates write \(x_i=2+y_i\) with \(y_i\ge0\). For each \(j\), **every** monomial of degree at most \(2j\) has strictly positive coefficient in \(m_1^j\), by the explicit quadratic, and \(m_j\) has no terms outside this list. The ratio \(M_{2j}\) is thus a weighted average of the corresponding numerator-to-denominator coefficient ratios. Here are their exact extrema, not a claim of sharp simultaneous moments.

| \(2j\) | coefficients compared | minimum | maximum |
|---:|---:|---:|---:|
| 4 | 495 | \(74/25\) | \(372/125\) |
| 6 | 3003 | \(3242/225\) | \(7688/525\) |
| 8 | 12870 | \(6540757/67500\) | \(2849598523/28471500\) |
| 10 | 43758 | \(11162267/13500\) | \(18220145809/20879100\) |
| 12 | 125970 | \(258502912771/30375000\) | \(244283408689862407/26472743757000\) |

These finite comparisons can be reproduced from the table and the 120 positive root coefficient vectors. For example \(S_k\) is the sum of the \(k\)-th powers of their scalar products with the Dynkin coordinates, and \(Q\) is the inverse Cartan quadratic form.

## Second bound using one angular invariant

Through order ten use instead the unshifted monomials in \(x_i\) only in degree eight. Comparing \(S_8\) with \(Q^4\) gives
\[
                       57/4\le u=S_8/Q^4\le39/2.
\]
Both endpoints here come from exact coefficient ratios. For \(\lambda\ne\rho\), increasing even one shifted label above two raises \(Q\) by at least \(4\cdot29+2\), using the least row sum and a lower bound on the diagonals of the inverse Cartan matrix. Hence \(z=620/(Q-620)\) lies in
\([0,Z]\) for \(Z=620/(2480+4\cdot29+2-620)\).

At each endpoint \(u\) let \(c_j(u)\) be the first entry of row \(j\) of the coefficient table plus \(u\) times the second entry if present. Starting with \(P_0=1\) compute, through \(j=5\),
\[
  P_j=c_j(u)[62(1+z)]^j
       -\sum_{k<j}\binom{2j}{2k} P_k B_{j-k}(\rho)(z/10)^{j-k}.
\]
This is the raw recursion divided by \(m_1^j\). Its dependence on \(u\) is affine, so it suffices to bound the two endpoint polynomials. For each proposed lower and upper bound \(l_j,h_j\) at the start of this note, put \(p=P_j-l_j\) or \(h_j-P_j\). The script checks the nonnegativity of the rational numbers
\[
         \sum_{i=0}^{k} [z^i]p\ Z^i
                 \binom{k}{i}/\binom{j}{i},\qquad 0\le k\le j.
\]
These are the Bernstein coefficients on \([0,Z]\), by expanding each monomial in the nonnegative binomial basis. This proves the inequalities throughout the interval without the higher-degree shifted comparisons.

For the omitted single value \(\lambda=\rho\), doubling in the Weyl denominator gives the distribution of \(X+46\) directly as coefficients of
\(\prod_{\alpha>0}(1+t^{(a,\alpha)})/2^{120}\).
Taking its centered moments with variance 30 checks all the remaining inequalities. Together the two arguments audit both the interpolation inputs and the inequalities used through order ten.
