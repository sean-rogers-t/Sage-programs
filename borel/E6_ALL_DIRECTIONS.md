# Symmetric E6 monodromy in every dominant direction from three seeds

We vary the test critical value. This removes the direction hypotheses of the [single-value audit](E6_REGULAR_AUDIT.md). The argument compares **57** moving values with a budget of **54** possible limiting critical points at poles. This is a project deduction using the [E6 axis reduction](E6_AXIS_RAYS.md) and the Weyl character formula.

## Result

Use strictly positive Dynkin labels in Bourbaki order for simply connected \(E_6\) over \(\mathbb C\). Start from **any** of
\[
           (2,1,2,1,2,3),\quad (3,1,2,1,2,2),\quad (1,2,3,4,5,6).
\]
For **every** nonzero weakly dominant integral direction \(\gamma\), there is an explicit positive integer \(\Delta(\gamma)\) such that all weights
\[
                       \lambda+m\Delta(\gamma)\gamma,\qquad m=0,1,2,\ldots
\]
have the full symmetric effective geometric inverse group for the Springer–Cayley map, both with and without the Weyl marking. The [total and lift rules](UNIFORM_MONODROMY_TRANSFER.md) apply to the actual points. One can take the period divisible by three. The seeds represent the three central characters.

Thus one can prescribe any rational dominant limiting direction separately in each central class. There is no exceptional set of directions. The progression can be extremely sparse. Uniform symmetry for **all weights** does not follow, nor does uniqueness of a general fold.

The second seed is dual to the first. Duality carries the character gradient to its composition with source inversion and target negation. Apply the result for the first seed in the dual direction. From now on treat just the first and third seeds, numbered I and II as in the audit. It suffices to handle \(\gamma\) primitive. For a positive multiple of a primitive direction the same period works by taking a subsequence.

## Setup and finite input

Reduce the [axis formulas](E6_AXIS_RAYS.md) modulo \(p=1009\). Keep the notation
\[
\begin{aligned}
 a&=3\omega_1,\qquad x=\lambda+\rho,\qquad
 i_u=(u,x),\quad d_u=(u,\gamma)\quad (u\in Wa),\\
 B&=z^{-24}(z^3-1)^{16},\qquad
 N=\sum_{u\in Wa} c_u(x)z^{i_u}w^{d_u},\\
 F(z,w)&=D_z(N/B),\qquad G(z,w)=D_z F(z,w),\qquad
 D_z=z\partial_z.
\end{aligned}
\]
Use \(f=F(z,1)\), \(g=G(z,1)\) and the original seed's transverse log Hessian entry \(T\). All three are Laurent polynomials in \(s=z^k\) with \(k=1,3\) respectively. All \(i_u\) are multiples of \(k\), so \(F,G\) also use just \(s,w\). The fibers of \(z\mapsto s\) are exactly the parameter redundancies on the effective torus.

For **each** seed the following facts hold, with a reproducible verification below.

1. After clearing its lowest Laurent power in \(s\), the polynomial \(g_0\) of \(g\) has respectively 84 and 58 simple roots. None kills \(s(s^3-1)fT\). The two extreme Laurent coefficients of the characteristic-zero \(g\) survive reduction.
2. The values of \(f\) at these roots are pairwise distinct.
3. There are irreducible factors of \(g_0\) of the degrees listed below. At **every** root of any listed factor,
   \[
                    \partial_w F(z,1)\ne0
   \]
   for **every** direction nonzero modulo \(p\), independently of which lift \(z\) of \(s\) is used.

| Seed | Factor degrees with this property | Number of distinct moving values |
|---|---|---:|
| I | \(12,12,12,21\) | 57 |
| II | \(14,43\) | 57 |

The direction condition holds since \(\gamma\) is primitive. An injective linear map from the six-dimensional direction space over \(\mathbb F_p\) to a residue **extension field** is crucial here. Varying the critical argument in that extension avoids any exceptional hyperplane over the original field.

## Counting persistent values

Take the field of Laurent series in \(t=w-1\) over \(\overline{\mathbb F}_p\), with an algebraic closure. Count the distinct critical arguments \(z\) for \(F(z,w)\) that can specialize to cube roots. For this calculation return to \(z\) even for seed II.

The polynomial
\[
                    V(z,w)=(z^3-1)^{18}G(z,w)
\]
is Laurent in both variables. This uses exactly the possible denominator order after two logarithmic derivatives. At \(w=1\) it equals \((z^3-1)^{18}g(z)\), so every cube root occurs with multiplicity **exactly 18**. Its extreme coefficients in \(z\) are nonzero Laurent monomials in \(w\). Indeed the unique highest and lowest exponents \(i_u\) come from the unique orbit elements maximizing and minimizing against the strictly dominant \(x\). In \(N/B\) at infinity and at zero their powers are shifted by the corresponding denominator extremes. Applying \(D_z^2\) multiplies the leading coefficients by the squared shifted exponents, nonzero by the seed check. Clearing the denominator preserves the monomial property.

After clearing the lowest \(z\)-power, the leading and constant coefficients of \(V\) are therefore units at \(w=1\). Every root over the series field specializes to a finite nonzero argument. By factorization with multiplicities and reduction, at most \(3\cdot18=54\) geometric roots can specialize to the three cube roots. This bound allows inseparability, repeated roots, and even roots identically at the excluded poles.

Now let \(c\) be one of the 57 listed critical values for the seed. Suppose \(G=0,\ F=c\) persists over the generic \(w\), at \(z\) away from zero and the cube roots. We may take this solution over the algebraic closure of the series field. If its specialization \(z_0\) is away from the cube roots, then \(g(z_0)=0,\ f(z_0)=c\). The seed test identifies \(z_0\) up to redundancy. It is a simple root since \(p\nmid k\). Consequently the series solution of \(G=0\) there is the unique Hensel lift. Its value under \(F\) has linear coefficient
\[
              \partial_w F(z_0,1)+
                  \partial_z F(z_0,1)\,z'(0)
                =\partial_w F(z_0,1)\ne0
\]
because \(g(z_0)=0\). This contradicts constancy. Thus any persistent value among the 57 requires a root specializing to a cube root. Distinct persistent values require distinct such roots. **At least three of the 57 values cannot persist.**

Choose one such \(c\). The system \(F=c,\ G=0\) has no component dominating the \(w\)-line. It also has no component at any fixed nonzero \(w\), since the extreme coefficients of \(V\) are Laurent monomials. Consequently it is finite on \(zw(z^3-1)\ne0\). No genericity assumption on \(\gamma\) entered. For seed II the count can even be made in the quotient coordinate, but the common bound suffices.

**What generalizes.** Consider any rational one-variable family \(F(z,w)\) regular near \(w=1\) away from a finite excluded set of \(z\)'s, with a cleared critical equation specializing to a nonzero homogeneous binary form of its original degree. Include zero and infinity among the excluded points if necessary. Let \(b_0\) be the sum of multiplicities of that form at the excluded points. Suppose there are \(h\) distinct candidate critical values at \(w=1\), and for each value **all** its unexcluded critical arguments are simple with \(\partial_wF\ne0\). The same lifting and specialization proof excludes persistence for at least \(h-b_0\) values. For a finite affine system one must separately rule out vertical components. The useful feature in this application is that the same \(b_0\) works in every direction, and a residue-field rank computation gives a uniform lower bound for \(h\). Producing enough moving values in another root system is a separate problem.

## One explicit period, independent of the successful value

Set
\[
       b=\left(\max i_u-\min i_u+96+
                        \max d_u-\min d_u\right)^2,\qquad
       \Delta=p\,\operatorname{lcm}_{1\le j\le43 b}(p^j-1).
\]
Indeed the finite system is equivalently \(H=D_zH=0\) on the given open, with
\[
                H=B D_z N-N D_zB-c B^2=B^2(F-c).
\]
The \(z\)-width of each equation is bounded by \(\max i_u-\min i_u+96\), using the denominator exponents from \(-24\) to \(24\) and \(\min i_u\le0\le\max i_u\). The \(w\)-width is at most \(\max d_u-\min d_u\), since the orbit has average zero. Clear monomials and remove factors supported outside the open. The total degree of each remaining polynomial is bounded by the sum of these widths. Bézout bounds the number of points by \(b\).

The successful argument \(s_*\) and value \(c\) lie over \(\mathbb F_p\) in degree at most 43. Each geometric point of this finite system is therefore defined in degree at most \(43 b\), by Frobenius orbits. The chosen \(z_*\) above \(s_*\) also lies in degree at most \(3\cdot43\). Thus \(z^{\Delta}=1\) at all points needed here, including the chosen argument. This explains why we need no explicit choice among the successful values.

For the shifted weight, the reduced axis formulas substitute \(w=z^{m\Delta}\). The coefficients \(c_u\) and the transverse Casimir factors stay unchanged modulo \(p\) by their formulas. The substituted \(w\) is killed by \(D_z\), and equals one at the chosen argument. This preserves the critical equation, simple derivative, nonzero value and transverse entry there. Any competing critical argument with that value away from the cube roots yields a point of the finite system. It forces \(w=1\) and is already equivalent to the chosen argument by the seed check. At the cube roots \(z^{m\Delta}\) agrees with one through order \(p-1\) because \(3p\mid\Delta\). Division by \(B\) costs only sixteen orders, so the old values there cannot change to competing values.

Strict dominance and the unchanged extreme coefficients modulo \(p\) keep all characteristic-zero critical arguments units. The simple-root Hensel argument of the [audit](E6_REGULAR_AUDIT.md) works over the residue extensions just as over the prime field, and excludes any additional complex competitors. The center is unchanged. Hence the [axis parity result](E6_AXIS_RAYS.md) gives the stated group.

## Reproduction and independent checks

~~~sh
sage -python tools/check_e6_regular_audit.py
~~~

The [checker](tools/check_e6_regular_audit.py) reconstructs the seeds and transverse jets twice by full Weyl alternants, as described in the audit. In the function for all directions it tests simplicity and nonvanishing by gcd. It checks that the powers \(1,f,\ldots,f^{\deg g_0-1}\) modulo \(g_0\) have full rank. Evaluation at the roots gives a Vandermonde matrix, proving distinctness. Finally it factors \(g_0\). For each listed factor it reduces the six coefficients of
\[
   B^2\partial_wF(z,1)=
     \sum_u c_u(x)d_u z^{i_u}(i_u B-D_zB)
\]
in the residue field, up to a common nonzero scalar from transverse normalization. Their coordinate matrix over \(\mathbb F_p\) has rank six. This proves the simultaneous nonvanishing at every conjugate root.

As an independent check, the same degrees and ranks were first obtained directly from the [27 coset terms](tools/check_e6_axis_rays.py), with distinctness checked by squarefreeness of the characteristic polynomial of multiplication by \(f\). After the full alternant computation, the verifier imports the coset calculation, checks equality of all the rational Laurent coefficients and all 27 normalized numerator coefficients, and repeats the characteristic polynomial test. The pole count and the implication for groups are geometric deductions, separate from these finite checks. In particular there is no use of arithmetic Frobenius as a geometric permutation.
