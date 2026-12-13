# A multiplicity bound for the D6 edge with two equal vector letters

This note proves the off-pin estimate used in the [E7 plane argument](E7_SIGNED_PLANE.md). See the [separate pin calculation](E7_D6_PIN.md) for the missing input at \(-1\). The estimates here are deductions from the Weyl alternant, positive power series and elementary interpolation. They apply to both integral and half-integral shifted vector coordinates.

## Statement and reduction

Restrict a D6 irreducible character to vector letters \(y,y,1,1,1,1\). There is a single-valued parametrization on this cocharacter because the sum of two vector directions is a root. At any real \(y\ne 0,\pm1\), every zero has multiplicity **at most four**. Positive \(y\) gives no zero by positivity. By inversion symmetry we need only \(y=-e^s,\ s>0\).

Write \(0\le E_1<\cdots<E_6\) for the increasing absolute shifted vector coordinates, which are distinct by strict dominance of the shifted weight. Put
\[
 x_i=E_i^2,\qquad c_i=\frac1{\prod_{j\ne i}(x_i-x_j)},\qquad
 \epsilon_i=(-1)^{\lfloor E_i\rfloor}.
\]
Use the following two choices, according to whether the coordinates are integers or half-integers.
\[
\begin{array}{c|cc}
 & h(x)& K(x,s)\\ \hline
 \text{integer}&1&\cosh(s\sqrt x)\\
 \text{half-integer}&\sqrt x&\sinh(s\sqrt x)/\sqrt x
\end{array}
\qquad
         f(s)=\sum_i c_i\epsilon_i h(x_i)K(x_i,s).
\]
In the second line all the \(x_i\) are positive. The common phase for negative vector letters is immaterial.

Up to a nonvanishing analytic factor the restricted character is
\[
                    W=f f'''-f'f'' .
\]
Indeed the type D Weyl numerator splits into cosine and sine determinants. The sine term vanishes after pinning four letters at identity. Each sine row is divisible by its log variable, after which the rows are even. The Vandermonde in their squared logs cancels, leaving the product of the four logs as a factor. The confluent cosine rows impose the powers \(1,x,x^2,x^3\), since the series at identity has successive coefficients proportional to these powers. Their common kernel in six dimensions has basis \((c_i),(x_i c_i)\) by interpolation. The two remaining rows after confluence are evaluation at \(s\) and its derivative, since the derivative of \(y+y^{-1}\) is nonzero. The denominator after the same confluences does not vanish. Finally \(K_{ss}=xK\), giving the indicated Wronskian. These formulas also show that it is not identically zero, since positive real letters give positive values.

## Positive minors

Fix \(s>0\). For any list \(X\) of \(j\) distinct nodes set
\[
 M_j(X)=
 \frac{\det(\partial_s^r K(x,s))_{0\le r<j,\ x\in X}}
      {\prod_{a<b}(x_b-x_a)}.
\]
Here indices in the denominator use the order of the list. These functions are positive and strictly increasing in each nonnegative node. Moreover, on six ordered nodes \(X\), the five-node deletions \(M_i^*=M_5(X\setminus x_i)\) are strictly decreasing and have **strictly positive second divided differences on every triple**.

For proof expand \(K=\sum_{d\ge0}x^d s^{2d+\delta}/(2d+\delta)!\), with \(\delta=0,1\) respectively. Cauchy–Binet expands \(M_j\) in Schur polynomials with a strictly positive coefficient on every partition of length at most \(j\). Indeed for indices \(d_1<\cdots<d_j\) the derivative minor after removing positive factors is the determinant of the falling factorials of degrees \(0,\ldots,j-1\) at \(2d_i+\delta\), a positive Vandermonde. The other minor divided by the node Vandermonde is the Schur alternant quotient. The expansion follows first for truncations of the power series and then by convergence. Schur polynomials are coefficientwise nonnegative by the tableau formula. Strict increase already follows from the first-degree term. Thus the deletion values strictly decrease.

For a triple \(J\) of nodes use the Schur branching identity
\[
 s_\lambda(X\setminus x_i)=
    \sum_{\nu} s_{\lambda/\nu}(X\setminus J)
                    s_\nu(J\setminus x_i),\qquad x_i\in J.
\]
It follows by separating the two alphabets in the tableaux. The last factor uses at most two rows. Its second divided difference as the deleted index varies over the triple is zero for a partition with second part zero, and is \(s_{\nu-(1,1)}(J)\) otherwise. To see this, expand the three-node alternant with exponents \(0,\nu_2,\nu_1+1\) along its constant column, dividing by the Vandermonde. All terms in the divided difference of the expansion are therefore nonnegative. The partition \((1,1)\) contributes strictly positively. This proves the claims.

The same deletion properties hold for \(M_i^*/h(x_i)\). In the half-integral case multiply by the positive decreasing convex function \(x^{-1/2}\). The first divided differences of both sequences are negative, so the second divided difference of the product is positive by the product rule.

## Two exclusions

**First**, at no \(s>0\) can \(f''-a f\) vanish to order at least five for any real constant \(a\). Otherwise the six columns of derivatives through order four have a kernel vector \((c_i\epsilon_i(x_i-a)h(x_i))_i\). They have rank five by positive minors. Expanding the kernel by signed maximal minors and cancelling the common factors gives
\[
              \epsilon_i(x_i-a)=C\,M_i^*/h(x_i)
\]
for a single nonzero real constant \(C\). On a triple with equal \(\epsilon_i\) the left has zero second divided difference. This contradicts strictness on the right.

**Second**, \(f\) itself cannot vanish to order at least four. If it did, append its vanishing vector of four derivatives to the three columns of derivatives for any selected triple \(I\) and expand the zero determinant. Let \(J=X\setminus I\). On cancelling the common Vandermonde and the cross terms in \(c_i\), the resulting identity is
\[
  \sum_{x_i\in J}
   \frac{\epsilon_i h(x_i) M_4(I,x_i)}
             {\prod_{x_k\in J,\ k\ne i}(x_i-x_k)}=0 .
\]
Thus the indicated three signed values are collinear. Before signing, they are strictly increasing and positive. On three increasing positive values \(v_1<v_2<v_3\) at increasing nodes, the signs \(+,-,+\) cannot give a line because of the strict minimum. Neither can \(+,+,-\) since the two successive slopes would have opposite signs. The same holds with all signs reversed. Consequently **in every triple the last two signs agree**. In particular the last five signs of the full sequence agree.

Now \(f=f''=0\) gives \(f''-x_1 f=0\). Cancelling the first node and the common signs says that the fourth divided difference on the last five nodes of \(h(x)K(x,s)\) vanishes. Likewise \(f'=f'''=0\) says its \(s\)-derivative vanishes. For the integer case the first assertion alone is impossible by the positive fourth derivative in \(x\) of \(\cosh(s\sqrt x)\).

For the half-integer case let \(H(z)=\sinh\sqrt z\). The fourth divided difference of \(H(s^2x)\), divided by \(s^8\), is an integral of \(H^{(4)}(s^2\sum t_i x_i)\) over the standard four-simplex, by the integral formula for divided differences (iterated fundamental theorem of calculus). Its derivative in \(s\) is strictly positive because \(H^{(5)}(z)>0\) for \(z>0\). In detail, at \(z=b^2,\ b>0\), multiplying that fifth derivative by \(32b^9\) gives
\[
  (b^4+45b^2+105)\cosh b-(10b^3+105b)\sinh b.
\]
Replace \(\sinh b\) by \(\cosh b\) for a lower bound. The residual polynomial is
\[
       (b-2)^2(b-3)^2+8(b-2)^2-13(b-2)+11>0 .
\]
Hence the divided difference cannot vanish together with its derivative. This proves the second exclusion.

## Conclusion

Where \(f\ne0\), \(W=f^2(f''/f)'\). Multiplicity at least four would make \(f''-a f\) vanish to order at least five with \(a=f''/f\) evaluated at that point. At a simple zero of \(f\), vanishing of \(W\) forces \(f''=0\). Choose \(a=f'''/f'\) there. Then \(g=f''-a f\) vanishes to order \(k\ge2\), and \(W=f g'-f'g\) has precisely order \(k\). By the first exclusion \(k\le4\). Finally, at a zero of \(f\) of order \(k\ge2\), direct expansion gives order \(2k-3\) for \(W\), and \(k\le3\) by the second exclusion. Thus the bound four is valid throughout. Its sharpness is immaterial here.

The most delicate input is positivity of the minors, which used the two kernels above. The proof after reduction even allows independent signs at the six nodes. No inference about arbitrary complex zeros is intended. See the [exact checks](tools/check_e7_signed_plane.py) for tests of these formulas.
