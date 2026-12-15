# The critical determinant for every strictly dominant weight of \(A_3\)

## Statement

On \(SL_4\) take the irreducible character \(\Phi=\chi_\lambda\) whose three Dynkin labels are \(p-1,q-1,r-1\), with **arbitrary** integers \(p,q,r\ge2\). Write
\[
      g=\gcd(p,q,r),\qquad
      \Theta=t^{(g-1)\rho}\prod_{\beta>0} S_{g-1}(t^{-\beta}),
      \qquad S_l(x)=1+x+\cdots+x^l ,
\]
where \(\rho\) is the Weyl vector. Thus \(\Theta=1\) if \(g=1\). For the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) in [logarithmic-gradient coordinates](https://arxiv.org/abs/1701.01538), put \(J=\det D^2\Phi\), with \(D\) denoting logarithmic derivatives.

**Theorem (project deduction).** On the simply connected torus,
\[
                              J=\Theta K
\]
with \(K\) **reduced irreducible**. The factors of \(\Theta\) map into root lines. The same description holds up to a Laurent unit for the critical divisor on the effective torus, and its residual component stays reduced irreducible on every connected finite torus isogeny. Thus at most one interior component can contribute a divisorial branch. Counting the ramified points over its image and determining the monodromy require the separate fold comparison.

The main issue is to exclude extra global factors whose edge roots are roots of the simple strings. A root may be common to two of the shifted labels without dividing the third, or equal labels may cause cancellation between leading terms. We handle these possibilities without assuming coprimality, absence of singular faces, or equality of the labels. Standard inputs are the Weyl character and denominator formulas. We use the local arguments of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md), identifying all changes below. No priority claim is intended.

## Reduction to three edges

By the alternant,
\[
                \Phi=\Theta\,\chi_{\lambda'}(t^g),
\]
where the shifted labels of \(\lambda'\) are \(p/g,q/g,r/g\). Thus each zero component of \(\Theta\) is a root binomial occurring in \(\Phi\). On it \(D\Phi\) lies on its root line and \(D^2\Phi\) has rank at most two. The factors of \(\Theta\) are reduced, also on finite isogenies. Hence \(\Theta\) divides \(J\).

It is convenient to divide out the monomial as well. Put \(u=t^\lambda\), use the simple negative-root coordinates \(x_i=t^{-\alpha_i}\) on the adjoint torus, and study
\[
          k=\frac{J/u^3}{\prod_{\beta>0}S_{g-1}(x^\beta)} .
\]
Here \(x^\beta=t^{-\beta}\). This is a polynomial, since the numerator is a polynomial and the indicated denominator divides it on the torus and has no coordinate factor. Irreducibility means on that torus and up to units. Under a Weyl change of chamber this expression changes only by a Laurent monomial and nonzero scalar. Passing to its pullback gives \(K\) up to a unit.

Write \(\lambda=\sum a_i\alpha_i\), with
\[
       (a_1,a_2,a_3)
       =\tfrac14(3p+2q+r-6,\ 2p+4q+2r-8,\ p+2q+3r-6).
\]
At each vertex the normalized character \(f=\Phi/u\) in that chamber starts with \(1+\sum x_i\). Hence the first term of \(k\), up to scalar, is
\[
                    \sum_i a_i^2\prod_{j\ne i}x_j .
\]
It is irreducible, and each monomial of \(k\) uses at least two distinct variables by the independent-column expansion of the determinant. These facts give the following three conclusions exactly as in the linked proof.

* In each chamber, after normalizing monomial factors by coordinate minima, precisely one Laurent factor vanishes at the vertex. It occurs once. This is the same factor in every chamber since it alone vanishes identically on each adjacent edge.
* If any other nonmonomial factor exists it has some edge restriction with a nonzero root. Indeed its support has a coordinatewise minimum in every chamber. Two different adjacent minima must occur and both survive in the edge restriction there. Thus it suffices to work with edges in the dominant chamber, allowing Weyl transport.
* Once all further factors are excluded, irreducibility persists on every connected isogeny. The lowest monomial condition gives smooth torus zeros of the initial forms for winding orders \((1,1,1)\) and all permutations of \((2,2,1)\). The corresponding loops on the smooth divisor generate the full coordinate winding lattice.

Fix an edge variable \(x=x_i\) with other variables \(y,z\). Write \(a_y,a_z\) for their coefficients and \(d_i\) for the **unshifted** edge label. Let \(L_y=1+x\) if \(y\) is adjacent to \(x\), \(L_y=1\) otherwise, and similarly for \(z\). Along the edge the normalized character has expansion
\[
 f=S(x)(1+yL_y+zL_z)+O((y,z)^2),\qquad S=S_{d_i}.
\]
Here and below use the following exact formula for \(f\) to check expansions. In the order of the three simple roots let \(t=(t_1,t_2,t_3,t_4)\) be the determinant-one eigenvalues, \(x_j=t_{j+1}/t_j\), and \(h=(p+q+r,q+r,r,0)\). Divide the alternating determinant of \(t_i^{h_j}\) by its highest monomial. Its resulting numerator is
\[
 N=\sum_{v\text{ permutes }h}\operatorname{sgn}(v)
              x_1^{h_1-v_1} x_2^{h_1+h_2-v_1-v_2} x_3^{v_4},
 \qquad f=N\big/\prod_{\beta>0}(1-x^\beta),                        \tag{1}
\]
with sign relative to \(h\). Every exponent of \(y\) or \(z\) in \(N\), when positive, is at least its shifted label, hence at least two. More generally these exponents are sums of the successive gaps, with nonnegative integer coefficients. An exponent equal to the minimal gap across a cut arises by interchanging just its two boundary entries across that cut, with free permutations on either side. These statements follow by subtracting the sums for the selected sets of largest entries in (1). Reversing the entire diagram exchanges \(p,r\) and reverses all three variables.

With \(D_x=x\partial_x\), put \(P=D_xS/S,\ W=S^2 D_xP\). The full degree-one term of \(J/u^3\) in \(y,z\) is
\[
               W S\,(a_z^2 yL_y+a_y^2 zL_z).                      \tag{2}
\]
For example apply the log Hessian expansion of the linked proof, now retaining the extra factor \(S\) in the determinant. For \(k\) divide (2) by \(S_{g-1}(x)\). Any additional factor must, on the edge, divide **both** coefficients. The off-unit-circle roots of \(W\) cannot occur. The argument at formula (5) of the linked proof uses only the displayed first layer, simplicity of these roots, and \(2a_i-\sum_{j\sim i}a_j=d_i\). It gives an irreducible initial form there. All nonzero roots of \(W\) are simple and off the unit circle, as proved there for an arbitrary single string. The distinguished factor already passes through every edge point.

Thus we must exclude only

1. roots \(x_0\ne1\) of \(S\) whose orders do not divide \(g\), and
2. \(x_0=-1\) on the middle edge, the additional common zero from the two \(L\)'s.

On an end edge it suffices by reversal to take \(x=x_1,\ y=x_2,\ z=x_3\). On the middle edge use \(x=x_2,\ y=x_1,\ z=x_3\). In particular the names \(a_y,a_z\) depend on the edge.

## A local formula at a string zero

Let \(S(x_0)=0\). Write \(D_0=S'(x_0)\ne0\), \(w=f/D_0\) and solve
\[
                      x=x_0\exp X(w,y,z).
\]
These are regular analytic coordinates. We use \(\nabla\) for the two log derivatives in \(y,z\) **holding \(w\) fixed**, and write \(X''\) for their Hessian. Define
\[
 \mathcal D=x\partial_x f,\quad b=(a_y,a_z)^t+a_i\nabla X,\quad
 g_0=\nabla\log\mathcal D,\qquad c=b-g_0 .
\]
For a two-vector \(v\) put \(v^\perp=(v_z,-v_y)^t\). Use the frame consisting of \(D_x\) and the two log directions keeping \(w\) fixed, the latter written \(D_j+(\nabla_j X)D_x\) in the original variables. This basis change has determinant one. In that frame the log Hessian of \(\Phi\) divided by \(u\) has first diagonal entry \(h_*\) regular, mixed column \(C\), and lower block \(B\), where
\[
          C=-\mathcal D c+ f a_i b,\qquad
          B=-\mathcal D X''+f bb^t.
\]
Indeed the tangential derivatives of \(f\) vanish. Differentiating them a second time produces the correction \(-\mathcal D X''\) from the varying frame. In particular for \(j=J/u^3\)
\[
                  j=h_* \det B-(C^\perp)^t B C^\perp .
\]
Let \(X_0=X(0,y,z)\), \(B_0=j(0,y,z)\), \(L=\partial_w j(0,y,z)\). It follows that
\[
 \begin{aligned}
 B_0&=h_*\mathcal D^2\det X_0''+
            \mathcal D^3(c^\perp)^t X_0'' c^\perp,\\
 L&\equiv-D_0\mathcal D^2(c^\perp)^t
                   (\log\mathcal D)'' c^\perp
                 \pmod{\mathfrak a}.                               \tag{3}
 \end{aligned}
\]
All quantities on the right are evaluated at \(w=0\). Here \(\mathfrak a\) is the monomial ideal generated by the support of \(X_0\), zero if \(X_0=0\). For the second identity, differentiation in \(f\) gives \(X_f=1/\mathcal D\). Thus modulo \(\mathfrak a\) the derivative of \(B\) is \((\log\mathcal D)''-g_0g_0^t+bb^t\). The last two terms cancel in the indicated quadratic form since \(c=b-g_0\). Other differentiated terms contain \(X_0''\). This proves (3), including its sign.

Two simple tests will be used repeatedly.

* If \(X_0\) begins in degree \(m\ge2\), then the degree-\(m\) part of \(B_0\) is obtained by applying a nonzero multiple of \((a_z D_y-a_y D_z)^2\) to that initial term. If \(X_0\) is divisible by a monomial, so is \(B_0\).
* Write \(j=B_0+wL+w^2 R\) with \(R\in(y,z)\), since \(j\) vanishes on the edge. If the possible extra edge root has multiplicity one, its factor is locally a graph \(w=\psi(y,z)\), by the implicit function theorem. If \(L\) has nonzero linear part \(L_1\) and \(B_0\) has first degree \(m\ge2\), substitution forces \(\psi\) to have order \(m-1\), and \(L_1\) must divide the leading part of \(B_0\). Moreover on the smooth germ \(L=0\), \(B_0\) must have order at least \(2m-1\). These follow by comparing orders in the same equation.

## An end edge

Here \(x_0^p=1\), \(x_0\ne1\), and the order does not divide \(g\). The permitted multiplicity in (2) is one. Up to a nonzero scalar the linear part of \(L\) is
\[
                       a_z^2(1+x_0)y+a_y^2 z .
\]

If \(x_0^q\ne1\), then \(X_0\) begins with a nonzero multiple of \(y^q\). Indeed at \(x=x_0\) in (1) the two leading rows cancel unless their assigned entries differ by an amount not divisible by the order. The first such assignment exchanges the second and third entries, giving coefficient up to sign \(1-x_0^{p+q}\) at \(y^q\). Terms with \(y=0\) cancel in pairs. Solving \(N=0\) for \(x\) at its simple edge root gives the assertion. Hence \(B_0\) has the same pure leading monomial, incompatible with the graph test.

Suppose then \(x_0^q=1,\ x_0^r\ne1\). In (1) at \(x=x_0\) the last entry of \(h\) must appear in the first pair or the summand cancels on swapping that pair. Surviving terms have \(y\)-exponent at least \(q+r\) and \(z\)-exponent at least \(r\). Equality in both comes from \((h_1,0,h_2,h_3)\) and its first swap, with coefficient \(1-x_0^{p+q+r}\ne0\). Hence \(X_0\) is the monomial \(Y=y^{q+r}z^r\) times a unit. Set
\[
                         T=a_z(q+r)-a_y r .
\]
If \(T\ne0\), the same is true of \(B_0\). This already excludes an extra factor when \(x_0\ne-1\), by the linear divisibility test.

### Possible tangent cancellation on the end edge

If \(T=0\), the coefficient formulas give
\[
 p(q-r)+2q^2+qr+r^2-6q+2r=0 .
\]
The part independent of \(p\) is positive for \(q,r\ge2\), so \(r>q\). Equivalently
\[
           p=r+2q+2+\frac{4q(q-1)}{r-q}>r>q .
\]
For local orders write \(O_j\) for terms of total degree at least \(j\) in \(y,z\). Notice that \(x_0=-1\) is impossible here. It would require \(p,q\) even and \(r\) odd. The denominator \(r-q\) is odd, so the integer quotient \(4q(q-1)/(r-q)\) is even. The expression for \(p\) makes it odd, a contradiction. Thus \(q\ge3\).

We have
\[
          X_0=\mathrm{const}\cdot Y
                   \left(1+O_q\right).
                                                                    \tag{4}
\]
For this expansion use \(N\) directly. After factoring \(Y\) at \(x_0\), the first correction to its leading term is of order \(q\), by swapping the last two assigned positions. Changing the other entry of the first pair costs at least \(p>q\) more in \(y\). The derivative \(\partial_x N(x_0,y,z)\) has no corrections below order \(q\) by the gap test. Nonlinear terms in implicit inversion only contribute higher order after dividing by \(Y\).

In using (3) at \(T=0\) one **must also vary \(c\)**. The contribution of the first monomial \(Y\) to the second term there is proportional to
\[
               Y\,\big((q+r)c_z-r c_y\big)^2 .
\]
The expression in parentheses has zero constant and linear part
\[
                        U=r(1+x_0)y-(q+r)z .
\]
Indeed \(\mathcal D\) has first relative terms \((1+x_0)y+z\) by (1), and \(X_0\) has high order. The determinant term in (3) is divisible by \(Y^2\). Consequently when \(q>2\), \(B_0/Y\) starts with a nonzero multiple of \(U^2\). For \(x_0\ne-1\), the linear form \(U\) and the linear part of \(L\) are nonproportional. The divisibility test excludes an extra factor.

### The shared root \(-1\) on the end edge

This remains when \(x_0=-1\), \(p,q\) even and \(r\) odd. Put
\[
            B_y=\begin{cases}1&q>2,\\-2/p&q=2.\end{cases}
\]
Along \(w=0\) the logarithm of \(\mathcal D\) has coefficient one at \(z\), zero at \(y\), and \(B_y\) at \(y^2\). Indeed the denominator of (1) contributes one at \(y^2\) after taking its negative log. For \(q=2\) the derivative of the numerator gives the additional \(-(p+2)/p\), by differentiating the terms from interchanging entries two and three in (1). The displacement \(X_0\) contributes nothing in these orders. Equation (3) gives on the smooth graph \(L=0\)
\[
                    z=-4B_y(a_z/a_y)^2 y^2+O(y^3).
\]
If \(T\ne0\), \(B_0\) there has order \(q+3r\), since it is \(Y\) times a unit. This is less than \(2(q+2r)-1\), contradicting the graph test.

This eliminates all end-edge roots, since the parity argument above already excludes tangent cancellation at this root.

## The middle edge away from \(-1\)

Here \(x_0^q=1\), \(x_0\ne1,-1\), and the order does not divide \(g\). Up to nonzero scale the linear part of \(L\) is \(a_z^2 y+a_y^2 z\). Consider the list of powers
\[
                     y^p\ \text{if }x_0^p\ne1,\qquad
                     z^r\ \text{if }x_0^r\ne1.                       \tag{5}
\]
The first homogeneous term of \(X_0\) consists precisely of the least-degree members of this nonempty list, with nonzero coefficients. Indeed in (1) pair terms under swapping positions two and three. The pair cancels unless an entry in their pair differs modulo the order from the other. This requires bringing in \(h_1\) when \(x_0^p\ne1\), or \(h_4\) when \(x_0^r\ne1\), costing at least \(p\) in \(y\) or \(r\) in \(z\), respectively. The adjacent exchanges realize these costs without cancellation. As before implicit inversion preserves the initial terms. This proof of (5) also works at \(-1\) when its order does not divide \(g\).

A single leading monomial is incompatible with divisibility by the linear part of \(L\). When both occur, \(p=r\), \(a_y=a_z=A\), and the two coefficients are equal by reversal symmetry. For even \(p\) the leading term of \(B_0\) still does not vanish at \(z=-y\). It remains to check odd \(p=r\ge3\).

In this case \(q\ge3\) as well, and \(X_0=\mathrm{const}\cdot(y^p+z^p)+O_{p+2}\), with no intervening degree. Indeed the next nonzero terms of \(N(x_0,y,z)\) cost at least another gap, all at least three, and \(\partial_xN\) has no terms of degree one. Put \(C=1+x_0\), \(U=(1+x_0^2)/2\). At \(w=0\), up to a constant,
\[
 \log\mathcal D=C(y+z)+U(y^2+z^2)+x_0 yz+O_3,
\]
by (1) since only the denominator contributes through degree two. Thus (3) implies that the graph \(L=0\) begins
\[
              z=-y+H y^2+O(y^3),\qquad H=-8U/C-4C/A .
\]
Indeed the contraction in (3) through degree two is
\(A^2 C(y+z)+4A^2U(y^2+z^2)-4A C^2 yz\). The mixed term \(x_0 yz\) of the logarithm is killed in this order by equal \(a_y,a_z\).

On this graph the coefficient of \(y^{p+1}\) in \(B_0\), up to nonzero scale, is \(A^2 p H+4 A C\), by using
\[
                (A-Cz)^2 y^p+(A-Cy)^2 z^p
\]
in (3). This coefficient cannot vanish, since vanishing would require
\[
          A p (1+x_0^2)+(p-1)(1+x_0)^2=0,\qquad
          \operatorname{Re}x_0=-\frac{p-1}{Ap+p-1}.
\]
The last value is rational strictly between \(-1/2\) and zero. Twice the real part of a root of unity is an algebraic integer. This is impossible. The order \(p+1<2p-1\) contradicts the graph test. In particular the equal-label cancellation at first order does not give another determinant factor.

## The middle edge at \(-1\)

Use the positive linear form in the two variables
\[
                         E=a_z^2 y+a_y^2 z .
\]
We first handle the case in which the central string is a unit, then its vanishing.

### Even middle label, \(q\) odd

Here \(S(-1)=1\) and the common root in (2) has multiplicity one. Define
\[
 c_y=\begin{cases}2&p=2,\\6&p>2,\end{cases}\quad
 c_z=\begin{cases}2&r=2,\\6&r>2,\end{cases}\quad
 \tau=1+\frac{4}{(q-1)(q+1)} .
\]
The homogeneous initial part of \(j\) in \((w=x+1,y,z)\), up to a unit, is
\[
        (w-y-z) E
       +a_z^2(c_y-\tau)y^2+a_y^2(c_z-\tau)z^2
       +2\tau a_y a_z yz.                                         \tag{6}
\]
To see this, the log of \(f\) near the central edge differs from \(\log S\) by terms starting with
\[
          w(y+z)+B_y y^2+B_z z^2-yz,\quad
          B_y=\mathbf1_{p>2},\qquad B_z=\mathbf1_{r>2}.
\]
The negative log denominator in (1) accounts for the coefficients with \(B_y=B_z=1\). For \(p=2\) the \(y^2\) numerator correction at \(-1\) is
\(-(1-(-1)^{q+p})/(1-(-1)^q)=-1\), and likewise for \(z\). In the log Hessian of the logarithm, eliminate the first diagonal entry \(D_x^2\log S(-1)=(q-1)(q+1)/4\). The mixed entries start with \(-y,-z\), hence the correction subtracts \((\tau-1)(y,z)^t(y,z)\). Before that correction the lower diagonal begins \(wy+4B_y y^2-yz,\ wz+4B_z z^2-yz\), and the off-diagonal \(-yz\). Contract the adjugate of this corrected initial block with \((a_y,a_z)\) as in (1) of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md). This gives (6).

The constant term in \(w\) is not divisible by \(E\). Indeed on \(E=0\) the required nonvanishing is
\[
       (c_y-\tau)a_y^2+(c_z-\tau)a_z^2-2\tau a_y a_z\ne0.
\]
For two sixes this is positive. For two twos \(a_y=a_z\) and \(\tau>1\), giving a negative result. For \(c_y=2,c_z=6\), \(a_y<a_z\), and \(1<\tau\le3/2\) makes the expression strictly positive. The interchange is identical. Thus (6) is irreducible by primitivity in \(w\), excluding another factor.

### Odd middle label, \(q\) even

Return to \(w=f/D_0\) and (3), now \(D_0=q/2\). Set
\[
 B_y=\begin{cases}-2/q&p=2,\\1&p>2,\end{cases}\qquad
 B_z=\begin{cases}-2/q&r=2,\\1&r>2,\end{cases}
\]
and
\[
                    Q_2=4B_y a_z^2 y^2+4B_z a_y^2 z^2
                                  -(a_z-a_y)^2 yz .
\]
Up to an overall scalar \(-D_0^3\), the initial homogeneous part of \(j\) is
\[
          w^2 E+w Q_2
           -\frac9{D_0}
                 \big(\mathbf1_{p=3}a_z^2 y^3
                       +\mathbf1_{r=3}a_y^2 z^3\big).               \tag{7}
\]
Here \(X_0\) is zero identically if both \(p,r\) are even, since the order divides \(g\). Otherwise (5) shows that \(X_0\) starts in the least odd degree among \(p,r\). At degree three each present coefficient is \(-1/D_0\): the corresponding correction in \(f(-1,y,z)\) is \(-1\) by the adjacent exchange, and taking \(\log(x/x_0)\) reverses the displacement sign. Hence (3) gives the last two pure terms of (7) in the indicated normalization. In the coefficient of \(w\), the log of \(\mathcal D\) at \(w=0\) starts up to a constant with \(B_y y^2+B_z z^2-yz\), as in the end test. The denominator contributes \(y^2+z^2-yz\). For \(p=2\) the derivative of the alternating pair supplies the extra \(-(q+2)/q\) at \(y^2\), and similarly at \(z^2\). This proves the term \(wQ_2\) from (3). Finally (2) supplies \(w^2 E\). No pure power of \(w\) occurs.

In all cases \(Q_2\) is coprime to \(E\). Evaluate on \(E=0\). Up to nonzero scale the result is
\[
              4 B_y a_y^2+4 B_z a_z^2+(a_z-a_y)^2\ne0 .
\]
When both \(B\)'s are one this is positive. When both are negative we have \(a_y=a_z\). If just \(B_y<0\), then \(|B_y|\le1\) and \(a_y<a_z\), giving strict positivity. This verifies also the interchanged case.

If \(p,r\) are both even, the prescribed Weyl-vector factor at this edge is a unit times \(w\). Dividing it out leaves initial form \(w E+Q_2\), irreducible by coprimality. This excludes any other factor.

Otherwise the possible multiplicity of an extra edge root is at most two, by (2). A factor meeting the edge with multiplicity \(b=1\) or \(2\) has initial form of degree exactly \(b\) containing \(w^b\). Indeed its order is at most \(b\), and the complementary factor has order at most \(3-b\) by the lowest edge term \(w^2 E\). Equality is forced by the cubic initial degree. A quadratic containing \(w^2\) cannot divide (7), since the complementary linear form would have to be proportional to \(E\), which does not divide \(Q_2\).

If a cubic pure term occurs, a linear factor through the edge would give a root \(w=\ell(y,z)\), linear, of (7).

* For just the \(y^3\) term this forces \(\ell\) a nonzero multiple of \(y\) by divisibility. Its \(yz^2\) coefficient in \(\ell Q_2\) cannot cancel, since \(B_z\ne0\). The case of just \(z^3\) is the same.
* If \(p=r=3\), divide by \(a_y^2=a_z^2\). On \(z=-y\) the only surviving term is \(8w y^2\), so \(\ell=t(y+z)\). The two coefficient equations from (7) are
  \(t^2+4t-9/D_0=0\) and \(2t^2+9/D_0=0\). These are inconsistent since the second forces \(t\) nonzero purely imaginary.

This leaves only odd shifted labels of size at least five among those present. Let \(m\ge5\) be the smallest such odd label. Then (7) factors as \(w(w E+Q_2)\), so a possible additional linear initial form is precisely \(w\). Its actual local graph \(w=\psi(y,z)\) must have order at least two. The first part of \(B_0\) is a nonzero scalar times a pure \(m\)-th power if just one label attains \(m\), or times \(y^m+z^m\) if both do, by (5) and (3). Since \(L\) starts with a nonzero multiple of \(Q_2\) and \(R\in(y,z)\), substituting in \(B_0+wL+w^2 R=0\) forces \(\psi\) of order \(m-2\) and \(Q_2\) dividing that first part. It cannot divide a pure power since both square coefficients are nonzero. In the equal case \(Q_2\) is proportional to \(y^2+z^2\), also impossible since \(m\) is odd.

This excludes the last possible edge factor, proving the theorem. The need to analyze graph terms beyond the first homogeneous part is visible both at equal end labels and at shared end-edge roots. Looking only at the vanishing of the determinant on the face would miss these possibilities.

## Checks

See the [monodromy argument](A3_REGULAR_MONODROMY.md) for the separate passage from this determinant result to permutations. Run the [local algebra tests](tools/audit_regular_a3.py) from this directory.

~~~sh
sage -python tools/audit_regular_a3.py
~~~

The checks use the full Weyl alternant (1) and differentiate directly before extracting the specified local terms. At the middle edge root \(-1\), eight choices of shifted labels test (6) and (7), including opposite signs and one-sided corrections. On three other arcs the script solves for the string root over truncated cyclotomic series, then computes the original determinant and its transverse derivative using the product rule on the numerator and denominator. For \((5,3,5)\) at a middle primitive cube root it gives order six on the quadratic graph specified by \(L=0\). For \((4,2,3)\) on the first edge at \(-1\) it gives order eleven. For \((40,4,6)\) on the first edge at a primitive fourth root, the tangent coefficient \(T\) really is zero. Along the linear zero direction of \(L\) the determinant on \(w=0\) has order 18 as predicted by the varying tangent contraction. All tests passed. The arbitrary-label argument is the proof, including exclusion of other possible edge roots.
