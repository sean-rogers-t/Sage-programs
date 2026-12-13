# First edge for adjacent initial labels in \(B_3,C_3\)

This local lemma is part of the [adjacent-label proof](BC3_ADJACENT_FIRST.md). Take labels \((a,b,0)\), both \(a,b>0\), and put
\[
 l=1\text{ in B},\qquad l=2\text{ in C},\quad
 P=a+1,\quad Q=b+1,\quad A=a+b,\quad U=(a+2b)/2.
\]
Our coordinates around the \(a\)-edge are
\[
 x=t_2/t_1,\quad y=t_3/t_2,\quad z=1/(t_2t_3),\quad
 t^\lambda=x^{-A}(yz)^{-U}.
\]
In B we have the additional \(w=1/t_2\) with \(w^2=yz\). Put \(\delta=1\) there and zero in C, omitting all terms involving \(w\) in C. Use total degree one on \(y,z,w\). The transverse coefficient ring in B is the integral graded ring
\(\mathbb C[y,z,w]/(w^2-yz)\). We use its completion near the edge. This is also the even subring in two square-root variables. The log operators \(\nabla=(D_y,D_z)\) give \(w\) bidegree \((1/2,1/2)\). Put \(T=D_y-D_z\), which kills \(w\).

Write \(f=\Phi/t^\lambda,\ j=\det D^2\Phi/t^{3\lambda}\), omitting the constant determinant of the coordinate frame. Suppose the factors considered are regular here after monomial removal, and there is a distinguished factor vanishing along the edge. The question is whether any **other** factor having nonzero edge restriction can have a root of that restriction at \(x=\xi\ne0\). We prove that no such root is possible after removing the single contracted binomial \(1+x\) in C when \(P,Q\) are both even. The ambient argument supplies regularity and the distinguished factor. In the final exceptional graph test we also use its exclusion of changes across the other edge orbit. The tests below work on the singular transverse chart of B.

## The signed numerator

Set \(h_j=\sum_{i=0}^j y^{j-i}z^i,\ H_j=h_j+\delta w h_{j-1}\), with \(h_{-1}=0\). Write \(R=(yz)^{l/2}\), so \(R=w\) in B. The shifted vector frequencies are \(K=k+P,\ k=l/2+Q,\ l/2\). Expand their three-row signed sine alternant along the first two rows and cancel the last-coordinate denominator. Up to normalization already included in \(f\), the resulting numerator begins
\[
  1-x^P -(1-x^{P+Q})H_Q
        +(1-x^{P+Q+l})R H_Q
        +x^P(1-x^Q)H_{P+Q}+\cdots .
\]
Indeed the displayed frequency pairs are \((K,k),(K,l/2),(K,-l/2),(k,l/2)\). Their grades are \(0,Q,Q+l,P+Q\). Remaining pairs have grade at least \(\min(P+Q+l,2Q+l)\), by subtracting the selected signed frequency sum from \(K+k\). The denominator is
\[
 (1-x)(1-xyz)(1-R)(1-x^l R)
       \prod_{d=y,z}(1-d)(1-xd).
\]
If \(l=2\) and \(P,Q\) are even all three frequencies are odd, and on \(x=-1\) the two rows are proportional. Thus \(\Phi\) vanishes there and that hypersurface is contracted into the root direction. In rank three \(j\) then contains the binomial as well.

Put \(S=1+\cdots+x^a\). The first edge terms are
\[
 f=S\left(1+(1+x)(y+z+\delta w)\right)+O_2,\qquad
 j=U^2 S W (1+x)(y+z)+O_2,\qquad W=S^2 D_x^2\log S .
\]
For the determinant use its Hessian compressed in direction \(T\) at first order, noting \(T^2 w=0\). The same local coefficient argument as in the [A3 edge proof](A3_ADJACENT_MONODROMY.md) therefore leaves just the nonzero roots of \(W\), the nonidentity \(P\)-th roots, and \(-1\).

## Where \(S\) is a unit

At a root of \(W\), the root is simple and off the unit circle by the [string lemma](RHO_MULTIPLE_MONODROMY.md). Write the log-coordinate Hessian divided by \(\Phi\) as log-character Hessian plus the log-gradient square. At the edge point only the latter rank-one matrix survives. Compress to its kernel spanned by \(T\) and
\[
     D_x+d(D_y+D_z),\qquad d=(D_x\log S-A)/(2U)
\]
at that point. The leading quadratic of the determinant is the determinant of this first-order compression times a unit. It is linear in the edge displacement with coefficient proportional to \(y+z\), since that displacement contributes only to the last diagonal entry and \(D_x^2\log S\) vanishes simply. At \(y+z=0\) the first diagonal entry is zero, but the mixed entry is
\[
                  (D_x(1+x)+d(1+x))(y-z).
\]
The coefficient is nonzero. After division by \(1+x\) and multiplication by \(2U\) it becomes
\[
               D_x\log S-a/2+U(x-1)/(x+1).
\]
Both terms have real parts of the same strict sign off the unit circle, by expressing the centered string derivative through the unit roots. Thus the constant term of this quadratic in the edge displacement is not divisible by \(y+z\). An extra factor would restrict simply by the edge coefficient and yield a graph of that displacement over the transverse ring, impossible already to first order.

Now let \(P\) be odd at \(x=-1\), so \(S=1\). Put \(d_0=(P^2-1)/4\ne0\), the central log Hessian pivot \(D_x^2\log S\). To degree two in \(x+1,y,z,w\) we have, modulo terms killed by \(T\),
\[
 \log(f/S)=(x+1)(y+z)+y^2+z^2-[Q=2]H_2 .
\]
This follows directly from the numerator and denominator. Eliminate the central pivot and contract along \(T\). Up to a nonzero factor the first determinant is
\[
 T^2\log(f/S)-(y-z)^2/d_0
\]
through degree two. Indeed the remaining log-gradient square has nonzero component in the other angular direction. Its \(T\) component before pivot elimination is already of order two. Equivalently use the Schur complement of the full two-dimensional invertible block in the edge direction and \(D_y+D_z\), whose inverse at the edge has first diagonal entry \(1/d_0\). Again the edge displacement coefficient is proportional to \(y+z\). Substituting \(z=-y\) gives
\[
             (8[Q>2]-4/d_0)y^2\ne0 .
\]
The mixed term \(w(y+z)\) of \(H_2\) in B contributes zero at that substitution. This excludes the graph also here.

## Tools at string zeros

Let \(S(\xi)=0,\ D_0=S'(\xi),\ g=f/D_0\). Write \(x=\xi\exp X(g,y,z)\), with the dependence on \(w\) understood, and \(X_0=X(0,y,z)\). Implicit inversion in \(x\) works over either completed ring since the derivative is a unit. Put
\[
              j=B_0+g L_0+g^2 R_0,\qquad R_0=O_1
\]
where the last order refers to the transverse variables only. We recall exactly what the [local determinant identities](A3_REGULAR_DETERMINANT.md) give here. Their proof uses only the commuting log derivatives and the chain rule, valid also with the half-degrees above. Write \(\mathcal D=D_x f\) evaluated at \(g=0\), and \(c=(U,U)+A\nabla X_0-\nabla\log\mathcal D\). When \(X_0\) starts in degree \(m\ge2\),
\[
 \begin{split}
 B_0 &=\mathcal D^3(c_z,-c_y)X_0''(c_z,-c_y)^t+O_{2m},\\
 L_0 &=-D_0\mathcal D^2(c_z,-c_y)
             (\log\mathcal D)''(c_z,-c_y)^t+O_m .
 \end{split}
\]
Double primes denote the log angular Hessian, with the outside vectors held fixed. Thus the first part of \(B_0\) is obtained by applying \(T^2\) to the initial of \(X_0\), up to nonzero scalar, provided the result is nonzero. These formulas also work for \(X_0=0\) with infinite order.

### Roots other than minus one

Here the multiplicity bound for an extra edge root is one. The initial of \(L_0\) is proportional to \(y+z\), since the linear part of \(\log\mathcal D\) is \((1+\xi)(y+z+\delta w)\). A factor would supply a graph \(g=\psi\) with zero constant term. Since \(B_0=-\psi(L_0+\psi R_0)\), when \(B_0\) has order \(m\), the graph has order \(m-1\). Thus \(y+z\) must divide the leading part of \(B_0\), and in C the restriction of \(B_0\) to the smooth graph \(L_0=0\) must even have order at least \(2m-1\).

The initial of \(X_0\) is proportional to \(H_Q\) if \(\xi^Q\ne1\) and to \(R H_Q\) otherwise. In the second case \(\xi^l\ne1\), and the term with coefficient \(1-x^Q\) vanishes at \(\xi\). In B, \(T^2 H_Q\) cannot be divisible by \(y+z\). At \(z=-y\) precisely the even-indexed one of \(h_Q,h_{Q-1}\) gives a nonzero contribution, by
\[
               \sum_{j=0}^k (-1)^j(k-2j)^2=k(k+2)
                      \qquad(k>0\ {\rm even}).
\]
Since \(w^2=yz\) there, multiplication by \(w\) cannot erase it. The same reasoning in C works for even \(Q\).

For odd \(Q\) in C, \(Q\ge3\). We have \(m=Q\) or \(Q+2\). In both cases \(X_0\) has **zero** next homogeneous term, by the displayed signed expansion. Indeed the next possible signed replacement costs two extra grades. In the second case the possible grade \(P+Q\) term is absent at \(\xi\), and implicit substitution does not change the next term. At \(g=0\) one has through degree two, up to a constant,
\[
                  \log\mathcal D=C_0(y+z)+V(y^2+z^2)+c_* yz,
       \qquad C_0=1+\xi,\qquad V=(1+\xi^2)/2 .
\]
The mixed coefficient \(c_*\) is immaterial. By the \(L_0\) formula its zero graph has
\[
           z=-y+H y^2+\cdots,\qquad H=-8V/C_0-4 C_0/U .
\]
On this graph the degree \(m+1\) coefficient of \(B_0\), up to nonzero scale, is
\[
                 HK/2+2 C_0 m/U,\qquad K=Q^2+2Q-2.
\]
For detail, apply the contraction to the initial \(h_Q\) or \(yz h_Q\). In the alternating sum the first and third moments of \(Q-2j\) are \(Q+1\) and \((Q+1)K\) by pairing adjacent terms. Changing \(z\) contributes half the third moment times \(H\), since the second moment vanishes. The change of the outside vector to \((U+C_0 y,-U+C_0 y)\) contributes \(2 C_0 m/U\) times the first moment. This gives the coefficient.

Vanishing would imply
\[
   \frac{\Re \xi}{1+\Re\xi}
      =\frac{1+\xi^2}{(1+\xi)^2}
      =\frac{m-K}{UK}.
\]
The right side is rational and strictly between minus one and zero, since \(K>m,\ U>1\). Thus \(2\Re\xi\) would be a rational algebraic integer strictly between minus one and zero. This is impossible. The graph order is therefore \(m+1<2m-1\), excluding the extra factor.

### Minus one, \(P\) even

Now \(D_0=P/2\). In C with even \(Q\), \(X_0=0\) because of the global binomial. Otherwise the expansion at \(g=0\) gives the following initials.
\[
 \begin{array}{c|c|c}
  & m& \text{initial of }X_0\\\hline
 Q\text{ odd}&Q&-H_Q/D_0\\
 Q\text{ even in B}&Q+1&w H_Q/D_0
 \end{array}
\]
Indeed even at \(P=2\) the term of grade \(P+Q\) is too late to change either initial. Also \(\log\mathcal D\) has no linear term. Its quadratic part modulo terms killed by \(T\) is
\[
       y^2+z^2-[Q=2]\,(1+2/P)H_2 ,
\]
by differentiating the numerator in \(x\) at minus one and using the denominator units. Write \(E=1-[Q=2]\,(1+2/P)\ne0\). By the local identities and the edge coefficient, the initial of \(j\) is the cubic
\[
 \begin{split}
       g^2(y+z)+g\left(4E(y^2+z^2)+
                \delta[Q=2]\,(E-1)w(y+z)\right)+J_3,\\
 J_3=\begin{cases}
     -T^2H_3/D_0 &Q=3,\\
     wT^2H_2/D_0 & Q=2\text{ in B},\\
     0 &\text{otherwise}.
   \end{cases}
 \end{split}
\]
Here we suppressed a common nonzero scalar. For the \(g^2\) term use \(S=D_0 g+\cdots\) on the edge and \(W(-1)=-D_0^2\).

The edge coefficient bounds the extra multiplicity by two. Any additional factor with edge order \(e>0\) must have initial containing the pure \(g^e\) term. Indeed the product has a \(g^2\) times linear angular term, and the distinguished factor vanishes identically on the edge. So all the transverse degree of that term is already used by the latter. In particular an order-two factor would require divisibility of the cubic by \(y+z\), impossible by its \(g\)-coefficient. This also precludes a second factor over the global C binomial. It remains to exclude linear roots except that binomial, where \(g=0\) exactly.

* For \(Q=3\) in C set \(z=-y\). A linear root must be \(g=t(y+z)\) for a constant \(t\). The two coefficients require \(t^2+4t-9/D_0=0,\ 2t^2+8/D_0=0\), impossible.
* For \(Q=3\) in B, \(T^2H_3=9(y^3+z^3)+yz(y+z)+4w(y^2+z^2)\). Setting \(z=-y\) with both choices of \(w\) forces \(g=t(y+z)+w/D_0\). Substituting and reading the odd power of \(w\) forces \(t=0\), then the pure \(y^3\) coefficient fails.
* For \(Q=2\) in B, \(T^2H_2=4(y^2+z^2)+w(y+z)\), and \(E=-1/D_0\). Restriction again forces \(g=t(y+z)+w\). The part even in \(w\), after division by \(y+z\), requires \(t^2(y+z)^2+4Et(y^2+z^2)=0\), hence \(t=0\). **The cubic does admit the root \(g=w\)**. We return to this below.
* In the remaining cases \(J_3=0\) and the only linear root is \(g=0\), since \(y+z\) does not divide the \(g\)-coefficient. This exhausts C with even \(Q\). Otherwise \(m\ge5\), and the actual graph would have order at least two. Substituting as before, the degree-two initial of \(L_0\) must divide the initial of \(B_0\). Thus \(y^2+z^2\) would divide \(T^2 H_Q\) or \(w T^2 H_Q\). But at \(z=i y\), for every positive odd \(k\),
\[
   \sum_{j=0}^k(k-2j)^2 i^j=
    \begin{cases}
      (1+i)(k^2+2k-2) & k\equiv1\bmod 4,\\
      2(1-i)(k+1)& k\equiv3\bmod4
    \end{cases}
\]
by grouping terms in fours. This excludes divisibility in C. In B apply it to the odd one of \(Q,Q-1\), choosing one of the two signs of \(w\) so its contribution survives.

### The remaining graph in B

Here \(P\) is even, \(Q=2\), and a possible extra edge root would be simple with
\[
                      x+1=w+O_2 ,
\]
since \(g\) has initial \(x+1\). At most one such root can occur, counting multiplicities, by exclusion of order two. Use the aggregate of extra factors in the ambient proof. Its Newton hull is, up to translation, the signed vector hull of some \(d e_1\). To see why, its minimizing exponent is unique in each open vertex cone. Since only first-edge changes remain possible, all chambers with fixed signed top coordinate have the same minimizer. Across any adjacent distinct top coordinates the difference is along the edge root. By adding around triangles of three distinct signed indices all these edge lengths agree, since the corresponding octahedron has connected triangular faces. This proves the hull claim, with \(d\) integral by edge primitivity.

The edge restriction after monomial normalization has degree \(d\) and nonzero endpoints. Since minus one is the sole possible extra root and is simple, a nontrivial hull would require \(d=1\). But the aggregate is then, up to monomial, a sum of the six vector monomials \(t_i^{\pm1}\), each with nonzero coefficient, and possibly a constant. Dividing by \(t_1\), the terms from \(t_3^{\pm1}\) are \(xy,xz\). Both have nonzero coefficients, and the remaining linear transverse contribution can only be proportional to \(w\). Thus the graph necessarily has nonzero coefficients of \(y,z\), a contradiction.

This proves the first-edge lemma, including the uniqueness of the removed binomial as an edge factor. The comparison concerns actual Laurent factors regular up to monomial in the stated chart. We do not need unique factorization of its graded transverse ring.

The [independent Sage check](tools/audit_bc3_singular_vertices.py) constructs the full weight multiplicities and recomputes fourteen edge jets from their Hessian determinants. This test detected why the exceptional graph needs the separate argument. The coefficient of \(w(y+z)\) in the cubic's \(g\)-term uses \(E-1\), since the pure squared terms acquire a denominator contribution absent from that mixed term.
