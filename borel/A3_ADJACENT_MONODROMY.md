# Two adjacent positive labels in A3

## Theorem

For \(SL_4\) and any irreducible highest weight \((a,b,0)\) or its dual \((0,b,a)\), \(a,b\ge1\), the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) has effective ordered monodromy \(S_m\), with \(m\) given by the [closed A3 formula](A3_REGULAR_DEGREES.md). Its torus logarithmic Jacobian is reduced irreducible even on the simply connected torus. There is one interior branch surface, with one ordinary effective fold at a general value. Degree and all lift totals on the simply connected group are given by the same A3 formula. Concretely the group over all three bases is the inverse image of the indicated translation total under the sum map on \(C^m\rtimes S_m\), with \(C\) the central translation kernel. No pairing occurs on the effective torus. The proof is a project deduction using the [torus character formula](https://arxiv.org/abs/1701.01538).

The polytope still has simple vertices but **two edge directions are exchanged by the stabilizer of a vertex**. We give details of the changes needed in the strictly dominant proof. Put
\[
       P=a+1,\quad Q=b+1,\quad
       A=(3a+2b)/4,\qquad U=(a+2b)/4.
\]
Use the three root directions
\[
       \alpha=e_1-e_2,\quad \beta=e_2-e_3,\quad \gamma=e_2-e_4.
\]
These form a basis of the root lattice, and the highest weight has coefficients \(A,U,U\) in it. The primitive inward steps at the highest vertex are their negatives. Indeed permuting a quadruple with last two equal gives the indicated swaps, or take the union of the two dominant chambers stabilizing the vertex and dualize the cone. All support deficits have nonnegative integral coordinates, and each first step has coefficient one. We call the negative-root variables the edge coordinates.

## From determinant to monodromy

Write \(F=D\Phi,\ J=\det D^2\Phi\). The [A3 vertex and competing-face proof](A3_REGULAR_MONODROMY.md) applies using this basis. To check this, \(A+2U>1\), and the possible weight directions are not parallel to a root (the repeated smallest entry is strictly negative). The first three vertex terms give precisely the implicit polar equations and the simple nonconical fold in that proof. Every vertex has the same positive coefficients in some transported basis, so the competing height bound still forces either another vertex of equal or opposite direction or a singular proper face. The higher stabilizer makes no difference to uniqueness in a given vertex chart. Opposite vertices cannot occur, since the orbit has no weight with repeated largest entry. The two facet types are leading triples at one end of the four-letter alternant or the other. A split into two pairs gives only an edge. The A2 singularity list, including the triple analysis using the four signed minors, needs only that the shifted gaps be positive and the desired weight direction real and not parallel to a root. These conditions hold, even though one shifted gap is one. Thus the indicated general fold is alone on its branch. Divisorial escape lies on facet walls by the [polar theorem](ISOLATED_FACET_POLAR_FORMULA.md), hence is conical and misses a general value of this branch.

It remains to prove irreducibility of the critical determinant, done below. This supplies the monodromy by the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md), including all shifts of trivial total upstairs. The degree is at least \([M:Q_{\rm root}]\,(A+2U)>2\) by the same local vertex pencil, where \(M\) is the effective lattice. The [A3 return proof](A3_REGULAR_MONODROMY.md) applies because a reflection wall is still not among the possible escape walls. Duality inverts the torus and negates the target.

## Two local tools

Normalize \(f=\Phi/t^\lambda,\ j=J/t^{3\lambda}\). As in the [regular A3 determinant proof](A3_REGULAR_DETERMINANT.md), exactly one factor of \(j\) passes through the origin of a vertex chart. Its initial is the irreducible sum of the three squarefree quadratic products with complementary squared weight coefficients. Each monomial uses at least two variables, by independent weight columns. This factor is shared across all vertices. On an open edge the two normal parameters transport to monomials in the edge variable times the corresponding new parameters, up to permutation, since the two primitive facet normals of a common edge are the same at both ends. Thus the normalized distinguished factor at one end vanishes along the edge and is distinguished at the other. All other factors have nonzero vertex constant terms and any nonunit among them must have an edge root. Indeed the coordinatewise minimum of its support in each vertex basis must change along some edge. Both endpoint minima survive in the edge restriction. After exclusion of extra factors the winding vectors \((1,1,1)\) and permutations of \((2,2,1)\) give irreducibility on all torus covers exactly as in the regular proof.

Use \(x\) for the edge variable, \(y,z\) for the other two, with weight coefficients \(a_x,a_y,a_z\). If
\[
              f=S(x)(1+yL_y+zL_z)+O((y,z)^2),
\]
where \(L_y,L_z\) may be rational functions, the first edge term of \(j\) is
\[
             W S(a_z^2 yL_y+a_y^2 zL_z),
        \qquad W=S^2 D_x^2\log S,\quad D_x=x\partial_x .
\]
At a nonzero root of \(W\), simple and off the unit circle for an edge string \(S\), assume \(S,L_y,L_z\) are units and
\[
 \Delta=D_x\log S-a_x+
                 a_y D_x\log L_y+a_z D_x\log L_z\ne0 .
\]
Then the initial form there is irreducible by the [edge Hessian test](RHO_MULTIPLE_MONODROMY.md), formula (5). It is primitive linear in a local edge parameter, after an angular linear shift, since its extra term is a nonzero multiple of \(yz\). This rules out another factor through that point.

At a simple zero \(\xi\) of \(S\) use the exact [local identities (3)](A3_REGULAR_DETERMINANT.md) with \(D_0=S'(\xi),\ w=f/D_0,\ x=\xi\exp X(w,y,z),\ X_0=X(0,y,z)\). Write \(j=B_0+wL+w^2R,\ R\in(y,z)\), and \(\mathcal D=x\partial_x f\). We recall the consequences used below. If \(X_0\) begins in degree \(m\), \(B_0\) begins, provided the result is nonzero, with that initial term acted on by \((a_z D_y-a_y D_z)^2\) and multiplied by \((\xi D_0)^3\). For its next term when \(m\ge3\), use the full contraction
\[
    \mathcal D^3(c_z,-c_y) X_0''(c_z,-c_y)^t,\qquad
    c=(a_y,a_z)+a_x\nabla X_0-\nabla\log\mathcal D
\]
at \(w=0\), with log derivatives acting only on \(X_0\) inside the Hessian. The omitted term has order at least \(2m\). Through degrees below \(m\), \(L\) is a unit times the analogous contraction with the log Hessian of \(\log\mathcal D\). If \(L\) has a linear term and a simple extra factor crosses this edge, it must give a graph \(w=\psi\) of order \(m-1\) by \(B_0=-\psi(L+\psi R)\). In particular the initial \(B_0\) must be divisible by that linear term, and \(B_0\) restricted to \(L=0\) must have order at least \(2m-1\).

## An edge in the two-element orbit

Take \(x=t_3/t_2,\ y=t_2/t_1,\ z=t_4/t_2\), so \((a_x,a_y,a_z)=(U,A,U)\). The first layers can be seen by interlacing the GL4 diagram \((a+b,b,0,0)\) on the last three letters. With \(h_i\) the complete symmetric polynomial,
\[
 f=h_b(1,x,z)(1+y h_1(1,x,z)+y^2 h_2(1,x,z))
        -[a=1]y^2 h_{b+2}(1,x,z)+O(y^3).
\]
Indeed for each \(y\)-degree at most two this follows by the one-row Pieri rule, removing the unavailable top row when \(a=1\). Thus
\[
     S=S_b=1+\cdots+x^b,\qquad L_y=1+x,\qquad L_z=S_{b-1}/S_b .
\]
The first edge coefficients have no common nonzero root besides the roots of \(W\) and possibly minus one with even \(b\).

Here is the check of \(\Delta\) at \(W=0\). Put \(h=D_x\log S-b/2,\ t=(x+1)/(x-1),\ B=b(b+2)/4\). At the root,
\[
           h(h+t)=B,\qquad D_x\log L_z+1/2=-h/(b+2).
\]
For the first equation use the string Riccati identity in the linked edge proof. For the second differentiate
\((b+1)L_z=b+(1/x-1)D_x\log S\)
using \(D_x^2\log S=0\), then use the first equation. Both \(h,t\) are nonzero. Since \(3U=b+A\), this gives
\[
                 \Delta=h(1-U/(b+2))+A/(2t).
\]
The real parts of \(h,t,1/t\) have the same strict sign off the unit circle, by the unit-root formula for the centered string. If \(U\le b+2\) this suffices. Otherwise vanishing would give \(ht=A(b+2)/(2(U-b-2))>(b+2)/2\), using \(A>U\). Then \(h^2=B-ht\) is real, so \(h,t,x\) are real. The variance of the positive string excludes \(x>0\) at \(W=0\). But at negative \(x\), \(|t|<1\) and \(h^2<B\), contradicting the lower bound.

At minus one with \(b=2d\) even, \(S=1\) there. Near this point the log of \(f/S\) has quadratic initial
\[
       (x+1)(y+d z)+K y^2+z^2+yz,\qquad K=[a>1].
\]
The central log Hessian pivot is \(d(d+1)\), and its off-diagonal entries start with \(-y,-d z\). Eliminate the pivot, hence subtract the outer square of these entries divided by \(d(d+1)\) from the other block. The homogeneous quadratic part of \(j\) up to scalar is the contraction of the resulting block against \((U,-A)\). Indeed the rank-one log gradient correction contributes the corresponding adjugate term as in the edge proof. This quadratic is primitive linear in \(x+1\). Its linear coefficient is \(U^2 y+d A^2 z\), and nonvanishing of its remainder there reduces, with \(T=A/U>1\), to
\[
            4K T^2 d+4/d-(T+1)^2/(d+1)-(T-1)^2\ne0 .
\]
For \(K=1\) this is positive, for example \((T+1)^2/2+(T-1)^2<4T^2\). Otherwise \(T=1+2/(4d+1)\), and positivity follows from
\((4d+1)^2(d+1)-d(4d+2)^2-d(d+1)>0\).
Thus no extra factor occurs on these edges.

## The single edge

Now \(x=t_2/t_1,\ y=t_3/t_2,\ z=t_4/t_2\), so \((a_x,a_y,a_z)=(A,U,U)\). Put \(h_i=h_i(y,z)\) below. The four-letter alternant of exponents \((P+Q+1,Q+1,1,0)\), divided by the Vandermonde and normalized at the vertex, gives
\[
 f=\frac{1-x^P-(1-x^{P+Q})h_Q
           +(1-x^{P+Q+1})yz h_{Q-1}+O_{P+Q}}
          {(1-x)(1-y)(1-xy)(1-z)(1-xz)} .
\]
Here the subscript counts total degree in \(y,z\). Expand by the pair of exponents assigned to the last two positions. The displayed pairs are \((1,0),(Q+1,0),(Q+1,1)\), and the remaining pairs have higher degree as indicated. Thus \(S=S_a,\ L_y=L_z=1+x\). At a root of \(W\), \(\Delta\ne0\) by the same real-part sign test as for an ordinary edge, since \(2A-2U=a\). The only possible extra roots are nonidentity \(P\)-th roots and minus one.

### Away from minus one

Let \(\xi^P=1,\ \xi\ne1,-1\). Here \(P\ge3\). By the alternant and implicit inversion the beginning of \(X_0\), up to common scalar, is
\[
 \begin{cases}
 h_Q-d yz h_{Q-1}+O_{Q+2},\quad
 d=(1-\xi^{Q+1})/(1-\xi^Q),&\xi^Q\ne1,\\
 yz h_{Q-1}+O_{Q+3},&\xi^Q=1 .
 \end{cases}
\]
Write \(m\) for its initial degree. The initial \(B_0\) is proportional to the same leading homogeneous term with \((D_y-D_z)^2\) applied. For even \(m\) this is nonzero at \(z=-y\), by
\(\sum_{j=0}^{k}(-1)^j(k-2j)^2=k(k+2)\) for even \(k\), with \(k=m\) or \(m-2\). In the second case \(Q\ge3\), so \(k>0\). This contradicts the linear test since \(L\) starts with a nonzero multiple of \(y+z\).

Take odd \(m\ge3\). Write \(C=1+\xi,\ V=(1+\xi^2)/2\). At \(w=0\), \(\log\mathcal D\) starts up to constant with \(C(y+z)+V(y^2+z^2)\), by the displayed alternant (\(Q\ge3\)). The formula for \(L\) gives on \(L=0\)
\[
              z=-y+H y^2+\cdots,\qquad H=-8V/C-4C/U.
\]
In the contraction for \(B_0\) one therefore uses
\(c_z=U+Cy+\cdots,\ c_y=U-Cy+\cdots\).
For \(k=m\) or \(m-2\) as above put \(K=k^2+2k-2\). Up to nonzero scale the coefficient of degree \(m+1\) on this graph is
\[
       HK/2+2Cm/U+
             \begin{cases}d(m-1)&k=m,\\0&k=m-2.\end{cases}
\]
Indeed on \(h_k\) the first and third alternating moments of \(k-2j\) are \(k+1,(k+1)K\), respectively, by summing in pairs. The graph displacement contributes half the third moment, and the varying vector contributes \(2Cm/U\) times the first, since total degree includes any \(yz\). The remaining term comes from the even moment on the next homogeneous polynomial. Variation of the common unit does not affect the first surviving coefficient.

Let \(R=(1+\xi^2)/(1+\xi)^2=\operatorname{Re}\xi/(1+\operatorname{Re}\xi)\).
If \(k=m-2\), then \(m\ge5,\ K>m,\ U>1\). Vanishing would require \(R=(m-K)/(UK)\), a rational number strictly between minus one and zero. This is impossible since twice the real part of a root of unity is an algebraic integer.

If \(k=m\), vanishing would require
\[
            d/C=2(KR+(K-m)/U)/(m-1).
\]
By conjugacy take \(\xi=\exp(2\pi i/N)\). The left side is between zero and one by the sine ratio, using \(N\nmid m\). For \(N\ge5,\ R>1/5\), making the right side greater than one. At \(N=3,\ R=-1\) and \(U>1\), making it negative. At \(N=4\) one has \(R=0\) and the left side is zero or one according to \(m\bmod4\). Only one could work. It would force \(U=2(m+2)\), hence \(P=6m+19\), contradicting \(4\mid P\). Thus the graph order is \(m+1<2m-1\), impossible.

### Minus one

If \(P\) is odd the central string is a unit. The log of \(f/S\) has quadratic initial
\[
  (x+1)(y+z)+K(y^2+z^2)-[Q=2]yz,\qquad K=[Q>2].
\]
Eliminating the central pivot \((P^2-1)/4\) as before, and contracting against \((U,-U)\), gives a primitive linear polynomial in \(x+1\). Its leading coefficient is proportional to \(y+z\). On \(z=-y\) the constant coefficient is proportional to \((8K-16/(P^2-1))y^2\ne0\). This excludes an extra factor.

If \(P\) is even, use \(D_0=P/2\) and the graph coordinates again. At \(w=0\), \(X_0\) has odd initial degree \(m=Q\) for odd \(Q\) and \(m=Q+1\) otherwise. Its initial is \(-h_Q/D_0\) or \(yz h_{Q-1}/D_0\) respectively. The coefficients of \(y^2,z^2\) in \(\log\mathcal D\) are
\(B=1-[Q=2]\,(1+2/P)\ne0\), by differentiating the alternant. There are no linear terms. A mixed \(yz\) term is killed by the contraction. Using the local identities and the first edge term, the initial cubic of \(j\), up to scalar, is
\[
 w^2(y+z)+4B w(y^2+z^2)+
 \begin{cases}
   yz(y+z)/D_0 & Q=2,\\
   -(9(y^3+z^3)+yz(y+z))/D_0 & Q=3,\\
   0 & Q>3.
 \end{cases}
\]
Any extra edge root has multiplicity at most two, and its local initial form must contain the pure \(w\)-power of that multiplicity, by the degree-three and linear edge terms as in the regular proof. A quadratic is excluded since \(y+z\) does not divide \(y^2+z^2\). A linear root must be \(w=t(y+z)\), by setting \(z=-y\). At \(Q=2\) the coefficient equations would give \(t^2+4Bt=0,\ 2t^2+1/D_0=0\), impossible. At \(Q=3\) they give \(t^2+4t-9/D_0=0,\ 2t^2+8/D_0=0\), also impossible.

For larger \(Q\) the only possible linear initial factor is \(w\). Hence the graph would have order at least two. The quadratic initial of \(L\) must divide the first part of \(B_0=-\psi(L+\psi R)\). This fails at \(z=i y\). Indeed for positive odd \(k\)
\[
       \sum_{j=0}^k (k-2j)^2 i^j
       =\begin{cases}
          (1+i)(k^2+2k-2)& k\equiv1\bmod4,\\
          (1-i)2(k+1)& k\equiv3\bmod4
         \end{cases}
\]
by grouping in fours. Apply this to \(k=Q\) or \(Q-1\) as appropriate. This excludes the last possible extra factor and completes the proof.
