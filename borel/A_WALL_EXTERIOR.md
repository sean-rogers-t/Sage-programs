# A quartic Schur block with one exterior letter

This is a project deduction, using the classical Weyl alternant,
the [rectangular tangent calculation](A_STRICT_PARITY_FOUR.md),
and, only for a two-label marking in the last equality case,
the [logarithmic differential bound](A_STRICT_ROUTE_LOG.md).
It gives a separate proof for one omitted slot, without any
hypothesis on the joint angular and radial velocity orders.

**Theorem.** Use the real moving family of
[the rank argument](A_WALL_RANK_TWO.md), \(n\ge5\), with either
a strict mark or a simple vertex whose positive labels occupy an
interval of length at least two. Let the competing irreducible
have at most three odd Dynkin labels. At higher monomial
height \(H>A\), a face of multiplicity four whose vanishing
block has length \(n-1\) is impossible.

Indeed the [multiplicity bounds](A_WALL_RANK_TWO.md), §§6–7,
force one vanishing block with three odd labels at two distinct
real values. After common scaling these are \(1,t\), \(t<0\),
since a Schur polynomial does not vanish on positive letters.
The [rectangular theorem](A_STRICT_PARITY_FOUR.md), §§1–2,
then gives the \(2\times2\) rectangle with cluster lengths
\(P,Q\ge2\). We prove the assertion directly from these
hypotheses. A block of length \(n-1\) means a whole tied
growth block, so there is precisely one slot of different
growth. No conclusion for several exterior letters uses this
argument alone.

## 1. The first exterior minor has a simple zero

Write \(\ell=P+Q=n-1\). By dualizing at the inverse letters
and negating the character if necessary, arrange that the
exterior letter has smaller growth. This preserves the target
gradient and the Hessian kernel. In ascending order let the
full shifted Weyl exponents be
\[
                   M_0<M_1<\cdots<M_\ell.
\]
The exposed block uses \(M_1,\ldots,M_\ell\). Exactly three
of its consecutive gaps are even. The gap \(M_1-M_0\) is odd.

Let \(f_0\) be the alternant quotient on the block and \(f_j\)
the same quotient after replacing \(M_j\) by \(M_0\), for
\(1\le j\le\ell\). All are evaluated at the two clusters.
The original confluent matrix has corank two by the flag
in the rectangular theorem. Its two relations come from
(4) there and its multiple by the node variable. Changing a row leaves a
singular matrix, so every \(f_j\) still vanishes.

We claim \(f_1\) has a nonzero differential. In the notation
of the rectangular proof there are real polynomials
\[
 t^{M_i}G(M_i)=R(M_i)\quad (1\le i\le\ell),\qquad
           \deg G=Q-2,\qquad\deg R=P-2 .
\]
Delete the \(u\) nodes where both sides vanish and divide
both polynomials by the product of the corresponding linear
factors. Denote the results by \(\widetilde G,\widetilde R\).
The original number of parity changes is \(\ell-4\).
Deletion loses at most \(2u\), and the degree of the reduced
product is exactly \(\ell-4-2u\). Its sign at every remaining
node is the parity sign there. Thus every inequality is an
equality. In particular the deleted nodes are isolated
interior nodes and each has parity opposite to both neighbors.
Indeed one may delete them in any order and each deletion
must lose two changes. Two adjacent deletions cannot then
occur. The reduced product has precisely one simple root
in every remaining parity-change interval and no others.
Consequently the reduced pair is coprime and
\[
                t^a\widetilde G(a)\ne\widetilde R(a)
\]
at every deleted node and also at \(M_0\), by the signs on
the corresponding interval or outside the endpoints.

A dependence with adjacent cluster sizes \(P+1,Q-1\) or
\(P-1,Q+1\) on the changed list \(M_0,M_2,\ldots,M_\ell\)
would give \(t^a B(a)=A(a)\) there, with respective degree
bounds \((P,Q-2)\) or \((P-2,Q)\) on \(A,B\). The polynomial
\(A\widetilde G-B\widetilde R\) has degree at most
\(\ell-2-u\) and at least \(\ell-1-u\) roots from the
unchanged, undeleted nodes. Hence
\(A=C\widetilde R,\ B=C\widetilde G\) with \(\deg C\le u\).
But \(C\) must vanish at the \(u\) deleted nodes and \(M_0\).
This proves nonsingularity for both adjacent cluster sizes.
The two adjacent Hankel determinants therefore do not vanish
by (3) of the rectangular proof. Its multiplicity formula
gives order one for \(f_1\).

On active log increments write \(z\) for the difference of
the two cluster means, and \(x,y\) for the centered increments
within the clusters. By symmetry and homogeneity each of
the differentials \(df_j\) at these clusters is a multiple
of \(dz\), and the one for \(f_1\) is nonzero.

## 2. Two geometric facts about the quartic

Use the active quotient by common translation, of dimension
\(m=\ell-1\). Put
\[
 a=\frac1{P(P^2-1)},\quad b_0=\frac1{Q(Q^2-1)},\quad h=PQ-1,
 \qquad u=x\cdot x,\quad w=y\cdot y,\quad U=au,\quad W=b_0w .
\]
The dot products are bilinear, including on complexification.
The initial form of \(f_0\), up to scalar, is (5) in
[the rectangular proof](A_STRICT_PARITY_FOUR.md).
\[
 F=z^4-6z^2(U+W)-4z\big(a\textstyle\sum x_i^3-b_0\sum y_j^3\big)
               +3au^2/P+3b_0 w^2/Q-6hUW .
\]

**Facts.** At every nonzero real argument the Hessian of \(F\)
has rank at least two. For \(P+Q\ge6\) each affine fiber of
the complex gradient of \(F\) has dimension at most \(m-3\).
For \(P=Q=2\), the Hessian at a nonzero real argument cannot
kill a vector avoiding all the root walls.

Size five does not arise. Otherwise, after interchanging
clusters, \(Q=2,P=3\) and \(t^{M_i}\) agrees with a genuine
linear polynomial on five nodes. At least three have the same
parity, contrary to strict convexity of an exponential or
constancy when \(t=-1\). See also the rectangular proof, §2.

For \(P=Q=2\) the quartic is the product of the four root
differences between clusters. These span three variables and
any three are independent. Where all factors are nonzero the
logarithmic Hessian of \(|F|\) is negative definite, so the
ordinary Hessian divided by \(F\) has rank at least two.
It is invertible since a kernel vector would kill the first
derivative by homogeneity and then lie in the logarithmic
kernel. At a single vanishing factor the Hessian is the
symmetrized product of that factor's differential and the
gradient of the remaining product, independent by Euler's
identity. At two vanishing factors use their independent
differentials. In both cases a kernel vector lies on a root
wall. Three vanishing factors force the origin.

### Gradient fibers

Write \(x^{[2]}\) for the centered coordinatewise square.
The two centered gradients divided by \(12a,12b_0\) are
\[
 (-z^2+u/P-hW)x-zx^{[2]},\qquad
 (-z^2+w/Q-hU)y+zy^{[2]} .                                  \tag{1}
\]
On the singular cone at \(z=0\), both norms \(u,w\) vanish
when \(P\ne Q\), by
\[
 \Delta=\frac{h^2}{(P^2-1)(Q^2-1)}
        =1+\frac{(P-Q)^2}{(P^2-1)(Q^2-1)} .
\]
This gives codimension at least three including \(z=0\).
For \(P=Q\ge3\), we have \(u=w\), and the \(z\)-derivative
gives \(\sum x_i^3=\sum y_i^3\). The latter equation is
nontrivial on the irreducible quadric \(u=w\) of rank
\(2P-2\ge4\), as seen by \(y=-x\).
When \(z\ne0\), (1) restricts each cluster to at most two
distinct values. For each of finitely many patterns this
leaves at most three variables including \(z\). The
\(z\)-derivative cuts the dimension to at most two by
its nonzero \(z^3\) coefficient. This proves the bound
\(m-3\) for the singular cone if \(m\ge5\). It holds for
every gradient fiber by projective closure. A positive
dimensional component of dimension \(d\) gives a set of
dimension \(d-1\) at infinity contained in the projectivized
singular cone, by homogeneity of the gradient.

### Rank of the real Hessian

Use \(M=D^2F/12\), in coordinates \(z,x,y\) with the last
two spaces centered. Its blocks are
\[
\begin{aligned}
 M_{zz}&=z^2-U-W,\quad
 M_{xz}=-a(2zx+x^{[2]}),\quad
 M_{yz}=-b_0(2zy-y^{[2]}),\\
 M_{xy}&=-2h a b_0 xy^t,\\
 M_{xx}/a&=(-z^2+u/P-hW)I+2xx^t/P-2z\,\operatorname{diag}(x),\\
 M_{yy}/b_0&=(-z^2+w/Q-hU)I+2yy^t/Q+2z\,\operatorname{diag}(y).
\end{aligned}                                               \tag{2}
\]
Diagonal matrices here denote restrictions as bilinear forms.

If \(x=0\) at a nonzero real point, its centered block is
negative definite and all its mixed entries vanish. Rank
one would imply \(M\) kills the argument, so \(dF=0\).
The weighted trace identity at a critical point forbids
nonzero real rank one. Indeed the lowest homogeneous part of
the alternant equation in [the rank argument](A_WALL_RANK_TWO.md),
§4, is
\[
      \Delta_{\rm Eucl}F+
           2\sum_{\alpha}\partial_\alpha F/\alpha=0,
\]
where the sum is over positive roots within each cluster.
The Laplacian uses the original slot metric, so the
coefficient of the second derivative in \(z\) is
\(1/P+1/Q\).
At a critical point each summand with nonzero denominator
vanishes. On a root wall \(2\partial_\alpha F/\alpha\)
evaluates to \(D^2F[\alpha,\alpha]\) by symmetry.
The trace and these evaluations cannot cancel for a
nonzero real semidefinite Hessian. The same argument
works if \(y=0\).

Now \(x,y\ne0\), so \(M_{xy}\ne0\). Suppose \(M\) has
rank one. Its image on the centered spaces has directions
\(x,y\) respectively. If \(z=0\), take a cluster of size
at least three, say \(P\). Vanishing on the perpendicular
to \(x\) forces \(u/P-hW=0\). Then \(M_{xx}\) has a
positive direction, whereas \(M_{zz}<0\), impossible.

Scale to \(z=1\). Since \(M_{xz},M_{yz}\) are parallel to
\(x,y\), each centered square is parallel to its own
vector. Thus each of \(x,y\) has exactly two values. For
\(P\ge3\), any repeated value \(p\) forces
\[
                    -1+u/P-hW-2p=0                          \tag{3}
\]
by evaluating on the contrast of two equal entries.
Hence there is one repeated value \(p\) and a singleton
\(-(P-1)p\). For \(Q\ge3\) the corresponding values are
\(q,-(Q-1)q\) with
\[
                    -1+w/Q-hU+2q=0 .
\]

Suppose first that both sizes are at least three. Write
\(X=1+1/p,\ Y=1-1/q\). Then \(U=p^2/(P+1)\) and
\(W=q^2/(Q+1)\). The diagonal centered blocks in (2)
are \((2aX/P)xx^t,\ (2b_0Y/Q)yy^t\) by (3). Rank one and
the mixed block imply \(XY=\Delta\). Also (3) and its
counterpart give
\[
       (P-X^2)(Q-Y^2)
           =h^2/((P+1)(Q+1))=\Delta(P-1)(Q-1).
\]
By Euler's identity \(dF\) and the \(z\)-column of \(M\)
must be collinear. Their centered blocks, after removing
common factors, are
\[
 (aPp x,-b_0Qq y),\qquad
 (-a(2-(P-2)p)x,-b_0(2+(Q-2)q)y).
\]
Thus \(Qq(2-(P-2)p)+Pp(2+(Q-2)q)=0\), or \(QX=PY\).
Substituting \(X^2=P\Delta/Q,\ Y^2=Q\Delta/P\) now gives
\[
             (1-\Delta)(PQ-\Delta)=0 .
\]
Indeed \(\Delta<PQ\) since \(P^2-1>P,\ Q^2-1>Q\).
Therefore \(P=Q,\ X=Y=\pm1\). The value \(+1\) is
impossible and \(-1\) gives \(p=-1/2,\ q=1/2\).
Then \(M_{zz}=1-U-W>0\), whereas the centered diagonal
blocks are negative semidefinite and nonzero. This also
contradicts rank one.

Lastly let \(P=2,\ Q\ge3\), interchanging the clusters
and reversing \(z\) if needed. Put \(R=2+(Q-2)q\).
Here \(x^{[2]}=0,\ M_{xz}=-2ax,\ M_{yz}=-b_0Ry\).
The \(y\)-block is \(2b_0(1-1/q)yy^t/Q\). Rank one
using these blocks and \(M_{xy}\) gives
\[
    1-1/q=-hR/(2(Q^2-1)),\qquad 1-U-W=-R/h .
\]
Since \(hU=(Q-1)q^2+2q-1,\ W=q^2/(Q+1)\), we get two
quadratics in \(q\):
\[
 \begin{aligned}
   2(Q^2-1)(q-1)+hqR&=0,\\
   (h+3)(Q+1)+(Q-4)(Q+1)q-\big(Q^2-1+h\big)q^2&=0 .
 \end{aligned}
\]
Their Sylvester determinant with \(h=2Q-1\) is
\(-2Q^3(Q+1)^3(2Q-1)(5Q-1)\), nonzero. This finishes
the rank proof.

## 3. Expansion and angular velocities

Use
\[
 r=n-1=m+1,\qquad \delta=H-A>0,\qquad L=1+\delta,
 \qquad g(X)=\epsilon^H\Phi(s\exp X).
\]
Thus at the moving center \(\nabla g=\epsilon^\delta
(\lambda+\epsilon Y+\cdots)\) and \(Jv_\epsilon=0\)
where \(J=D^2g,\ T=D^3g,\ v_\epsilon=v+O(\epsilon)\).
The general \(v\in K=\lambda^\perp\) avoids every root
wall and satisfies \(v\cdot Y\ne0\) by the marked
reciprocal formula. Angular differentials have
\(v\cdot dY=0\), with \(dv\cdot dY\) definite.

Choose a common scalar of the active letters so they are
the two initial clusters times exponentials of a centered
displacement \(d\). The ratio \(\tau\) of the exterior
letter to this scalar has order \(\gamma>0\). Use a power
cover for the scalar if necessary. All calculations with
real signs can be made by first normalizing one active
letter, then centering the log increments of the units.
The two-cluster ratio \(t\) is constant, since it is
a root of a fixed nonzero univariate specialization.
Write \(\xi=\nu d>0\) and
\(D=\operatorname{res}\epsilon^{-\xi}d\ne0\).
Finiteness follows from generic regularity of the marked
target. Identically equal active letters in a cluster
would force equality of its target entries by symmetry.
Put
\[
                          b=(M_1-M_0)\gamma .
\]

Expanding the full Weyl numerator in the exterior letter
gives the following expression at the center and in its
logarithmic neighborhood:
\[
       \text{unit}\ \cdot\
       \left(f_0(d)+\sum_{j=1}^{\ell}
                       \pm\tau^{M_j-M_0} f_j(d)\right).       \tag{4}
\]
The unit includes the common scalar power, leading
monomial after height normalization and the inverses
of the exterior denominator differences. It and its
spatial derivatives are integral. The interior
Vandermonde is already removed in \(f_j\). The spatial
coordinates on the sum-zero space are the active
quotient and the exterior log ratio. Let \(e\) be the
vector fixing the active ratios and increasing
\(\log\tau\) at speed one.

By §1, the exterior sum in (4), including the unit, has
gradient at \(d=0\) in the line of \(dz\), of exact
order \(b\). Its gradient changes by \(O(\epsilon^{b+\xi})\)
on inserting \(d\). All its spatial derivatives have order
at least \(b\). The \(f_0\) term has gradient of order
at least \(3\xi\), Hessian of order at least \(2\xi\)
and third derivatives of order at least \(\xi\). Its
gradient at order \(3\xi\) and Hessian at order \(2\xi\)
are a common nonzero scalar times \(dF(D),D^2F(D)\),
respectively, extended to kill \(e\). In particular
\[
              \nu T\ge\min(\xi,b).
\]
When \(b\le2\xi\), we have \(\delta=b\) and
\(\lambda\parallel dz\). Moreover
\[
           \nu J=b,\qquad
      M_0'=\operatorname{res}\epsilon^{-b}J,\qquad
                     M_0'e=-(A/\gamma)\lambda .               \tag{5}
\]
Indeed the leading exterior term at fixed clusters has
\(\tau\)-power \(-H/\gamma+M_1-M_0=-A/\gamma\),
since only one ratio carries the height. Equivalently,
apply the radial target derivative to the center.
It follows that \(M_0'\) has rank at least two since
\(e\cdot\lambda=0\).
Whenever \(b>2\xi\), we instead have
\[
       \nu J=2\xi,\qquad
       M_0'=\operatorname{res}\epsilon^{-2\xi}J
                        =\text{nonzero scalar}\cdot D^2F(D) .  \tag{6}
\]
This too has rank at least two by §2.

Take the angular frame of
[the rank proof](A_WALL_RANK_TWO.md), §1.
\[
 D_i\log s=\epsilon^{C_i}u_i,\qquad
 Ju_i=\epsilon^{L-C_i}(Y_i+o(1)),\qquad
 Y_i=\bar D_iY,\qquad C=\max_i C_i .
\]
There are \(r-2\) independent residues \(\bar u_i\).
The active projection of each angular velocity has order
at least \(\xi\). Thus at most one \(C_i<\xi\), since
its residue would be in the line of \(e\). In particular
\(C\ge\xi\). Differentiating \(Jv_\epsilon=0\), pairing
with \(u_i\), and using strict curvature gives
\[
                       L\ge 2C+\min(\xi,b).                    \tag{7}
\]

We use one implication of the slow-span calculation in
[the equal-height proof](A_WALL_ZERO_VALUE.md), §3.
If \(\nu J<C+\min(\xi,b)\), then by (7) the leading
matrix of \(J\) kills every angular residue and \(v\).
It is constant under the residual derivatives of order
\(C\), since \(D_iJ=\epsilon^{C_i}T[u_i,-,-]\).
It must therefore have rank at most one. Indeed if
there are \(l\) fastest indices of order \(C\), the
slower span has dimension \(r-2-l\), is stable under
the fast derivatives by the integral commutator formula
there, and is orthogonal to all their \(Y_i\) by symmetry.
The \(l\) fast derivatives of \(v\) are independent
modulo that span by curvature. They are killed by the
same matrix, and \(v\) itself adds one more independent
direction by stability and \(v\cdot Y_i=0\).
This proves the rank bound without assuming that the
angular span lies in \(K\).

From (5)–(6) this is impossible. Since
\(\nu J=\min(b,2\xi)\), the only possibilities are
\[
                  b\ge2\xi,\qquad C=\xi,\qquad L\ge3\xi .      \tag{8}
\]

## 4. The strict exterior inequality

Assume \(b>2\xi\). If \(P=Q=2\), (6) and \(M_0'v=0\)
already contradict §2. For \(P+Q\ge6\), first suppose
\(L>3\xi\). Then \(M_0'\bar u_i=0\) for all indices.
The active projections of the fast residues are the
derivatives \(\bar D_i D\) at \(C_i=\xi\). These have
rank at least \(r-3=m-2\), since the full span has
dimension \(r-2\), projection loses at most one,
and any slower residue projects to zero. Thus the
fast derivatives kill the gradient \(dF(D)\) and vary
its argument in rank at least \(m-2\), impossible by
the fiber bound of §2. Explicitly, as derivations over
the field generated by \(dF(D)\), their values on the
coordinates of \(D\) give a lower bound on transcendence
degree in characteristic zero. This is bounded by the
dimension of the corresponding geometric gradient fiber.

If \(L=3\xi\), the target order \(\delta=3\xi-1\)
forces \(b=\delta\), since the face term starts at
\(3\xi\) and the exterior gradient begins exactly at
\(b\). Hence \(\lambda\parallel dz\) and \(\xi>1\)
because \(b>2\xi\). Through order \(L\), the exterior
gradient stays on that line since \(b+\xi>L\).
Modulo \(\lambda\), the coefficient \(Y\) is thus a
multiple of \(dF(D)\). By (6) and Euler's identity this
annihilates \(v\), contradicting \(v\cdot Y\ne0\).

## 5. The tie with the first exterior term

Let \(b=2\xi\). By (5), \(\lambda\parallel dz\).
This can occur only for a two-label marking since the
entries are constant on each of the two clusters and
zero on the exterior slot. All \(C_i=\xi\), for a
slower residue would be proportional to \(e\) and
killed by \(M_0'\), contrary to (5). In particular
the normalized leading units of the letters are
constant under **every** angular derivative. They
are algebraic over the angular field and thus constant
over the algebraically closed constant field.

Write the leading Hessian as
\[
                       M_0'=a_*D^2F(D)+B ,
\]
where \(a_*\ne0\) is constant and \(B\) is the constant
Hessian coefficient of the first exterior correction
at the exact clusters. It respects both cluster
permutation groups, in particular \(B_{xy}=0\).
The active projections of the \(\bar u_i\) have full
rank \(r-2=m-1\). Indeed if \(L>3\xi\) every residue
is killed by \(M_0'\) and (5) suffices. At equality
a combination in the exterior line would have image
parallel to \(\lambda\), impossible since the projected
\(Y_i\) are independent by curvature.

Suppose \(L>3\xi\). Then \(\operatorname{rank} M_0'=2\),
since it kills the \(r-2\) independent residues. The
restriction to \(K\times K\) vanishes. Indeed its kernel
in the full space lies in \(K\) by (5), and \(M_0'K\)
has dimension one and contains \(\lambda\). The residues
are in \(K\), so \(z(D)\) is constant. The mixed
\(x,y\) block in (2) gives \(x=0\) or \(y=0\) at \(D\).
If \(x=0\), the \(x,x\) block gives a fixed value of
\(W\), since \(B\) and \(z(D)\) are fixed. This leaves
at most \(Q-2\) varying coordinates, fewer than
\(m-1=P+Q-2\). The other case is symmetric.

Finally suppose \(L=3\xi\), so \(\xi=1\). Let
\(\pi\) denote orthogonal projection onto \(K\), and
identify active increments with the complement to
the exterior line. Formula (4) gives
\[
 \pi Y=\mathcal P(D),\qquad
       \mathcal P(X)=\pi\big(a_*\nabla F(X)+BX\big) .
\]
Indeed at exact clusters all exterior gradients lie on
the marked line. Their first variation at order \(b+\xi\)
comes only from the first changed minor. The exterior
column of \(B\) projects to zero by (5). The source and
target of \(\mathcal P\) have dimension \(m\), and at
\(D\) the Jacobian has the nonzero left null vector
\(v\), by \(M_0'v=0\).

Here the moving \(D\) has rank \(m-1\) over the constants,
and so does its output, which dominates the marked
reciprocal hypersurface. If \(\mathcal P\) lacked full
generic rank, its image closure would be this hypersurface,
giving a dominant rational parametrization on restriction
to a general affine \((m-1)\)-plane of full differential
rank. This is excluded by the regular top form of
[the primary comparison](A_STRICT_ALTERNATE.md), (2).
Otherwise the moving \(D\) fills an irreducible
hypersurface in the critical determinant. The
[logarithmic bound](A_STRICT_ROUTE_LOG.md), full angular
rank, gives \(\deg\mathcal P\ge m+1\), impossible for
a cubic since \(m\ge3\). Its hypotheses hold with the
actual simple-vertex lowering basis. There is one
relation with all coefficients nonzero on \(K\).
The corresponding positive heights give the marked
reciprocal sheet, and the normalized normal \(v/(v\cdot Y)\)
is the left null vector in that test.

For a direct check of the last obstruction write the
lowering letters as \(\alpha_i\) and the positive heights
as \(a_i\). Consider on \(\mathbb P(K)\) the vector form
\[
    \frac{v}{\prod_i\alpha_i(v)}
          \iota_v\big(dv_1\wedge\cdots\wedge dv_m\big),
\]
with linear coordinates on \(K\) and contraction by the Euler
field. Its degree under scaling is zero, since there are
\(m+1\) letters. Pull this form back to the critical
hypersurface \(S\) via the projective normal recovered
rationally from a general target. The form stays nonzero
since the moving normals are general. Its poles over
infinity are at most logarithmic by simple normal crossings
of the marked hyperplanes. For an affine divisorial place
take \(v\cdot Y=1\). The polynomial output determines all
differences of the reciprocals \(1/\alpha_i(v)\) by the
marked formula \(\pi Y=\pi\sum_i a_i\alpha_i/(A\alpha_i(v))\).
Their weighted product is a nonzero constant by clearing
powers. Thus no reciprocal can have a pole or a zero.
All components of the pulled-back form are regular there.

Write \(s(X)=0\) for the equation of \(S\) of degree \(h'\).
In general affine coordinates \((X',t')\), the scalar
projection lemma in the logarithmic proof, (1) with pole
parameter zero, writes the form as
\(U\,dX'/s_{t'}\), with \(U\ne0\) a polynomial vector of
degree at most \(h'-m\). Its values are normal vectors.
Hence \((D\mathcal P)^t U\) vanishes on \(S\), but has
degree at most \(h'-m+2<h'\). This contradicts generic
invertibility of the Jacobian, as claimed.

This proves the theorem. The first exterior minor and the
single exterior line are both substantive assumptions.
With several growth blocks, first corrections can involve
different exponent exchanges and the active projection
can lose more angular directions. Neither extension is
claimed here.

## Reproducible checks

Run `python tools/check_a_wall_exterior.py` from this directory.
The checker expands the scalar rank eliminations, computes
the Sylvester determinant symbolically, and differentiates
the quartic in raw slots to compare every centered Hessian
entry in four sizes. It checks 162 changed confluent minors
on actual exponent lists including common interpolation
nodes. Independently, interlacing weights of the full
Schur character of shape \((3,2,1)\) in \(5,7,9,11\)
letters check the initial fourth-order term, the vanishing
of all exact-cluster values, the common gradient line and
the mixed exterior column. The distinct weight counts are
\(125,707,2562,7227\). These exact characteristic-zero controls test the identities.
The proof in arbitrary size is the preceding argument.
