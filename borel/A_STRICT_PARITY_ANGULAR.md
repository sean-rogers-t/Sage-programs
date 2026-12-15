# The cubic above twice the pin order

This is a project deduction for the remaining real rank-one
case in the [two-cluster comparison](A_STRICT_PARITY_FOUR.md).
We use the angular velocities and actual conormal, with no
parity assumption on Puiseux denominators. The key point is
that the leading cubic loses at least one active wall direction
while the regular marked weight does not. Its restriction to the
marked hyperplane is consequently squarefree. The angular
derivatives then force either a repeated factor or a quadratic
map onto a moving piece of the reciprocal sheet.

## 1. Hypotheses and assertion

Work in the real sum-zero space \(V\) of dimension \(r=n-1\),
\(n\ge5\). Put \(K=\ker L\) for \(L(X)=\lambda\cdot X\),
where \(\lambda\) is the regular marked weight.
Use the actual character and its spatial derivatives
\[
 g(X)=\epsilon^A\Phi(s\exp X),\quad
 G(0)=Dg(0)=\lambda+\epsilon Y+O(\epsilon^2),\quad
 J=D^2g(0),\quad R=D^3g(0).
\]
Here \(s\) is the source of a higher real competitor and
\(J v_\epsilon=0,\ v_\epsilon=v+O(\epsilon)\), with
\(v\in K\) the marked normal. Let \(\nu\) denote primary
order. Assume the following conclusions from the earlier tests.

* The order bound on every Taylor derivative is
  \(-\sigma\), where \(\sigma>0\) is the excess monomial
  height. Equality is first attained in degree four and
  \(\operatorname{res}\epsilon^\sigma D^4g(0)[X^4]/4!=\xi F(X)\)
  with \(\xi\ne0\), where \(F\) is the explicit quartic (5)
  of the [rectangular calculation](A_STRICT_PARITY_FOUR.md).
  Its two active clusters have sizes \(P,Q\ge2\).
* In the [adjusted motion](A_STRICT_CONTACT_ADJUSTED.md)
  \(c=1+\rho>1,\ j=0,\ \lambda(w)=0\).
  The \(r-2\) angular velocities at fixed \(\epsilon\) are
  normalized by integral invertible column changes,
  \[
     D_i\log s=\epsilon^{C_i}u_i,\qquad
     C=\max_i C_i<1+\rho,\qquad
     U=\langle\bar u_i\rangle\subset K .
  \]
  The \(D_i\) are derivations in the parameters, bars on
  source vectors denote residue, and the \(\bar u_i\) are
  independent. Thus \(U\) is a hyperplane of \(K\).
* The [rank-one result](A_STRICT_ANGULAR_QUADRIC.md) gives
  \[
       h=-\nu J,\quad 0<\rho\le h\le p,\quad
       J_*=\operatorname{res}\epsilon^h J,\quad
       \operatorname{rank}J_*=1 .
  \]
  Here \(p\) is the maximum pin order. From the angular
  derivatives \(J u_i=O(\epsilon^{1-C_i})\), so \(J_*\)
  kills \(U\). It also kills \(v\).

**Theorem.** In this setting one cannot have
\(k=-\nu R>2p\). No relation between \(C\) and \(p\)
is assumed. Together with the
[complementary pin obstruction](A_STRICT_ANGULAR_PINS.md)
this excludes the remaining rank-one case in their common
range of hypotheses.

## 2. The leading cubic and the active pins

Suppose \(k>2p\) and write \(R_*=\operatorname{res}\epsilon^kR\),
\(B(X)=R_*[X^3]/6\). This is a nonzero real harmonic cubic.
Indeed the gradient of the radial Weyl equation is
\[
          \Delta G=\kappa G-(Dd)G-Jd
\]
at the origin, where \(d\) is the Weyl drift. Its terms
have orders at least \(0,-2p,-h-p\), respectively.
Hence the trace of \(R_*\) is zero. A nonzero real harmonic
cubic has no repeated real linear factor. In orthogonal
coordinates a cubic with such a factor is \(x^2(ax+M(Z))\),
and its Laplacian is \(6ax+2M(Z)\). A repeated nonreal factor
would also require its conjugate, exceeding degree three.

For any root \(\alpha=e_i-e_j\) within one active cluster
put \(d_\alpha=\log(s_i/s_j)\), \(p_\alpha=\nu d_\alpha>0\).
By the even function calculation of §1 of the pin obstruction,
\[
              \sigma\le p+2p_\alpha\le3p .                   \tag{1}
\]
Explicitly \(f(t)=g(t\alpha)\) is even about
\(-d_\alpha/2\), so
\[
 f'(0)=\tfrac12d_\alpha f''(0)
       -\tfrac1{24}d_\alpha^3 f^{(4)}(0)
                +O(\epsilon^{4p_\alpha-\sigma}).
\]
The first derivative is a unit, the second has order at
least \(-h\), and the fourth has order exactly \(-\sigma\)
since \(F(\alpha)\ne0\). This proves (1).

In fact the whole direction \(\alpha\) is inactive in \(B\),
beyond mere invariance under the reflection. Translation of
the third derivative tensor to the exact wall
\(-d_\alpha\alpha/2\) costs order at least
\(p_\alpha-\sigma\ge-2p\). Thus the scaled residue \(R_*\)
is reflection invariant, which kills all entries with one or
three normal arguments and the others tangential. For
\(Z\perp\alpha\) the mixed Hessian vanishes on the wall, giving
\[
 0=J[\alpha,Z]-\tfrac12d_\alpha R[\alpha,\alpha,Z]
                         +O(\epsilon^{2p_\alpha-\sigma}).
\]
Both the first term and the error have order at least \(-p\)
by (1). Thus the middle term cannot have order
\(p_\alpha-k<-p\). We conclude that
\[
                        R_*[\alpha,-,-]=0 .                  \tag{2}
\]
Since \(L(\alpha)\ne0\), the decomposition
\(V=K\oplus\mathbb R\alpha\) simply deletes an inactive
coordinate in restricting \(B\) to \(K\). In particular
\[
             B|_K\ne0,\qquad B|_K\text{ is squarefree}.       \tag{3}
\]

There is a strict comparison
\[
                               k+C>\sigma .                   \tag{4}
\]
Indeed if \(C_i\le\sigma-k\), differentiate (2) before
reduction. The derivative \(D_i(\epsilon^kR[\alpha,-,-])\)
has strictly positive order because the derivations preserve
orders. But it equals
\(\epsilon^{k+C_i}D^4g(0)[u_i,\alpha,-,-]\). Consequently
\(\partial_{\bar u_i}\partial_\alpha F=0\). Write
\(\partial_\alpha F=\alpha(X)Q_\alpha(X)\) using reflection
symmetry. On \(\alpha^\perp\), \(Q_\alpha\) is a nonzero
multiple of the quadratic (6) of the rectangular calculation.
It is nondegenerate there on the active block modulo common
translation. Restricting the derivative first to this wall
forces \(\alpha(\bar u_i)=0\), then
\(\partial_{\bar u_i}Q_\alpha=0\) shows \(\bar u_i\)
is constant on the active block. If this held for all
columns, \(U\) of codimension two in \(V\) would lie in a
space of codimension \(P+Q-1\ge3\), impossible. This proves
(4). In particular \(C>0\), since \(k<\sigma\) by the
face multiplicity.

## 3. Angular derivatives and the normal

Put \(Y_i=\operatorname{res}D_i Y\) and
\(v_i=\operatorname{res}D_i v_\epsilon\). The matrix
\((v_i\cdot Y_j)\) is definite by the marked
[weighted variance calculation](A_STRICT_PARITY.md), since
the change of angular frame has invertible residue. We have
\[
 \begin{split}
    J u_i &=\epsilon^{1-C_i}(Y_i+o(1)),\\
    R[v_\epsilon,u_i,u_j]
       &=-\epsilon^{1-C_i-C_j}(v_i\cdot Y_j+o(1)),\\
    R[v_\epsilon,v_\epsilon,u_i]&=0 .
 \end{split}                                                 \tag{5}
\]
The last two equations follow by differentiating the actual
kernel identity \(Jv_\epsilon=0\) and pairing with \(u_j\)
and \(v_\epsilon\), respectively. In particular \(k\ge2C-1\).
A further estimate is
\[
 \nu R[u_i,u_j,u_m]\ge 1-C_i-\max(C_j,C_m)\ge1-2C .           \tag{6}
\]
To see this, differentiate the first line of (5) for \(j\)
along \(D_i\) and pair with \(u_m\). The term involving
\(D_i u_j\) has order at least \(1-C_m\) by symmetry.
The derivative of \(J\) is exactly
\(\epsilon^{C_i}R[u_i,-,-]\), which gives (6).

Let \(l\ge1\) count the indices with \(C_i=C\), let \(T\)
be the span of the other residues, and \(W=K\cap T^\perp\),
of dimension \(l+1\). We use the fixed-radial angular family
of [the angular test](A_STRICT_ANGULAR_QUADRIC.md), §1.
The following particular properties do not require \(v\in U\).

* The fastest angular flows have log displacements
  \(\epsilon^C X_\epsilon\) with \(X_\epsilon\) integral,
  and their reductions \(X\) lie in \(W\) with rank \(l\).
  The slow span \(T\) is fixed along the flows.
* Put \(\pi=\operatorname{pr}_K\). The first angular outputs
  \(\pi Y'\) have rank \(l\) in \(\pi Y+W\). The moving
  normals \(v'\in K\) do not annihilate any common nonzero
  vector of \(W\). In particular \(v'_W=\operatorname{pr}_W v'\)
  is generically nonzero.

For the first assertion add slower derivatives to the fastest
ones so that the actual displacement has zero projection on
the initial \(T\). The correction coefficients have orders
at least \(C-C_i>0\) by the invertible slow projection matrix
on normalized columns. The velocities remain of order \(C\)
and reduce into \(K\) after division. Applying an original
slower derivative to the log displacement gives order at
least \(C\). By the chain rule the transported derivative is
an integral combination of the new angular columns. Since
their normalized residues are independent, division by the
original slower order places its residue in the moving slow
span, which proves constancy by dimensions. For the second
assertion pair the first line of (5) on a fast and a slow
column in both orders. The fast output pairs to zero with
every slow residue. The rank follows from angular independence
and the variance test. The tangent space of the outputs at a
general point is \(W\cap(v')^\perp\), since otherwise
\(v'_W=0\) generically and the definite second variation
would vanish. A fixed vector killed by every \(v'\) would
lie in that tangent space and pair to zero with every
\(dv'\), again impossible by definiteness. These are rank
tests over the formal parameter field, or equivalently
at a general real patch.

A further fact specific to this argument is that \(R_*\)
itself is fixed on these flows. Indeed all Taylor terms
changing \(R\) after multiplication by \(\epsilon^k\)
have order at least \(k+C-\sigma>0\) by (4).

**Claim.** \(v\notin U\) at general angular parameters.
Suppose the contrary, so \(v'\in U'\) on the moving family.

If \(k>2C-1\), then (6) implies \(B|_{U'}=0\).
The hyperplanes \(U'\subset K\) are therefore from the
finite list of linear factors of the fixed nonzero \(B|_K\).
They are constant along the formal family, since its
parameter ring is a domain and the generic hyperplane fixes
its specialization. As \(T\subset U'\), their common
orthogonal direction inside \(K\) lies in \(W\). This
contradicts the assertion about the moving normals.

If \(k=2C-1\), the bilinear form \(R_*[v',-,-]\) on
\(U'\) has radical exactly \(T\), by the second line
of (5). Indeed it kills the slower residues there and on
the fastest ones gives the nonsingular definite principal
block of the angular pairing, up to sign. By the third line
\(v'\) belongs to this radical. This contradicts
\(v'_W\ne0\) generically. The claim follows in both cases.

## 4. Exact elimination of the large Hessian direction

Since \(U\) and \(v\) span \(K\), \(J_*\) kills \(K\).
Write \(n_0=\lambda/\|\lambda\|\) and split \(V=\mathbb R n_0
\oplus K\). There are a scalar \(d\) of order \(-h\),
a vector \(b=o(1)\) in \(K\) and a symmetric matrix \(S\)
on \(K\) with
\[
 J=d(n_0+b)(n_0+b)^t+S,\qquad
 d=J[n_0,n_0],\qquad b=d^{-1}\pi Jn_0 .                       \tag{7}
\]
We extend \(S\) by zero on \(n_0\). For any \(u\in V\)
\[
         S\pi u=\pi Ju-b(n_0\cdot Ju).
\]
The vectors \(\pi u_i,\pi v_\epsilon\) give a basis of \(K\)
over the valuation ring by the claim. It follows from
(5) and the actual kernel that
\[
    \nu S\ge1-C,\qquad S_0=\operatorname{res}\epsilon^{C-1}S
                                   \text{ kills } T .          \tag{8}
\]
This estimate allows \(C>1\).

For constant \(X\in K\) put \(\hat X=X-(b\cdot X)n_0\).
Then \(S[X,Z]=J[\hat X,\hat Z]\) for \(X,Z\in K\), and
\(J[\hat X,n_0]=0\) exactly. Differentiation gives
\[
       D_i S[X,Z]=\epsilon^{C_i}R[u_i,\hat X,\hat Z].
                                                                    \tag{9}
\]
Indeed both corrections from differentiating the lifted
arguments are multiples of \(n_0\), so their terms vanish.
By (8), \(R_*[\bar u_i,K,K]=0\) whenever \(k>C+C_i-1\).
If \(k>2C-1\), this holds for every \(i\). The cubic \(B|_K\)
would live on the single variable \(K/U\), impossible by (3).
Thus
\[
             k=2C-1,\qquad C>p+\tfrac12,\qquad
                    R_*[T,K,K]=0.                           \tag{10}
\]

### The quadratic map on the remaining space

Use the **original** center and normalization along the family.
At displacement scale \(C\) expand the potential
\[
  V_\epsilon(X)=\epsilon^{-1-C}
       \big(g(\epsilon^C X)-g(0)-\epsilon^C L(X)\big).
\]
By (7)–(10) it has the form
\[
 V_\epsilon(X)=\tfrac12\epsilon^{-\eta}d_0
                 ((n_0+b)\cdot X)^2
       +Y\cdot X+\tfrac12 S_0[X,X]+B(X)+o(1),
\quad
 \eta=1+h-C>0,\quad d_0=\epsilon^h d .                        \tag{11}
\]
The singular quadratic term retains its exact coefficients.
Indeed \(C<1+\rho\le1+h\), and every coefficient in
degrees at least four has order at least
\(3C-1-\sigma>0\) by (1) and (10). Orders grow with degree,
so (11) holds also after bounded substitution and spatial
differentiation.

On the actual angular family
\(\nabla V_\epsilon(X_\epsilon)=Y'+o(1)\) and
\(D^2V_\epsilon(X_\epsilon)v'_\epsilon=0\).
Their \(n_0\) rows give
\[
    (n_0+b)\cdot X_\epsilon=O(\epsilon^\eta),\qquad
    (n_0+b)\cdot v'_\epsilon=O(\epsilon^\eta).
\]
Projection onto \(K\) therefore removes the polar term in
both equations, since \(b=o(1)\). The reductions lie in
\(K\), and (8), (10) show the spatial terms after projection
use only \(W\). In that space we obtain
\[
       \pi Y'=\pi Y+P(X),\qquad
        DP(X)v'_W=0,\qquad
        P(X)=S_0X+\nabla_W(B|_W)(X) .                        \tag{12}
\]
In particular the polynomial \(P:W\to W\) has degree at most
two. The actual conormal is retained even when \(b\) is of
order much smaller than \(\eta\).

This is impossible by the
[primary top differential estimate](A_STRICT_ALTERNATE.md),
(3). Here is the dimension and degree check.
Over the algebraic closure of the initial angular coefficient
field, the formal source family in \(W\) has rank \(l\) and
its image in the marked reciprocal hypersurface has rank \(l\)
as well. The image is dominant over \(\mathbb C\) because the
family passes through the original generic marked output.
If the Jacobian determinant is not identically zero, the
family lies on it by (12) and \(v'_W\ne0\). Its closure must
then be an irreducible component of degree at most \(l+1\)
in the \(l+1\) variables. The differential estimate requires
degree at least \(l+2\). If the determinant vanishes identically,
the polynomial image has dimension exactly \(l\), hence equals
the moving image after closure. A general affine \(l\)-plane
in \(W\) then gives a dominant parametrization of that image
by affine space, also excluded by the same estimate.
Equivalently that last case is excluded by pulling back the
regular top differential to rational \(l\)-space.

This proves the theorem. In particular the argument uses
neither an assumed alignment of the rank-one Hessian nor a
binary ansatz for the third derivative. The transverse
inactive direction in (2), the strict inequality (4), and
the absence of fourth and higher terms in (11) are the
points requiring the specific two-cluster input.

## 5. Checks and an alternative last step

Run [the angular checker](tools/check_a_strict_parity_angular.py)
from this directory with
`python -B tools/check_a_strict_parity_angular.py`.
It verifies 27 wall midpoint identities and 25 root-direction
rank tests by 8,450 mixed finite differences of (5) of the
rectangular calculation. These use exact integer coordinates.
Fifteen comparisons differentiate a varying Schur complement
with its moving lift. Finally a synthetic family of cubic
gradient folds tests thirty curvature identities and sixteen
pole cancellations, including a polar coefficient tilt larger
than the order needed to compensate its pole. The synthetic
example is only an algebraic control of (5) and (11).
It is not a representation-theoretic example.

For an independent last step, (12) also meets the hypotheses
of the [strictly convex reciprocal section argument](A_STRICT_PARITY_CUBIC.md),
§5. The affine section has dimension \(l+1\ge2\), with a formal
family of full boundary rank \(l\), and the section normal is
the restriction of \(v'\). The polynomial map into the section
is at most quadratic and that normal kills its full derivative.
Its linear stationary equations would give the rational support
function excluded there. This route does not require the
projective differential estimate.
