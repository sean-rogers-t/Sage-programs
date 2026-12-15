# The rank-one boundary with two active clusters

These are project deductions for strictly dominant type A with
\(n\ge6\). Use the [rectangular tangent](A_STRICT_PARITY_FOUR.md)
for a higher real competitor with at most three odd Dynkin labels.
Keep the [angular notation and rank-one conclusion](A_STRICT_ANGULAR_QUADRIC.md).
Thus \(c=1+\rho>1,\ j=0,\ \lambda(w)=0\), and \(U\subset K\)
is the codimension-two span of all normalized angular columns
in the sum-zero space. Write
\[
  h=-\nu D^2g(0),\quad k=-\nu D^3g(0),\qquad
       0<\rho\le h\le p,\qquad
       J_*=\operatorname{res}\epsilon^h D^2g(0) .
\]
Here \(p\) is the maximum positive pin order and \(J_*\)
has rank one. The leading face is of multiplicity four and
has the two-by-two rectangular tangent \(F\) of (5) there,
with two active letter clusters of sizes \(P,Q\ge2\).
Write its true quartic coefficient at order \(-\sigma\)
as \(\xi F\), where \(\xi\ne0\) and \(\sigma\) is the
positive excess height.

**Theorem.** There is no such competitor with \(k\le2p\).
For \(k>2p\) the leading cubic is invariant under the full
permutation group of each of the two clusters.

## 1. Orders along a wall

For a root \(\alpha=e_i-e_j\) inside either cluster set
\(d=\log(s_i/s_j)\), \(p_\alpha=\nu d>0\). The function
\(f(t)=g(t\alpha)\) is even about \(-d/2\) by transposition.
Taylor expansion, using the order bound \(-\sigma\) for
every derivative, gives
\[
 \begin{split}
  f'''(0)&=\tfrac d2 f^{(4)}(0)+O(\epsilon^{2p_\alpha-\sigma}),\\
  f'(0)&=\tfrac d2 f''(0)-\tfrac{d^3}{24} f^{(4)}(0)
                                     +O(\epsilon^{4p_\alpha-\sigma}).
 \end{split}
\tag{1}
\]
Indeed set the first and third derivatives at \(-d/2\)
equal to zero in that order of Taylor approximation.
Here \(F(\alpha)=12c_P/P\ne0\) for a first-cluster pair,
and likewise for the other cluster. Since \(f'(0)\)
is a unit and \(\nu f''(0)\ge-h\), we obtain
\[
     \sigma\le\max(3p_\alpha,h+2p_\alpha)
                   \le p+2p_\alpha\le3p,\qquad
                  k\ge\sigma-p_\alpha .
\tag{2}
\]
If \(k>2p\), translating the full third derivative tensor
from the center to the wall changes it by order at least
\(p_\alpha-\sigma\ge-2p\). Its residue after division by
\(\epsilon^{-k}\) is unchanged, so is invariant by that
transposition. This proves the second assertion.

There is also an angular bound
\[
                          \sigma\le k+C .
\tag{3}
\]
Some \(\bar u_i\) acts nontrivially on \(F\), since the
essential dimension of \(F\) is \(P+Q-1\ge3\) whereas
\(U\) has codimension two. Apply \(D_i\) to \(D^3g(0)\)
at fixed \(\epsilon\). This gives \(D^4g(0)\) contracted
with \(\epsilon^{C_i}u_i\) and so has order \(C_i-\sigma\).
Parameter differentiation cannot lower the order \(-k\).
This proves (3) and also \(C>0\), since \(k<\sigma\)
by multiplicity four.

## 2. The affine pin limit

Assume \(k\le2p\). Put
\[
 R(X)=\operatorname{res}\epsilon^{-p}
          \big(g(\epsilon^p X)-g(0)\big)
       =L(X)+\tfrac12 J_0[X,X]+R_3(X)+R_4(X),
                      \qquad L(X)=\lambda(X) .
\]
All terms are bounded by (2) and \(h\le p\).
Here \(J_0=0\) if \(h<p\), otherwise \(J_0=J_*\).
We have \(R_4=0\) if \(\sigma<3p\), otherwise \(R_4=\xi F\).
For each pin of order \(p\) the limit is invariant under
\(X\mapsto s_\alpha X-d_\alpha\alpha\), where
\(d_\alpha=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\).
Translation at this scale is legitimate since the scaled
Taylor orders tend to infinity. The radial trace equation
at the center gives
\[
          \operatorname{tr}J_0+
           2\sum_{p_\alpha=p}\frac{\lambda(\alpha)}{d_\alpha}=0
\tag{4}
\]
with one positive root per pair, including pins outside the
active block. This uses boundedness of \(g(0)\) and the unit
gradient as in [the primary test](A_STRICT_PARITY.md).

If \(R_4=0\), the single-variable restriction \(R(t\alpha)\)
has degree at most three and is even about \(-d_\alpha/2\).
Hence
\(2\lambda(\alpha)/d_\alpha=J_0[\alpha,\alpha]\).
The zero matrix is impossible by regularity, while every
nonzero real rank-one symmetric matrix is semidefinite
with trace of strict sign. Equation (4) is impossible.
The same single-pair identity holds at any maximal pin
outside the active block even when \(R_4\ne0\).

Suppose now \(\sigma=3p\). By (2) every internal pair in
the two clusters has order \(p\), and \(k=2p\).
Equation (3) gives \(C\ge p\). Recenter the cluster
variables so that the affine interchanges become ordinary
permutations. Use the two mean-zero vectors \(x,y\) of
the recentered letters, and the difference \(z\) of the
means, as in (5) of the rectangular calculation. In each
cluster the actual center now has distinct coordinates.
The top homogeneous part remains \(\xi F\), and all lower
parts are separately symmetric in the two clusters.

The mixed Hessian on the centered spaces at the actual
center is
\[
                  -24\xi(PQ-1)c_P c_Q\,x y^t .
\tag{5}
\]
No term of degree at most three can contribute, since
separate symmetry requires at least degree two in each
centered vector. Thus \(J_0\ne0\), so \(h=p\).
Rank one requires the first-cluster part of its image
line to be parallel to \(x\). But its mixed column between
\(z\) and the first cluster equals a multiple of \(x\)
plus
\(-12\xi c_P\operatorname{pr}_{\mathbf1^\perp}(x_i^2)_i\),
by the term \(-4\xi c_P z\sum x_i^3\). Lower symmetric
terms contribute only multiples of \(x\). Therefore there
are at most two distinct \(x_i\), since all satisfy the
same monic quadratic. Interchange the two clusters for
the identical bound on \(y\). Thus \(P=Q=2\).

## 3. Rank one on the last two pairs

We claim that \(J_0\) has image line \(\mathbb R\lambda\).
If not, \(v\in U\), since both the leading Hessian kernel and
\(K\) contain \(v\) and their intersection is \(U\).
This holds at general parameters and hence also on the
fixed-radial family. At the angular scale \(C\) the first
variation has order \(a=C-p<1\), since \(h=p,\ k=2p\)
and \(\sigma=3p\). Its potential \(H\) has quadratic
term \(\tfrac12 J_0[X,X]\). It has degree two when
\(C>p\), and top term \(\xi F\) when \(C=p\).
Use the last four points of §1 of the
[angular argument](A_STRICT_ANGULAR_QUADRIC.md). Those
points only require \(U\subset K,\ v\in U,\ C>0,\ a<1\)
and the stated angular ranks. Thus the projected displacements
are stationary, filling a family of codimension one in \(W\)
lying on no proper affine hyperplane. But \(H|_W\ne0\)
by the claimed failure of alignment. Its stationary zero
hypersurface would force degree at least four, and in
degree four a square for \(F|_K\). Both are impossible,
proving the alignment.

Divide the potential by \(\xi\) for the rest of the argument.
This rescales the gradient and Hessian together, and leaves
(4) homogeneous and the alignment unchanged. Write the centered
vectors as \((X,-X),(Y,-Y)\), and also write \(X,Y\) for
their actual nonzero values. Holding all other variables fixed,
including \(z\), the polynomial in these two coordinates
has the form
\[
              (X^2-Y^2)^2+b X^2+c Y^2+\text{constant}
\]
by (5) of the rectangular calculation and separate symmetry.

Call its Hessian diagonal entries \(r X^2,sY^2\) and its
first derivatives \(\Lambda_X,\Lambda_Y\). The off-diagonal
entry is \(-8XY\). We obtain
\[
       rs=64,\qquad
       \Lambda_X=(r-8)X^3,\qquad \Lambda_Y=(s-8)Y^3 .
\]
Both derivatives are nonzero by regularity. By alignment
\[
   -\frac r8\frac{X^3}{Y^3}
                =\frac{\Lambda_X}{\Lambda_Y}
                =-\frac r8\frac X Y ,
\]
so \(X^2=Y^2\). The two active terms in the sum of (4),
including its factor two and after division by \(\xi\),
are therefore
\[
               \Lambda_X/X+\Lambda_Y/Y=(r+s-16)X^2 ,
\]
since the two pin distances are \(2X,2Y\).
For positive \(r,s\) this is nonnegative by \(rs=64\).
For negative \(r,s\) it is strictly negative. In either
case the trace has the strict corresponding sign by rank
one. All remaining pin contributions have that same weak
sign as noted following (4), a final contradiction.

The argument has used both the centered wall symmetries
and the radial trace. Rank one of an unconstrained Hessian
with the given mixed entry would not suffice.

## Independent checks

Run [the pin checker](tools/check_a_strict_angular_pins.py)
with Python and SymPy. Using Jacobi–Trudi minors and finite
differences instead of the power-sum formula it checks 588
mixed derivatives for the smooth-zero test, 49 mixed Hessians,
and 42 mixed mean columns. Gröbner elimination after inversion
of the two nonzero coordinates and two gradient entries verifies
\(X^2=Y^2\) and the stronger equation
\(t X^2(\Lambda_X/X+\Lambda_Y/Y)=1\) when the rescaled Hessian
is \(t\) times the outer product of the rescaled gradient.
A control point satisfies rank one and alignment but fails
the radial trace requirement.
