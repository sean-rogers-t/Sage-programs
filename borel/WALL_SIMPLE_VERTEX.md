# Arbitrary inactive tails at simple E vertices

**Subsequent result.** The [face proof](WALL_FACE_SIEVE.md) now
removes all size exceptions in the individual simple-vertex theorem.
The intermediate arguments below retain their original hypotheses.

## The extension

Let \(G\) be simply connected of type E6, E7 or E8, over
\(\mathbb C\). Allow any nonzero dominant integral weight with the
following support. The inactive components (connected components
of the zero labels) are chains. Each attaches by exactly one end
to the active tree, and different chains attach to different active
nodes. Equivalently the tangent root directions at the highest
vertex are an integral basis. See the
[simple vertex criterion](SIMPLE_VERTEX_SINGLE_FOLD.md) for the
diagram argument. Empty inactive set is allowed.

**Theorem.** For all sufficiently large weights in this family
the monodromy on the inverse packets of the Springer–Cayley map
is symmetric, with the [full large E rule](PRIMITIVITY_SUFFICES_E.md)
on actual inverses, also for finite lists under that rule. In the
strict case the [existing stronger theorem](STRICT_EXCEPTIONAL_MONODROMY.md)
has no size exceptions. For the walls, the threshold here is
ineffective. This is a project deduction, subject to internal review.

We prove the bounded-width determinant conclusion of the
[missing ends proof](WALL_TERMINAL.md) with arbitrarily many
letters at a position. We refer to the numbered sections of that
proof and supply the necessary changes. This retains the use of
the published trace formula and Weyl character formula there.
There are two issues peculiar to longer tails. A zero can occur
on the *shorter* edge string. And moving a zero along an A2 face
can meet an additional curve given by a vanishing transverse
coefficient. Both are handled by the same local test.

## 1. Letters and a transverse test

If an active node has a tail of length \(l-1\), use \(l\)
lowering letters given by the path sums starting at that node and
going successively through its tail, including the initial simple
root. These are an integral basis together over the active nodes.
The tail reflections permute its letters arbitrarily. The
coefficients of the highest weight in this basis are equal at
one position and positive, by symmetry and their total. Every
weight deficit has nonnegative coefficients. Indeed the sum
at a position is the original simple deficit there and its
last letter coefficient is a simple deficit. By symmetry the
latter argument applies to every letter there. The same holds for
positive roots meeting the active tree, since tail reflections
preserve positivity of such roots.

The vertex, wall propagation of the simple component, winding,
edge formula and bounded curvature count in Sections 1–2 still
hold. Each additional letter at the free edge position has layer
\(S_{d-1}/S_d\) by the symmetric power on its chain, and every
other layer is as before. The active tree is connected and
contains at least two nodes. In particular the sum giving the
genuine quadratic-denominator poles in the curvature test is
still positive. We first handle the new edge and face phenomena.

### A local exclusion

Keep a face with free log variables \(z\) and normalized character
\(f_0\ne0\) locally. Suppose \(H=D_z^2\log f_0\) is invertible.
Let \(m\ge2\) equivalent transverse letters be permuted by symmetry.
Their common linear coefficient divided by \(f_0\) is \(l(z)\),
vanishing simply on a hypersurface. All other transverse first
ratios are units there. On \(l=0\), write the pure quadratic
terms of \(\log f\) in these \(m\) letters as
\[
              \tfrac12 u\sum p_j^2+\tfrac12 v(\sum p_j)^2.
\]
Use a general point of the hypersurface and put
\[
                    B=2u,\qquad C=v-(Dl)^t H^{-1} Dl .
\]
If \(B\ne0\) and \(B+m C\ne0\), the face of the additional
factor \(A\) cannot vanish along this hypersurface.

To prove it, the first transverse determinant term has exact
order \(m-1\) in \(l\). Indeed at general \(z\) it is proportional
to the face log Hessian determinant times the sum over one omitted
transverse letter of the products of the other linear entries
weighted by the omitted squared height, up to a power of \(f_0\).
The terms omitting an equivalent letter have order \(m-1\)
with noncancelling distinct monomials. Now scale all transverse
letters by \(\epsilon\), denoting the equivalent directions by
\(p_j\), and put \(l=\epsilon h\). Eliminate the face block of
the log Hessian. Ordinary transverse entries start on the diagonal
in order one. Equivalent entries start in order two. Their
couplings to the face are \(\epsilon p_j Dl\), so after elimination
the leading pencil there is
\[
   (h+L)\operatorname{diag}(p)+B\operatorname{diag}(p_j^2)+C pp^t,
                                                               \tag{1}
\]
where \(L\) is a linear polynomial in the directions. It includes
\(v\sum p_j\) and the common mixed correction from other letters.
Couplings to ordinary transverse entries have order at least
two, so further elimination does not change (1). The full
determinant uses the log Hessian plus the gradient outer square.
For precision expand that rank-one update, or border with the
gradient column and bottom-right entry \(-1\). After these pivots
the mixed heights at the equivalent letters still tend to the
same nonzero value, while the bottom-right pole is at worst of
order one. Thus the leading determinant is the restriction of
(1) to \(\sum w_j=0\), of degree \(m-1\) in \(h\).

This polynomial is irreducible over the direction field. After
translating \(h\) to remove \(L\), put all \(p_j=1\) and perturb
them by \(\delta_j\). At the common root \(-B\) the first-order
pencil on the hyperplane is the restriction of
\(\operatorname{diag}(h+B+B\delta_j)\). Its determinant,
up to a scalar, is the sum of products omitting one factor.
It is irreducible in these independent linear letters by
linearity in their reciprocals and absence of monomial factors.
Any monic factorization extends over the normal local ring at
the equal point, since the leading coefficient is a unit there.
Both factors would vanish at the common root and split this
initial. This proves the assertion, including simplicity in
characteristic zero. The sum of roots has a pole at \(\sum 1/p_j=0\).
Indeed the restricted trace subtracts from the full trace the
contraction by \((1/p_j)_j\) divided by that sum, by the
adjugate formula. The relevant numerator is \(mB+m^2 C\).
Monic preparation in \(l\) of a factor vanishing on the face
would have to select all these roots, yet have polynomial trace
in the directions. This proves the exclusion.

### Shorter string

At a nontrivial \(d\)-th root \(x\), \(S_d=1\) and \(S_{d-1}=0\),
where \(d\) is the ordinary label on the edge. The issue arises
only with at least two further letters there. On its chain the
normalized character is the complete function of degree \(d\)
in \(1,x\) and those letters. So \(l=S_{d-1}/S_d\) has a simple
zero, \(u=v=S_{d-2}=-1/x\), and
\[
 Dl=d/(x-1),\qquad H=-d(d+2)x/(x-1)^2,\qquad
                      C=-2/((d+2)x).
\]
The local test applies away from \(-1\), the only possible
additional ordinary layer zero there. This suffices for bounded
width, since all multiplicities at \(-1\) are bounded by the
edge formula.

## 2. Propagation to a multiple-letter position

As before let \(\zeta\) have order greater than six. In Section 3
move along adjacent blue nodes, stopping at the first position
with more than one letter, if any. Only the last step may require
a change. Let \(x\) be the departing single letter and \(y\) the
first letter of that multiple position. Both are blue. If just
one extra letter is present, omit it as before. Suppose \(m\ge2\)
extra letters are present, denoted by \(p\). On the A2 face
\[
   f_0=(x-\zeta)U(x,y),\qquad U(\zeta,0)\ne0 .
\]
The lowest transverse coefficient omitting an extra letter,
up to units, is
\[
              f_0^r \det H\ (g/f_0)^{m-1},
\]
where \(g\) is the coefficient of one extra letter in \(f\) and
\(H=D^2\log f_0\). Other layer ratios are units near
\((\zeta,0)\) by the ordinary denominator test. After dividing
by \(y\), \(\det H\) is \((x-\zeta)^{-2}\) times a unit. Indeed
the log pole occurs only in the first diagonal entry, while
\(\log U\) has linear \(y\)-coefficient \(1+x\). Also
\(g(x,0)=S_{n-1}(x)(1+x)\), where \(n=P_i\) on the departing
edge. Thus there are only two potential local factors, the
binomial and the simple germ \(g=0\). We exclude the latter.

### Computing on the germ

Use \(d\) now for the **shifted** label at the receiving node.
Both \(n,d\) are multiples of the order of \(\zeta\). The
character with just the A2 and tail letters retained is
\[
     x^{-(d-1)}
     s_{(n+d-2,d-1)}(1,x,xy,xp_1,\ldots,xp_m).
\]
This is the usual type A character. By the determinant formula
in three variables, with \(t=xy\) put
\[
 A(n,d)=x^d-x^{n+d}+t^d(x^{n+d}-1)+t^{n+d}(1-x^d).
\]
The face has this numerator. Removing one box from either row
shows \(g=0\) has equation
\[
                   A(n-1,d)+A(n+1,d-1)=0 .
\]
Hence on that germ
\[
 \frac{x^d-x^{n+d}}{t^d}\longrightarrow
                 D_0=-\frac{\zeta^{-1}-1}{1+\zeta^{-1}}\ne0.
                                                               \tag{2}
\]
For example at \(x=\zeta\) the first nonzero term in the equation
is \(t^d(\zeta^{-1}-1)\), and the constant-in-\(t\) term is
\((1+x^{-1})(x^d-x^{n+d})\). Thus \(x-\zeta\) has exact order
\(d\) and \(f_0\) does not vanish identically on this germ.

For the coefficient \(u\) take twice the pure quadratic
coefficient minus the mixed coefficient, divided by \(f_0\).
Horizontal and vertical two-box removal give their difference.
Removing one from each row cancels, leaving
\[
          u=x^2\frac{A(n-2,d)+A(n+2,d-2)}{A(n,d)}
                       \longrightarrow -2\zeta .
\]
Indeed the numerator in the fraction divided by \(t^d\)
tends to \((1+\zeta^{-2})D_0+\zeta^{-2}-1\).

For completeness we compute the diverging term of \(C\).
At \(x=\zeta\) the expansion in all receiving letters \((y,p)\)
starts in total degree \(d+1\) with a nonzero multiple of
\(s_{(d,1)}(y,p)\). To verify this, expand the alternant in
the two letters \(1,x\) and the remaining block. In the latter
block the lowest possible exponents occupy the consecutive
small exponents. After division by its Vandermonde this gives
the constant term with coefficient proportional to \(x^d-x^{n+d}\).
If keeping the largest exponent in the first block, the next
possible degrees are \(d\) and \(d+1\), obtained by moving the
second largest exponent to the other block and removing its
largest or penultimate small exponent. The two-by-two minor
at degree \(d\) vanishes since the exponent gap is \(n+d\).
At degree \(d+1\) the gap is \(n+d-1\), with nonzero minor.
The second block exponents give exactly partition \((d,1)\).
Moving the largest exponent costs at least \(n+d\).
The remaining denominator is a unit, proving the expansion.
Equivalently use the two leading path substitutions in Section 3
below. In \(s_{(d,1)}=h_d h_1-h_{d+1}\) the coefficient of
\(y^d p_1\) is one and that of \(y^{d-1}p_1p_2\) is two.

Write \(l=g/f_0\). Near this germ \(l\) is a regular term with
constant \(1+\zeta\) plus \(y^d/(x-\zeta)\) times a unit,
by the preceding expansion. Hence on \(l=0\) we have
\[
 D_y l\longrightarrow -d(1+\zeta),\quad
 D_x l=O((x-\zeta)^{-1}),\quad
 v=-2(1+\zeta)/y+O(1).
\]
For the last equality divide the mixed coefficient by \(f_0\)
and use the ratio two just computed and \(l=0\). Here \(D_x,D_y\)
are partial log derivatives taken **before** following the germ.
Now \(H_{xx}\) has a double pole in \(x-\zeta\),
\(H_{xy}=O(y)\), and \(H_{yy}\sim(1+\zeta)y\). Thus
\[
                 C=-(2+d^2)(1+\zeta)/y+O(1).
\]
The local test applies at a general point of the germ since
\(B\) tends to a nonzero constant and \(C\) has a pole.
Consequently the only possible factor giving an edge zero at
\(\zeta\) is the exact binomial. It propagates as before.

## 3. More letters in the path rule

Continue with the cost construction after propagation in
[Sections 3–5](WALL_TERMINAL.md). At a multiple center keep its
first letter \(x\) free. Treat the other center letters as
\(x\) times new independent variables, the successive path
monomials on its inactive tail. In these new variables the
implicit displacement has a nonzero multiple of each at order
one, by symmetry and the calculation with just one. Those
letters give invertible diagonal first pivots. The minimum red
cost is \(h=1\). Wherever the central red leaf contributed a
single variable, take the sum of the new variables at that cost.
Their use involves only this linear term. All other letters of
the center have already been eliminated by the time we need the
ordinary secular equations. In particular the edge multiplicity
at \(\zeta\) is \(r-2\) minus the number of these first pivots,
by (1) of that proof. One can omit a transverse letter outside
the center. The change of variables is locally invertible at
\(x=\zeta\) and all heights in the changed basis are positive.

At a different multiple position \(b\) with shifted label \(n\),
use \(h_n(p)\) for its ordinary path power on all its letters.
The next substitution is now \(-s_{(n,1)}(p)\) times the
coefficient for label \(n+1\). We give the verification to
justify the order and the sign uniformly in the tail length.

Take the normalized numerator and divide by the tail denominator.
Group the Weyl sum in double cosets for the tail permutation group.
Total degree in \(p\) is the original deficit at \(b\), unaffected
by the two tail actions. A minimal double representative using
\(b\) at degree through \(n+1\) can use it only once and has
no tail reflections. Indeed if a reduced word uses \(b\) twice
it can use it only twice within this budget. At the first use,
no neighbor in the active tree can already have occurred, since
its shifted label costs at least two. Nor can one occur between
these two uses, since it would then give a deficit at that
neighbor at least \(n+2\), making the second use too expensive.
In this assertion a prior tail deficit cannot absorb the excess.
More explicitly if the first deficit at \(b\) is \(n+c\),
\(0\le c\le1\), the new neighbor deficit is at least
\(n+c+2\). The second deficit at \(b\) would be at least
\(n-(n+c)+(n+c+2)=n+2\).
With just tail letters intervening (commute away all unrelated
ones), reduce in the permutation group of the chain consisting
of \(b\) and its tail. It has only two tail double cosets, one
represented by the identity, the other by \(s_b\). This follows
by looking at which letter can be moved to the distinguished
place. Tail operations commute past all outside nodes.
Minimal double representatives thus have the claimed form.

In a word with one use of \(b\), all other operations commute
with tail permutations. Group first by the incoming tail letter
chosen by that reflection and then alternate all outgoing tail
letters. The shifted tail coordinates of \(\lambda+\rho\) form
a descending staircase with gaps one. The incoming choice at
offset \(l=0,1,\ldots\) from the first increases the original
shifted label at \(b\) to \(n+l\) and contributes sign
\((-1)^l\) by moving that letter to the front. In the lowering letters, the simple roots down the tail have monomials
\(p_{j+1}/p_j\). The normalized term for the incoming permutation
has exponents obtained by permuting the negative staircase
\((0,-1,\ldots,1-k)\) and subtracting that original vector.
The reflection at \(b\) adds \(n+l\) to the first exponent,
changing \(-l\) to \(n\). Thus the list in the lowering
alternant is
\[
                (n,\ 0,-1,\ldots,\widehat{-l},\ldots,1-k).
\]
Divide by the alternant of the negative staircase. At \(l=0,1\)
the ratios are \(h_n\) and \(s_{(n,1)}\), respectively. The
other simple deficits are exactly those in the leaf-deleted
calculation with label \(n+l\), since the incoming permutation
has not changed any other active label. There is no overcount.
The stabilizer common to the two permutation actions permutes
the remaining \(k-1\) letters, giving precisely the incoming
choices just used. Equivalently commute all operations away from
the tail except the one \(s_b\), whose conjugation replaces one
letter of the tail permutation set. This proves both substitution
rules. Independent tails can be treated in succession since their
groups commute and the same deficit argument applies separately.
As before these two degrees survive implicit inversion linearly.

For the first-red cost bound, the cost of a new red witness in a
removed tail uses at least the cost from its first inactive node
back through the active path. Ignoring the other tail degrees
cannot reduce the counted increment on that path. At equality
only the first missing node directly attached to a blue first
step can matter outside the ordinary rule. The degree-\(n+1\)
substitution accounts for its **entire** homogeneous contribution.
Hence at each multiple arrival, up to the common scalar, the
matrix in Section 5 comes from the log Hessian of
\[
              C_0 h_n(p)+E_0 s_{(n,1)}(p),\qquad C_0\ne0.          \tag{3}
\]
As with two letters the extra term occurs exactly when this is a
blue immediate multiple arrival. The coefficients use earlier
positions only.

## 4. Matrix checks with any number of letters

Here are details on the spectral assertions needed to repeat
Sections 6–8. Scalars such as the common nonzero layer factor
can be absorbed. At a multiple arrival use (3) against
\(D=\operatorname{diag}(p)\), with constant height vector
proportional to \(\mathbf1\). We first treat just \(h_n\)
in \(d\) letters. Its log Hessian is denoted by \(H_n\).

### Simplicity and the two couplings

At equal letters 1, the eigenvalues of \(H_n\) are
\[
    A=\binom{d+n}{n-1}\quad\text{on }\mathbf1^\perp,\qquad
    B=\frac{n^2}{d}\binom{d+n-1}{n}
      = A\,\frac{n(d+1)}{d+n}
      \quad\text{on }\mathbf1.
\]
These follow by differentiating
\(Z(s)=\prod(1-sp_j)^{-1}\). In fact with
\(t_j=sp_j/(1-sp_j)\) the quadratic form is the coefficient
of \(s^n\) in
\[
       Z(s)\big[(\sum u_j t_j)^2+\sum u_j^2 t_j(1+t_j)\big].
\]
Perturb by \(\delta_j\). On \(\mathbf1^\perp\) the variation
of \(H_n-A D\) is scalar plus a **nonzero** multiple of the
restriction of \(\operatorname{diag}(\delta)\). The coefficient
is \([s^n]2(1-s)^{-d}t^2(1+t)>0\) with \(t=s/(1-s)\).
The compressed diagonal has simple spectrum generically, by
interlacing for distinct real \(\delta\), or the reciprocal
polynomial above. Each of its nonzero eigenvectors \(u\) in the
hyperplane has \(\delta^t u\ne0\). Otherwise it is an eigenvector
of the uncompressed diagonal. Thus generalized eigenvalues split
simply. For an eigenvector continued from such a vector its sum
of coordinates to first order is
\[
                     -\frac{(n-1)A}{B-A}\,\delta^t u .             \tag{4}
\]
Indeed multiply the generalized eigen-equation on the left by
\(\mathbf1^t\). Homogeneity gives
\(\mathbf1^t H_n=n(D_{\log}h_n)^t\), giving this formula.
Here \(D_{\log}\) denotes the log gradient, to distinguish it
from the diagonal matrix. Thus every eigenvector pairs with
the height generically. The radial branch has this property
already without perturbation. These conclusions hold for (3)
by taking a common small scale first. Its second term has
higher degree. Eigenvalues are also nonconstant since the
leading eigenvalues are nonzero and scale to degree \(n-1>0\).

One more coupling is needed when appending a letter \(q\) now
set to zero. For \(H_n\) on the enlarged list, eliminate \(q\)
using the height condition, as in the two-letter collision
argument. For a generalized eigenpair \(\lambda,u\) on the
remaining \(d\) letters of that position the coefficient of
the first-order off-diagonal coupling to a different position,
apart from nonzero height factors and the other eigenvector sum,
is
\[
        (h_{n-1}(p)-\lambda)\mathbf1^t u-
                              (D_{\log}h_{n-1})^t u.               \tag{5}
\]
Indeed the coefficient of \(q\) in \(h_n(p,q)\) is
\(h_{n-1}(p)\). The \(qq\) term of the pencil and the mixed
entries give exactly (5). For the radial branch (5) is nonzero
at equal letters. Indeed
\((1-(n-1)/d)h_{n-1}(1)-B<0\).
For a contrast branch use (4). The first-order coefficient in
(5), divided by \(A\,\delta^t u\), is
\[
             \frac{(2d+n)(n-1)(d+n+1)}
                  {d(d+n)(d+n-1)}>0.
\]
This follows by substituting
\(h_{n-1}(1)/A=d(d+1)/((d+n)(d+n-1))\) and the preceding
contrast eigenvalue in degree \(n-1\), divided by \(A\),
equal to \((n-1)/(d+n)\). Thus (5) does not vanish generically
on any eigenbranch. Again the conclusion persists with (3)
at small scale.

### Applying the tests

* Nonfinal arrivals work without change. In (5) of the missing
  ends proof the coefficient of \(1/q\) as one letter tends to
  zero is nonzero from \(h_{n-1}\) in the other letters, with
  any correction of higher degree.
* If all final arrivals are single, they are still original
  end nodes with different parents. Earlier complete functions
  can be reduced to the original monomials by setting all but
  the first letter to zero. This is sufficient in the
  noncancellation and preceding-path comparisons there.
* Suppose several positions are final, one with multiple letters.
  Take one letter \(q\) of that position to zero. As before,
  elimination leaves separate pencils including the one on its
  remaining letters. Every eigenvalue in the latter block can be
  made to cross each eigenvalue of each other block simply,
  with nonzero first coupling by (5). Here is a justification
  when there are higher-degree terms. Fix generic shapes in
  each block, with all limiting eigenvalues simple, nonzero and
  with the two required couplings nonzero. Multiply the letters
  at each position by a separate scale \(t_j\). At \(q=0\)
  the eigenvalues of each block are holomorphic branches for
  small \(t_j\), since after division by \(t_j^{n_j-1}\) they
  have distinct nonzero limits. Start with generic sufficiently
  small scales, with the first block's scale as small as needed.
  Holding this block fixed, vary just the other scale in a small
  punctured disk. Each of its branches takes the selected
  sufficiently small nonzero value with nonzero derivative.
  At this collision there is no third equal eigenvalue, by
  simplicity in the two blocks and genericity in the others.
  Paths at \(q=0\) can avoid the other collisions until the
  tested one. The leading matrix of the restricted pencil stays
  invertible there since all the remaining letters are nonzero.
  The nonsquare local discriminant argument of Section 7 applies,
  with the labels continued from the same starting point.
  Thus a monic factor must take either all or none, since the
  resulting bipartite comparisons connect all roots.
  The trace pole follows by canceling \(1/q\) with the reciprocal
  of a letter of another position on the height denominator.
  Its leading numerator from the first position varies in the
  other letters of that position by \(h_{n-1}\), while that from
  the other position is independent of them.
* Suppose just one position is final, with \(d\ge3\) letters.
  The restricted pencil on \(\mathbf1^\perp\) is irreducible.
  Near a small common nonzero scale its contrast linearization
  has the nonzero compressed diagonal coefficient computed above,
  by symmetry and its first nonzero scale term. More explicitly
  an equivariant symmetric bilinear form linear in the variation
  has entries according to equality patterns of its three indices.
  On the sum-zero subspace this leaves just a scalar multiple
  of \(\sum\delta_j\) times the metric and a multiple of the
  compressed diagonal. The irreducible initial argument for (1)
  applies. Its trace has a pole on \(\sum 1/p_j=0\).
  To check the numerator for \(h_n\), put \(d-1=e\ge2\)
  letters at 1 and the remaining one at \(-1/e\). The contraction
  by \((1/p_j)\) has generating series
  \[
    (1-s)^{-e}(1+s/e)^{-1}
       \left[s^2\left(\frac e{1-s}+\frac1{1+s/e}\right)^2+
             es\left(\frac1{(1-s)^2}-\frac1{(1+s/e)^2}\right)\right].
  \]
  Its coefficient is positive for \(n\ge2\) by the geometric
  series. A common scale separates this term from the higher one.
* A single final pair is exactly the calculation of Section 8.
  If earlier positions have more letters, the mixed immediate
  red coefficient used in that check is recovered by retaining
  one letter there. No other part of the calculation needs a
  restriction on the earlier block dimensions. Their leading
  matrices are invertible as proved above.

This finishes the exclusion for all string orders greater than
six, hence the bounded-width proof and the assertion on actual
inverse points. The obstruction for a general wall is now
different. The first layer need not admit independent letters,
and several attachments can interact through the same inactive
subsystem. Neither this calculation nor the simple-vertex
single-fold argument automatically applies in that setting.


