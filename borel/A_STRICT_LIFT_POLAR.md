# A partition formula for the opposite polar degree and a parity theorem

## Consequence for actual inverses

Consider the [asymmetric family](A_STRICT_LIFT_ENDS.md) of \(SL_N\)
with labels \((1,\ldots,1,d)\), \(d>0\) even. Write \(m=N-1\),
\(C=d+1\), \(H=m(m-1+2d)/(2N)\), \(g=\gcd(N,NH)\).
The following extends the one-variable parity argument in that note.

**Theorem.** For every \(N\ge5\) the oriented order at the large
singleton is even. For \(C\ge H\) the order at the small singleton is
odd. Consequently if \(N\equiv2\bmod4\) and \(C\ge H\), this one wall
surjects on the entire two-primary part of the central translation
total. Indeed \(g\) is then even and \(v_2(g)=1\). This uses no
assertion about packet signs. The proof below also gives a finite
partition recurrence for the **integers** \(\delta_{a,b}\) in the
two-end theorem, hence both oriented integers in that range.

We use [Dimca–Papadima, Theorem 1](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n2-p03.pdf)
for polar degrees and [Parusiński–Pragacz, Theorem 0.2](https://arxiv.org/pdf/math/9801102)
for hypersurface classes. The application to these polynomials,
the collision recursion and the central consequence are project
deductions. All Euler characteristics of constructible sets use
compact supports.

## Collision strata

Take \(a,b\ge1\), \(m=a+b\), variables labeled in two colors \(P,Q\),
and the homogeneous polynomials
\[
 R=\prod_{i\in P,j\in Q}(u_i-u_j),\qquad
 S=R\sum_{i\in P}\frac{1}{\prod_{j\ne i}(u_i-u_j)}
\]
on \(V=\mathbb C^m/\mathbb C{\bf1}\). Use their projectivization
in dimension \(n=m-2\), with \(e=\deg S=(a-1)(b-1)\).
Let \(\pi\) range over set partitions into \(p\ge2\) blocks.
Equality of variables **exactly** within blocks gives an open stratum
of its linear closure \(\mathbb P^{p-2}\). Its Euler characteristic is
\(w_p=(-1)^{p-2}(p-2)!\), by fixing two distinct values to zero and one
and successively avoiding the previous values.

Call a block mixed when it uses both colors. For each mixed block \(i\),
use its own \(R_i,S_i\) in its centered variables, and put
\[
 (a_i,b_i)=(\#P_i,\#Q_i),\quad r_i=a_i b_i,\quad
 d_i=a_i+b_i-1,\quad e_i=r_i-d_i .
\]
Let \(k\) be the number of mixed blocks.

* For \(k=0\) all zeros of \(S\) are smooth. Indeed the rational sum
  is the top coefficient of the Hermite interpolant with data one on
  \(P\) and zero on \(Q\), constant to the specified multiplicities.
  At a zero the interpolant has degree at most \(m-2\). Vanishing of
  its top-coefficient derivatives would give one additional order of
  contact at every node by the duplicated-node divided difference.
  The derivative of this interpolant would vanish to total order
  at least \(m\), forcing a constant, whereas both colors occur.
  This tests every derivative by translation invariance and homogeneity.
* For \(k\ge1\) the transverse analytic form, up to a unit, is
\[
                     P_\pi=\sum_{i=1}^k S_i\prod_{j\ne i}R_j .       \tag{1}
\]
  Indeed the [analytic coordinate reduction](A_STRICT_LIFT_ENDS.md)
  used for formula (7) there applies. In the reciprocal products,
  all factors outside a cluster are units depending on the varying
  center and one variable in that cluster. The coefficient difference
  of the two colors is one and contributions of pure blocks are
  regular divided differences. Apply the same interpolation change
  to mixed blocks. Translation and projective scaling are removed
  by pinning one representative in each of two distinct blocks.
  All centered variables are thereby retained.
* If \(k=1,e_1=0\), the result is a nonzero constant. In every other
  mixed case the stratum lies in the zero set. Formula (1) is weighted
  homogeneous with weights \(1/d_i\) on variables of block \(i\),
  of positive degree \(\sum_i r_i/d_i-1\). A unit can be removed by
  simultaneous weighted scaling using its local analytic root. Thus
  even the function germ is independent of remaining center coordinates.

In particular singularities are supported on collision strata, and
the polynomial of positive degree is reduced. A codimension-one
collision is a single mixed pair with \(e_1=0\), or has no mixed
block, and so gives no singular component.

## Euler recurrence

Compute the following for increasing \(a+b\).
\[
 \begin{split}
 U_{a,b}&=\chi(\mathbb P V\setminus\{S=0\}),\\
 B_{a,b}&=\chi(\mathbb P V\setminus\{SR=0\}),\\
 A_{a,b}&=\chi(\mathbb P V\setminus\{R=0\}).
 \end{split}
\]
Here \(A_{a,b}\) is a **projective** Euler characteristic, distinct
from the chamber counts of the two-end note. The elementary rules are
\[
          A_{a,b}=\sum_{k=0}w_p,\qquad
          B_{a,b}=U_{a,b}-\sum_{k=1,\ e_1=0} w_p,                  \tag{2}
\]
summing over partitions. For \(e=0\) use \(U=n+1,\ \delta=0\).

Define \(\nu_\pi\) as zero if \(k=0\) or if \(k=1,e_1=0\).
Otherwise it is the Euler characteristic of the local Milnor fiber
minus one. The rule is
\[
 \begin{array}{ll}
  k=1:\quad & \nu_\pi+1=e_1 U_{a_1,b_1},\\[2mm]
  k\ge2:\quad &
  \displaystyle \nu_\pi+1=
    (-1)^{k-1}\Big(\prod_i d_i\Big)
       \Big(\sum_i r_i/d_i-1\Big)\prod_i B_{a_i,b_i}
    +{\bf1}_{k=2}\!\sum_{\substack{i:e_i=0\\j\ne i}} r_j A_{a_j,b_j}.
 \end{array}                                                      \tag{3}
\]
All mixed blocks are smaller than \(m\), since \(p\ge2\).

By positive weighted homogeneity use \(P_\pi=1\) in the full normal
space to compute the local Euler characteristic. For example scale
by the positive weights to identify local fibers with expanding
truncations of this level. For integral weights \(w_j\) and a common
multiple \(L\), the weighted radius \(\sum |x_j|^{2L/w_j}\) is proper
and increasing along positive scaling. Its levels are transverse
to the weighted central strata off zero. One may also use ordinary
balls after weighting, since the positive radial field has positive
pairing with both outward normals. Large truncations of the smooth
unit level stabilize by semialgebraic triviality. For a single block
of positive degree the level covers its projective complement with
degree \(e_1\).

For several blocks first take all offset vectors nonzero and fix
their projective classes. The equation in their \(k\) scaling variables
is a sum of at most \(k\) monomials equal to one. Fewer than \(k\)
nonzero terms give zero Euler characteristic since a positive-dimensional
subtorus acts freely. All terms are nonzero precisely over the product
of the \(B\)-loci. The exponent matrix has rows
\((r_1,\ldots,r_k)-d_i{\bf e}_i\), hence absolute determinant
\((\prod d_i)(\sum r_i/d_i-1)\). The torus isogeny with this matrix
multiplies Euler characteristic by its degree. In the image torus
the sum-one hyperplane has Euler characteristic \((-1)^{k-1}\)
by inclusion-exclusion. This sign is necessary already for two blocks
of size two.

If an offset vector is zero, exactly one can be zero, say \(i\),
and \(e_i=0\) is necessary. Only one monomial can survive, so the
Euler characteristic vanishes unless \(k=2\). In that case there
are \(r_j\) scalings over each allowable projective point of the
other block. This proves (3).

## Passing to the projective and polar counts

Let \(e>0\) and write \(C_h(e)=(1-(1-e)^{h+1})/e\) for \(h\ge0\),
with \(C_{-1}=0\). Use the signed Stirling numbers of the first
kind \(s(p,j)\), the coefficients of the falling factorial.
Then
\[
 \begin{split}
 U_{a,b}&=C_n(e)+
        \sum_\pi\nu_\pi\sum_{j=2}^p s(p,j) C_{j-2}(e),\\
 \delta_{a,b}&=(e-1)^n+(-1)^n
        \sum_\pi\nu_\pi\sum_{j=2}^p s(p,j) (1-e)^{j-2}.
 \end{split}                                                       \tag{4}
\]
As usual \(0^0=1\).

For clarity the signs in (4) can be tracked directly by the
Parusiński–Pragacz formula. On the hypersurface of degree \(e\), the
local Milnor-fiber Euler characteristic minus one defines a constructible
function \(\nu\), extended by zero off it. The theorem, canceling
the common sign on the Milnor class and on the constructible function,
gives
\[
     c_F-c_{\rm SM}=c(\mathcal O(e))^{-1}\cap c_{\rm SM}(\nu)
\]
after pushforward to projective space. The integral of \(c_F\)
is the Euler characteristic of a smooth hypersurface of degree \(e\).
Its complement has characteristic \(C_n(e)\) by adjunction. Thus
the actual complement has characteristic \(C_n(e)\) **plus** the
integral of the right side. An indicator of a closed linear subspace
of dimension \(h\) contributes \(C_h(e)\), by integrating
\((1+u)^{h+1}/(1+eu)\) in top degree. On an open collision stratum
with \(p\) blocks use inclusion-exclusion over coarsenings, yielding
\(s(p,j)\) times the contribution in dimension \(j-2\). Indeed grouping
the ordinary partition-lattice Möbius coefficients by the number of
parts amounts to counting permutations by cycles with sign. The
one-block closure is empty after projectivization. This proves the
first identity.

Intersect with a general hyperplane. At the mixed strata it is
transverse in the free parameters, so (1) and the Milnor fibers
are unchanged. At smooth points ordinary transversality suffices.
Thus \(C_h(e)\) is replaced by \(C_{h-1}(e)\) throughout.
Dimca–Papadima gives \((-1)^n\delta\) as the difference of the
two complement characteristics. Since \(C_h-C_{h-1}=(1-e)^h\),
the second identity follows. This argument counts the singular
corrections even when several clusters move independently.

## Parity by independent color reversals

For the large singleton sum over all unordered two-colorings of the
\(m\) labeled letters. The summand is \((e-1)\delta_{a,b}\).
Singleton color classes contribute zero. A term of positive degree
can contribute modulo two only if \(e\) is even. In that case (4)
becomes
\[
        \delta_{a,b}\equiv 1+\sum_\pi\nu_\pi
                     \sum_{j=2}^p s(p,j)\pmod2 .                  \tag{5}
\]
In particular the coefficient at each partition is independent
of the color sizes.

Suppose first that \(m\) is odd. All two-colorings have even \(e\).
There are \(2^{m-1}-1-m\) unordered two-colorings after discarding
the monochromatic and singleton cases, an even number. In the
corrections of (5) we can include the discarded cases with weight
\(\nu_\pi=0\). For a fixed partition, reverse the colors separately
in each block. This leaves the local data in (3) unchanged, and on
unordered colorings its orbits have \(2^{p-1}\) members. All correction
sums vanish modulo two.

For even \(m\), \(e\) is even exactly for two odd color sizes.
The constant term again contributes zero, since there are
\(2^{m-2}-m\) such colorings after removing singleton cases. In any
partition with \(p\ge3\), even after imposing odd color sizes,
the block reversals preserving that constraint have orbits of size
at least \(2^{p-2}\) on unordered colorings. With two blocks of even
sizes the same cancellation holds. It remains to consider two odd
blocks, whose coefficient in (5) is one.

For those blocks fix the unordered internal coloring of each,
allowing a pure block. There is a unique relative choice of colors
giving odd global sizes, up to total reversal. With exactly one
mixed block, (3) is odd for \(\nu_\pi\) unless that block has a
singleton color. With two mixed blocks both \(r_i\) and \(d_i\)
are even, so \(r_1d_2+r_2d_1-d_1d_2\) and the extra terms in (3)
are even, giving odd \(\nu_\pi\). Thus all internal choices have
odd weight except the all-pure case and the cases with just one
mixed block having a singleton color. For an odd block of size
\(l>1\) there are \(l\) internal singleton choices. The total
number of internal choices is \(2^{m-2}\), even. Hence this
partition contributes odd parity precisely if both blocks have
size at least three. There are \(2^{m-2}-m\) such unordered
partitions, again even. This proves \(E_-\) even.

For the small singleton each graph coefficient is odd. Indeed a
connected bipartite graph has two proper two-colorings, so evaluate
its chromatic polynomial at two modulo four. Thus the parity is the
number of unordered partitions with \(ab\) even. It is \(2^{m-1}-1\)
for odd \(m\), \(2^{m-2}-1\) for even \(m\). Both are odd. At equality
\(C=H\), only even \(a\) could contribute to the correction (9)
of the two-end theorem. For even \(m\), \(\binom{m}{a+1}\) is then
even. For odd \(m\), \(b=m-a-1\) is positive even, and (10) gives
\(D_{a,b}\) even when \(b>2\). Indeed all chamber counts there are odd, and the
possible terms have \(j\) even and height of parity \(j/2\).
Their sum modulo two is \(\sum_{j\ {\rm even}}\binom bj j/2
=b2^{b-3}\) for \(b>2\).
For \(b=2\) the degree is odd. Its coefficient contains
\(\binom m2\), even because equality forces
\(d=(N^2-5N+2)/2\), which for even \(d,N\) requires
\(N\equiv2\bmod4\) and hence \(m\equiv1\bmod4\).
This proves \(E_+\) odd and finishes the claim about (1) in
the two-end note.

## Independent controls

The [integer checker](tools/check_a_strict_lift_polar.py) groups
labeled partitions by their number of parts and mixed profiles.
The [two-end checks](tools/check_a_strict_lift_ends.py) instead
use actual Schur polynomials and angular inversions in characteristic
zero. A further independent control of the recursion is the cubic
with \((a,b)=(4,2)\). Translate the two last variables to \(\pm z\);
the four remaining ones are \(p_i\). Its equation up to sign is
\[
                  e_3(p)+z^2e_1(p)=0 .
\]
Its projective singularities are ten nodes. At \(z\ne0\) the sum
of the \(p_i\) vanishes and their squares agree by the four derivatives.
Taking \(z=1\) gives two \(+1\) and two \(-1\), in six ways.
At \(z=0\), the four equations \(e_2(p_{\ne i})=0\) give \(e_2=0\)
by summing, then \(p_i(p_i-e_1)=0\), giving the four coordinate
points. The affine Hessians are invertible at both representatives
as verified by the checker. The ordinary isolated-singularity
formula now gives \(2^4-10=6\) independently. For the original
quadratic \((3,2)\) it gives one.

An initial trial of the recurrence without the Euler sign of the
sum-one torus failed even the linear \((2,2)\) test. Two mixed
pairs give the local linear equation \(z_1+z_2=1\) after rescaling.
The open torus part contributes minus one and the two axes contribute
two. This yields the required Milnor characteristic one, which is
the sign convention retained in (3).
