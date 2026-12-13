# The first loss of F4 inverse monodromy under a change of curve

## 1. An absolute threshold and an exact test for each list

Use any fixed nonempty finite list of distinct nonzero irreducible
highest weights of F4. Work on a **general affine line**
\(y=a+s b\) of the complex ordered Cartan, with trace normalization.
General means in a dense open for that list. Write \(L/\mathbb C(s)\)
for the joint splitting field on the actual inverse points. Then
\[
                      \operatorname{Gal}(L/\mathbb C(s))
                            =\prod_i S_{N_i}.
\]
This follows from [the classification](F4_CLASSIFICATION_SESSION.md)
and [the line argument](F4_CLASSIFICATION_AUDIT.md), §21.

**Theorem (project deduction).** Every nonconstant substitution
by a smooth complete connected complex curve of genus at most
**96** preserves this entire direct product, without any bound
on the degree of the substitution. The first possible loss at
genus 97 occurs exactly for lists containing the 26-dimensional
representation \(V_{\omega_4}\). At that genus a loss amounts to
adjoining one actual inverse of that representation. The group
there is a point stabilizer in \(S_{96}\) times every other
factor, up to conjugacy.

More precisely, there are only two candidate curves per
representation for the *exact* smallest genus of a proper
intermediate extension of the base.

1. Choose a single inverse point. The resulting degree \(N_i\)
   curve has genus \(g_i\).
2. Retain the sign of the permutation. The resulting double
   cover has genus \(h_i\).

Take smooth projective normalizations in both definitions. The
minimum is exactly \(\min_i\{g_i,h_i\}\), and **only** the
listed curves attaining it occur at that minimum, allowing
conjugate choices. A change of curve of that genus loses
monodromy precisely when its function field is one of those
fields over the base. We give formulas for the two tests below.
There is no claim that every nonfinite map has the same winner.

The question is about extensions of a geometric function field
in one variable. There is no assertion here about the Galois
group at every numerical value, nor about special lines through
zero, a Weyl marking or a change in the target dimension.

## 2. A degree gap at the smallest map

We need
\[
             N_{\omega_4}=96,\qquad N_\lambda\ge120
                              \quad(\lambda\ne0,\omega_4).
                                                               \tag{1}
\]
For the first equality use [the minimal degree proof](F4_MINIMAL_DEGREE.md).
Here is a direct lower bound for the rest. Use the character
lattice, which is the F4 root lattice, and the Newton polytope
\(\operatorname{conv}(W\lambda)\). For each facet let \(e\)
be its outward primitive normal and \(a>0\) its height.
The angular torus uses the full lattice perpendicular to \(e\).
In a splitting with one radial character and three angular
letters, the leading log gradient is
\[
             z^a (aP, DP),
\]
where \(P\) is the angular Laurent polynomial in this frame.
On its nonzero set the angular problem for a generic target
direction is \(D\log P\) prescribed. Write \(b_e\) for its
degree. Adding a linear constant to this log gradient by a
monomial change makes no difference. At the positive identity
its derivative is the covariance of the exponents with
positive masses and is nonsingular since the facet has
dimension three. Hence \(b_e\ge1\).

Each general angular solution gives \(a\) distinct leading radial
values and all lift by the implicit function theorem on a
Puiseux disc of targets with a general leading direction and
simple pole. Indeed the angular derivative is invertible and
the remaining radial equation has nonzero derivative. Distinct
facets have different valuation directions and these lifts
are disjoint. Consequently \(N\ge\sum_e a b_e\).
This is a lower bound even in the presence of additional
solutions from singular faces.

Except for weights supported just at one end, both end omissions
give facets. Deleting either end leaves a connected rank-three
diagram meeting the support, whose orbit of the retained weight
has full affine span there. Each normal orbit has 24 elements.
The corresponding heights satisfy
\[
       a_1+a_4=4d_1+7d_2+5d_3+3d_4\ge5
\]
by the inverse Cartan matrix. This proves (1) in these cases.

For \(d\omega_4\) the C3 facet has height \(d\), and for
\(d\omega_1\) the B3 facet has height \(2d\).
Their angular polynomials up to monomials are respectively
the degree \(d\) coefficients of
\[
       \prod_{j=1}^3(1-X_j t+t^2)^{-1},\qquad
       (1+t)\prod_{j=1}^3(1-X_j t+t^2)^{-1},
                      \qquad X_j=x_j+x_j^{-1}.
\]
These are the symmetric powers of the symplectic vector
representation and the trace-free symmetric powers of the
odd orthogonal vector representation. In Euclidean F4 coordinates
the C3 normal is \(e_1+e_2\). The three vectors
\((e_1-e_2)/2,(e_3+e_4)/2,(e_3-e_4)/2\) identify the perpendicular
lattice with the integer triples of even sum. Consequently the
\(x\)-torus here has to be divided by simultaneous sign.
For the B3 normal \(2e_1\) the angular lattice is exactly
\(\mathbb Z e_2+\mathbb Z e_3+\mathbb Z e_4\), with no sign
identification. Both statements follow by intersecting
\(\mathbb Z^4+\mathbb Z(1/2,1/2,1/2,1/2)\) with the
perpendicular hyperplane. The radial heights quoted above
are in the primitive lattice.

In both cases \(b_e\ge4\). Take \(x=(1,1,1)\) and the three
permutations of \((1,1,-1)\). They have distinct images even
after the C3 identification. The character coefficient is
nonzero at each. At mixed signs the first series becomes
\((1-t)^{-2}(1-t^2)^{-2}\) and the second has an extra
\(1+t\). At each positive letter the partial derivative
in \(X_j\) is nonzero too, since differentiating contributes
\(t/(1-t)^2\) there. Thus each positive letter is locally
forced to stay at 1 by the angular critical equations. For
the possible remaining negative letter the specialization
is a monic polynomial of degree \(d\) in \(X_j\). Its
logarithmic derivative in \(x_j\) is not identically zero.
The stationary point is therefore isolated even when its
Hessian degenerates. An isolated solution of three holomorphic
equations in three variables has positive local multiplicity,
preserved in a sufficiently small neighborhood under generic
small perturbation. Apply this to the angular log gradient,
using one common target value before any translating monomial.
In the C3 frame all monomials have the same parity, so the
log gradient descends up to the same constant. This proves
the lower bound. It gives \(N\ge96d\) on the short end
and \(N\ge192d\) on the long end. This finishes (1).

## 3. Two integers per weight

Suppress the index. Let \(\Delta\) be the degree of the reduced
nonconical branch. For each finite escape hyperplane use the
permutation of a small meridian on a general transverse line,
and at infinity use the permutation on a small punctured disc
of the projective line. Include trivial permutations if needed.
Write \(R\) for the sum of their indices (degree minus number
of cycles, including fixed points) and \(c\) for the number
of these places with odd permutations. The line meets each
hyperplane once, with no two distinct hyperplanes meeting it
at the same parameter. By the [single-fold theorem](F4_SINGLE_FOLD_GUIDE.md)
the \(\Delta\) remaining branch points each contribute index
one to both actions. Thus Riemann–Hurwitz gives
\[
       2g-2=\Delta+R-2N,\qquad 2h-2=\Delta+c-4 .           \tag{2}
\]
This is an exact test with finite algebraic inputs. For example,
on the normalized toric graph in
[the boundary computation](F4_CLASSIFICATION_AUDIT.md), §22,
each visible boundary component \(D\) contributes
\((e_D-1)m_D\) to \(R\). Here \(m_D\) is its degree over the
hyperplane it dominates. For \(c\), sum these contributions
**over each hyperplane separately**, including the infinity
hyperplane, then count odd sums. This counts ramification
on the smooth complete curve even when some inverse points
are missing from the affine fiber. The computation also gives
\[
     4N\le\Delta,\qquad
     c\le\Delta-4N+1 .                                     \tag{3}
\]
Indeed each finite escape hyperplane with odd sign requires
a visible prime with positive contribution to the boundary
correction \(\Delta-4N\), and infinity adds at most one.
The lower bound uses reducedness of proper face polynomials
and the symmetry of the inverse log Hessian at escape.
Counting only the ramification visible on the original torus
would not prove (3).

In particular \(g\ge N+1\), \(h\ge 2N-1\),
and \(2h-2\le 2\Delta-4N-3\).
The alternatives in (2) cannot tie, even across different
weights of the list. In fact \(N,\Delta,R\) are divisible by
24. For \(R\) use the same boundary orbit argument as for
\(N,\Delta\) in the cited proof. The odd finite hyperplanes
occur in Weyl orbits of multiples of 12, since the stabilizer
of a real line has index at most two over the stabilizer
of a nonzero real vector on it. The valuation normals are
integral and hence real. Infinity has even sign, by divisibility
of \(\Delta\) and evenness of the finite hyperplane count,
or directly by the boundary orbits. Consequently
\(g\equiv1\bmod12\) and \(h\equiv-1\bmod6\).
The natural action wins for one weight precisely when
\(R-c<2N-4\). In particular it wins for any map finite on
the torus, since then \(R\le N-1\).

## 4. Why no other curve can win

Put \(G=\prod S_{N_i}\). For a proper subgroup \(H\)
write \(n=[G:H]\). Consider the curve of its cosets.
A strict cover of a curve of genus at least two has strictly
higher genus, so it suffices to detect factorization through
a listed intermediate field or give a strict lower bound.
The nonconical hypersurfaces are pairwise distinct by the
[joint comparison](F4_JOINT_REVIEW.md). A general line misses
their pairwise intersections and all their intersections
with the other covers' escape loci. Thus the \(\Delta_i\)
meridians for entry \(i\) are transpositions supported in
that factor alone.

### If every pure alternating group lies in \(H\)

The quotient is elementary abelian of exponent two. Some
nonempty product of signs is trivial on \(H\). If its support
has at least two indices, its double cover has
\(2g'-2\ge\sum_{i\text{ in support}}\Delta_i-4\).
For the smallest \(\Delta_i\) in that support this is at
least \(2\Delta_i-4>2h_i-2\) by (3).
Otherwise the double cover is exactly a listed sign field.

### If a pure alternating group is missing

Choose such a factor, put \(N=N_i\), \(\Delta=\Delta_i\) and
\(K=H\cap S_N\), using the pure factor. The action of \(S_N\)
on cosets is faithful since \(K\) does not contain \(A_N\)
and every nontrivial normal subgroup of \(S_N\) contains
\(A_N\) here. In particular \(n\ge N\) by orders.
Let \(f\) be the fraction of all transpositions of \(S_N\)
lying in \(K\). It is precisely the fixed fraction of a pure
transposition on \(G/H\), by counting conjugates. Each such
meridian has index \(n(1-f)/2\), so
\[
              2g'-2\ \ge\ n\big(\Delta(1-f)/2-2\big).       \tag{4}
\]

Draw an edge on the \(N\) letters for each transposition
in \(K\). Every connected component is a clique since its
transpositions generate its full symmetric group. Let \(r\)
be the largest component size. It is less than \(N\).
If \(r=N-1\), the projection of \(H\) to this factor
fixes the isolated letter since it normalizes \(K\).
The field then contains the listed one-point field.
In all other cases we show \(g'>h_i\).

* For \(r\le2\), \(f\le1/(N-1)\). Using \(n\ge N\),
  \(N\ge96\) in (4) gives a strict improvement over
  \(2\Delta-4N-3\).
* For \(3\le r\le N-2\) one has \(n\ge2N\).
  Indeed the \(S_N\)-orbit of the base coset has length
  \([S_N:K]\). Since \(K\) permutes the components of size
  \(r\), this index is at least
  \(\binom Nr/\lfloor N/r\rfloor\). For \(3\le r\le N-3\)
  the lower bound is at least \((N-1)(N-2)/2\), and for
  \(r=N-2\) it is \(\binom N2\).
  The greatest possible edge count for \(r\le N-2\)
  is bounded by \(\binom{N-2}2+1\), by combining sizes
  up to the cap \(N-2\). Consequently
  \[
        1-f\ge\frac{4(N-2)}{N(N-1)},\qquad
        2g'-2\ge 4\Delta\frac{N-2}{N-1}-4N>2h_i-2 .
  \]
  Positivity of the coefficient of \(n\) uses (3).

This proves the minimum and equality classification without
enumerating the subgroups of any symmetric group.

## 5. Sharpness and geometric substitutions

For the four fundamental representations the formulas give
the following check.

| Weight | \(N\) | \(\Delta\) | Points over infinity | \(g\) | \(h\) |
|---|---:|---:|---:|---:|---:|
| \(\omega_1\) | 384 | 1536 | 192 | 481 | 767 |
| \(\omega_2\) | 4992 | 21696 | 1536 | 7585 | 10847 |
| \(\omega_3\) | 1128 | 4872 | 528 | 1609 | 2435 |
| \(\omega_4\) | 96 | 384 | 96 | 97 | 191 |

These maps are finite on the torus. Use the
[adjoint line calculation](ADJOINT_ORDERED_SPECIALIZATION.md)
for the first, the [middle-weight audit](F4_FUNDAMENTAL_AUDIT.md)
for the next two and [the minimal map](F4_MINIMAL_DEGREE.md)
for the last. In the minimal case all facets have height
one. The base-point-free finite toric extension has simple
poles along all boundary primes and hence no ramification
over a general point of infinity. This also follows from
the facet-leading equations, whose simple lifts exhaust 96.
Thus \(g_{\omega_4}=97\). Equations (1)–(4) prove the
uniform threshold and its unique source.

Finally a nonconstant map from a smooth complete curve to
the line gives a finite function field \(K'/\mathbb C(s)\).
Embed it in a common algebraic closure. By Galois theory the
group after substitution corresponds to \(L\cap K'\).
If the intersection is nontrivial, the curve maps to its
normalization. By Riemann–Hurwitz its genus is at least
the stated minimum, with equality only for a degree-one map
to a minimizing intermediate curve. Conversely each minimizing
field itself realizes such a substitution and the predicted
subgroup. This gives the sharp assertion, including the case
of substitutions of arbitrary degree.

The group estimates and numerical examples can be replayed
by [the exact checker](tools/check_f4_ordered_genus.py).
The proof uses standard finite-group facts, toric charts and
Riemann–Hurwitz, together with the project results cited above.
It does not assume the original line pullback is proper in
the affine torus.
