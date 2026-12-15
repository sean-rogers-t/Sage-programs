# Which other folds could occur in the F4 vertex degeneration?

## A uniform exclusion at the exact height

Use the [F4 classification](F4_CLASSIFICATION_SESSION.md) on the
actual torus, the logarithmic derivative \(D\), \(\Phi=\chi_\lambda\)
and \(F=D\Phi\). Use ordinary Dynkin support \(S\) and
\(\lambda=\sum a_j\alpha_j\) in simple roots. Set
\(A=\sum_{j\in S}a_j\). In this note **at least two labels are
positive**. The arguments are project deductions from the first
layer of the [mixed geometry proof](F4_MIXED_GEOMETRY.md),
the [path calculation](WALL_DET_NEWTON.md) and highest weight
theory.

**Theorem.** Follow a general fold of the first positive layer,
lifted to a fold of the full map with target of pole order \(A\)
and leading line \(\lambda\). If the full map has a second
critical point over a general value of this branch, every
such competitor has **strictly larger** monomial pole height.
Consequently it must approach a singular zero of the leading
proper face of the character, in angular dimension two or three.
No exceptional highest weights are left in the equal-height
test. In particular whenever all these faces are smooth at
their zeros the generic branch has just one fold.

This is a strengthening of the residue calculation. A residue
zero on an unselected sheet does not exclude that sheet. Here
we exclude all competitors of equal or smaller height, including
ones whose residue could have vanished. The statement by itself
does not eliminate higher poles. For finite-exception results
with different hypotheses see the
[earlier single-fold theorem](FINITE_EXCEPTION_MONODROMY.md).

## 1. Normal directions on the leading branch

Use \(x_i=t^{-\alpha_i}=\epsilon^{\ell_i}z_i\), with \(\ell\)
the active indicator. The normalized character has first layer
\(1+\epsilon U+\cdots\) after the highest monomial. Denote the
exponent column of \(\lambda\) by \(a\), the log Hessian of
\(U\) by \(M\), and set \(v=M^{-1}a\). The leading critical
equation on this open is \(a^t v=0\). The leading conormal
is **general in** \(\ker\lambda\) projectively. Here is the
additional differential check.

At the identity angular point with nonzero masses chosen in
§2 of the mixed geometry proof, use the centered active and
angular letters there. The derivative of \(v\) is
\(-M^{-1}D^3 U(v,-,-)\). In the active positions the last
matrix has diagonal entries \(a_j>0\). The mixed block vanishes
by angular stationarity. The angular block is
\(\sum_{j\in S}a_j D^2\log P_j(1)\), positive definite since
the attachment differences together span. Thus the map to
\(v\) has invertible differential, and the restriction
\(a^t v=0\) maps dominantly to that hyperplane. Simultaneous
active scaling rescales \(v\) inversely and allows any radial
level. For \(23,123,234,1234\), in the unimodular coordinates
of §7 there, \(v_i=b_i/z_i\) directly. These checks give
projective dominance on each radial component used in the
argument.

Write the moving target and common normal as
\[
 y=\epsilon^{-A}(\lambda+\epsilon Y(\epsilon)),\qquad
 v(\epsilon)\longrightarrow v_0\in\ker\lambda,
 \qquad Y(0)\cdot v_0\ne0 .
\]
Changing the sign convention on transverse coordinates has no
effect. The pairing condition follows from \((DU)^t v=A\).
Differentiating the target along the branch gives
\[
 v(\epsilon)\cdot y
       \sim \epsilon^{1-A}\,v_0\cdot Y(0)/A.                 \tag{1}
\]
On a general lifted germ every other critical inverse also
annihilates this normal under \(DF\). Indeed the branch is
nonconical and there is no escape at a general finite value.
The generic ramification is divisorial, with separable restriction
onto the smooth branch. Symmetry of the log Hessian identifies
the conormal with its kernel. Subsequent specialization along
the germ allows Puiseux expansions, with negative orders allowed.

## 2. A cost inequality for every letter

Move the competing order vector to a Weyl chamber. Call its
nonnegative simple gap orders \(c_j\), its height
\(h=\sum a_j c_j\), and the transformed leading target \(\lambda'\).
The latter is a Weyl translate of \(\lambda\), whereas the dominant
vertex used to define \(a\) is unchanged. The pole of the target
forces \(h\ge A\). At larger height the exposed gradient must
vanish, and pairing with the order vector shows the face value
vanishes as well, since its height is positive. A monomial and
a simple edge string have no such zero.

Suppose \(h=A\). Put \(f=t^{-\lambda}v(\epsilon)\cdot F\),
transporting the normal in the same frame and keeping it fixed
under torus differentiation. This is polynomial in the lowering
letters with bounded coefficients. Its order is one by (1).
Stationarity gives \(x_j\partial_{x_j} f=a_j f\). Every deficit
containing \(j\) includes a path to an active position.
Therefore
\[
 d_j(c)=\min_{i\in S}\sum_{k\in[i,j]}c_k\le1
                 \qquad(1\le j\le4),                         \tag{2}
\]
where the path includes both endpoints. The conclusion uses the
nonzero right side even if leading monomials cancel. Merely using
\(c_j\le1\) would lose information on the inactive nodes.

A face attaining the height has angular support given by the
zero-cost subdiagram with all its components disjoint from
\(S\) removed. Its character is the corresponding Levi character
times a monomial. We first handle the single-vertex possibility.

## 3. The monomial case

All active costs are strictly positive. The leading vertex
has direction \(\lambda'\), so \(\lambda'=\pm\lambda\) by
length. Full inversion, with the corresponding sign change
of target, accounts for the opposite chart. If the smallest
active cost \(p\) is less than one, the first projected
correction of order \(p\) must vanish. It comes from precisely
the active-cost-one terms attached to positions of cost \(p\),
retaining only zero-cost inactive letters. Their deficits omit
at least one position, since otherwise all active costs are
\(p\), all inactive costs are zero and \(h=pA\). Thus the
projection can vanish only if the full gradient of the
deficit sum is zero. In particular **each** retained attachment
value is zero by looking at its own active coordinate.

Recall the [attachment list](F4_MIXED_GEOMETRY.md), §1.
If there is no positive inactive cost then \(h=A\) and (2)
force all active costs one. With a positive inactive cost the
retained angular polynomials are exposed faces of the listed
attachments, including their possible monomial translations.
At a zero, translating an attachment by a monomial changes
its differential only by a nonzero scalar.

* For \(23,123,234,1234\), (2) on an inactive end bounds
  the sum of its cost and that of its neighbor by one. The
  neighbor has twice the simple coefficient of the end, so
  any positive cost on that end already gives \(h<A\).
* On \(12,34\) the constant attachment cannot vanish.
  The other attachment has a proper exposed face of a
  degree-one or degree-two complete homogeneous polynomial
  in three letters. All its zeros on that face are simple
  since edges are ordinary strings.
* On \(124,134\) a positive angular cost leaves only monomials.
  On \(14\) the square and diamond of \(1+TC,T+C\) have
  alternating edge directions. A nonzero angular order leaves
  at most one nonmonomial face and its zeros are simple.
* On \(13,24\) the common inactive letter gives \(T=u+u^{-1}\)
  and the terminal inactive letter gives \(C=w+w^{-1}\).
  If the former has nonzero cost the first attachment is
  monomial, and the second is a monomial times at most a simple
  \(C\) string. Otherwise the terminal cost is positive.
  The two available polynomials are then \(T,T\) on \(13\)
  or \(T,T^2-1\) on \(24\), up to monomials. All zeros are
  simple. Cancellation requires two equal active orders \(p\)
  and a common zero, only possible on \(13\). But the terminal
  cost is at most \(1-p\) by (2), and its coefficient \(a_4\)
  is strictly less than \(a_1+a_3\), so \(h<A\).

A sole simple attachment zero cannot kill the angular gradient.
Consequently every active cost is one and all inactive costs
are zero. These are exactly the two vertex charts. By the
separation of the leading critical points on **all** radial
slices in §§2–3 and 7 of the mixed geometry proof, the only
possible leading point is the selected one. The critical map
is a local embedding at that ordinary fold and stays so in the
scaled family. A second inverse tending there is impossible.

## 4. Small list of possible nonmonomial faces

Here some active cost is zero. For each \(j\) select a path
achieving (2) and impose its interval sum bound. Keep all
zero costs fixed. This is a bounded polytope with vertices
in \(\{0,1\}^4\). In prefix sums each inequality is a bound
on a difference by an integer. At a vertex the graph of
tight differences must connect all prefix sums to the initial
zero or one component could be translated. Thus all prefix
sums are integral. Each coordinate is between zero and one.

Maximize \(h\) on this polytope. There is a vertex of objective
at least \(A\). Write \(J\) for its set of ones. The original
zero subdiagram is contained in the complement of \(J\).
Require (2), at least one missing active position and
\(\sum_{j\in J}a_j\ge A\) for **some** positive labels on the
support. The full table is
\[
\begin{array}{c|l}
 S& J\\ \hline
 12&13\\
 13&23,\ 124\\
 14&12,\ 3,\ 13,\ 23,\ 24,\ 34\\
 24&13,\ 23,\ 34,\ 134\\
 34&\varnothing\ \text{(no choices)}\\
 124&23,\ 123,\ 134\\
 134&234
\end{array}
\]
There are no choices on the four supports in the first bullet
of §3. The entries follow by testing the fifteen nonempty sets:
the linear form in the active labels must have a positive
coefficient or be identically zero. This is a list of possible
supersets of zero diagrams. It does not round the actual
valuation vector.

Consequently every nonmonomial leading face is a string, a
product of two strings, a complete homogeneous A2 character
in three defining or dual letters, or the product of such
an A2 row with a string. An A2 row occurs only on \(14,24\).
The opposite root-plane A2 is perpendicular to the whole
retained A2. Directly in the Euclidean model the roots in the
orthogonal complement of \(12\) are a short A2, and those
perpendicular to \(34\) a long A2. A Weyl translate of these
two weights cannot lie in the retained A2 plane: the roots
perpendicular to the dominant weight form only B2 or
\(\mathrm A_1^2\), with no A2 subsystem.

## 5. Curvature at a nonmonomial leading face

Denote the full face polynomial including its translation by \(P\).
At the limiting units \(DP\) is a nonzero multiple of \(\lambda'\).
The value \(P\) cannot vanish. At a zero the gradient of a product
would come from a single vanishing factor, so its direction would
be a root or lie in the A2 plane of §4. No mixed dominant weight
is proportional to a root (the dominant roots lie on the outer
rays). The A2 possibility was excluded there as well.

It follows by pairing with the growth vector \(c\) that
\[
 D\log P=\tau=\frac{A}{c\cdot\lambda'}\lambda',
            \qquad |A/(c\cdot\lambda')|\ge1.                  \tag{3}
\]
Here \(c\) is rational and the inequality follows from the
Weyl orbit bound and central symmetry. The logarithmic Hessian
of \(\log P\) kills the limiting normal \(v_0\), in the
transformed frame, since \(D^2 P\) does and
\(\lambda'(v_0)=0\). The projection of this normal onto the
angular space is general by §1 and \(c\cdot\lambda'\ne0\).
One can use a fixed valuation throughout a generic competing
family by working at the generic point in Puiseux series over
the algebraic closure of its parameter field.

### String

In a single string variable put \(S(x)=1+\cdots+x^{N-1}\),
\(N>1\). At the angular point \(g=D_x\log S\) is rational
by (3). A general normal cannot be killed unless \(D_xg=0\).
There is no such point at \(x=1\), by positive variance.
Else put \(L=x/(1-x)\), \(M=N x^N/(1-x^N)\). We have
\[
      L-M=g,\qquad L(L+1)=M(M+N).
\]
Substitution gives \((2g+1-N)M=-g(g+1)\), with nonzero
linear coefficient, so \(x\) is rational. But
\((S D_x^2 S-(D_x S)^2)/x\) is monic integral with constant
one by the two extreme pairs of exponents. The only remaining
possibility is \(-1\), where either \(S=0\) or the two sides
of the curvature equality are \(-1/4,-N^2/4\).
A single string factor thus excludes every case containing one.

### Complete homogeneous A2 row

Let \(P\) be the translated row \(h_m(X_1,X_2,X_3)\) with
\(m\ge1\). Use dual letters if necessary. Prescribe the three
values
\[
        \eta_i=X_i\partial_i\log h_m,\qquad \sum_i\eta_i=m .
\]
Their differences are the angular coroot pairings of (3),
up to ordering and possibly sign. In particular all are
rational, and distinct values differ by at least one in
absolute value. We will use both facts.

First the point of the projective angular torus \(X\) is
confined to a finite set. Indeed a curve of such critical points
would make \(X^{-\eta} h_m\) constant \(b\ne0\) there on an
isogeny clearing denominators. Thus \(h_m-bX^\eta\) would have
a repeated nonunit factor, since its value and its first
derivatives vanish on the curve in dimension two. The exponent
\(\eta\) lies outside the triangle or is a vertex. In the original
weight space \(\tau\) is in the affine span of this face and
has norm at least \(\|\lambda\|\) by (3). Equality with that
bound inside the polytope is possible only at a vertex by
strict convexity of the Euclidean ball.

For completeness, if the exponent is outside or a vertex whose
coefficient does not cancel, all edges avoiding that vertex
are unchanged simple strings. Along this connected chain the
exposed vertex of a repeated summand would have to stay constant:
otherwise some edge would have a repeated factor. There are
opposite generic directions exposing vertices on the chain,
since the normal cone of the one removed vertex is pointed
in dimension two. A positive-dimensional summand cannot
have the same vertex in those directions. If a vertex cancels,
the remaining support is the triangle truncated by one step,
again with simple edge strings (for \(m=1\) just a binomial).
Finite isogenies preserve simplicity of the strings. This
proves finiteness, following the
[nonmonomial argument](ONE_WALL_SINGLE_FOLD.md).

We therefore have a **fixed** angular point at which the log
Hessian kills a general angular vector. It vanishes as a whole,
including the common scalar direction by homogeneity.
Write \(f=h_m(X)\ne0\). For \(i\ne j\) this gives
\[
 f_i=f\eta_i/X_i,\qquad f_{ij}=f\eta_i\eta_j/(X_iX_j),\qquad
 f_{ii}=f\eta_i(\eta_i-1)/X_i^2 .
\]
The generating function gives
\((X_i-X_j)f_{ij}=f_i-f_j\), hence
\[
           \eta_j(1+\eta_i)X_i=\eta_i(1+\eta_j)X_j .
\]
No \(\eta_i\) is zero or \(-1\) since that would force
the same for all. Rescaling the letters, put
\(X_i=\eta_i/(1+\eta_i)\). They are real. If two \(\eta_i\)
were equal, the letters there would coincide and
\(f_{ii}=2f_{ij}\) by the generating function, giving
\(\eta_i=0\) or \(-1\). Thus all three are distinct.

Put \(g=h_{m+1}\). Differentiating the generating function gives
\(g_i=f+X_i f_i=f_i\) at this point. Moreover
\[
         g_{ij}=\frac{f}{(1-X_i)(1-X_j)}
                      \quad\text{for all }i,j,
\]
including the diagonal by \(g_{ii}=2f_i+X_i f_{ii}\).
We use the elementary real identity
\[
 h_j(X)=\frac{(j+2)!}{j!}\int_{\Delta_2}
                 \left(\sum t_i X_i\right)^j\,dt_1dt_2,
 \quad t_3=1-t_1-t_2,\quad
 \Delta_2=\{t_i\ge0,\ \sum t_i=1\}.
\]
This follows by the multinomial theorem and the simplex
integral. Thus at real nonzero \(X\), an odd row has strictly
positive first partials and an even row of positive degree
has strictly positive value and positive definite ordinary
Hessian.

If \(m\) is odd, the ordinary Hessian of \(g\) would have
rank one, a contradiction. For even \(m\), \(f>0\) and
\(g_i=f(1+\eta_i)>0\), so every \(\eta_i>-1\).
Because their gaps are at least one, at least two are positive.
Yet the ordinary Hessian of \(f\), after diagonal congruence
by \(X_i\) and division by \(f\), is
\(\eta\eta^t-\operatorname{diag}(\eta)\).
It is negative on a nonzero vector supported on two positive
entries and perpendicular to \(\eta\). This is again impossible.
The theorem follows.

## Checks and limitation

The [exact check](tools/check_f4_height_reduction.py) enumerates
the interval vertices, verifies the possible zero diagrams and
orthogonal roots from Cartan data, and checks the simplex and
Hessian identities by generating functions. The three-variable
argument also applies to any complete homogeneous row with
rational prescribed log gradient and gaps of size at least one
between distinct entries. Indeed an interior exponent leaves all
edges intact and one in an open edge changes only that edge,
so the unmodified connected chain still forces a repeated
summand to be constant. The size hypothesis entered only in
the even-degree case.

The remaining higher-height possibility requires singular
proper faces. In that case the order of \(f\) in §2 is
\(1+h-A\) and the path bounds become \(d_j(c)\le1+h-A\).
Using the equal-height table in that range would be invalid.
This is why the symmetric-group theorem uses the orbital
residues even after the stronger exclusion above.
