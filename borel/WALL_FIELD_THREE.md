# Three E labels including at least one end

**Extension.** The [interior proof](WALL_FIELD_INTERIOR.md) now
covers the other 15 triples, so the conclusion holds for any
three nodes. The [four-label proof](WALL_FIELD_FOUR.md) also
covers any four containing at least two diagram ends. This note
gives the first part of the three-label argument.

## Theorem on genuine inverse points

Take E6, E7 or E8, simply connected over \(\mathbb C\). Choose
any three nodes containing at least one of the three ends of the
Dynkin diagram. Bound the ordinary Dynkin labels off those nodes by
any fixed integer. **Outside a finite set** the irreducible
Springer–Cayley maps of all these highest weights have the full
individual and joint groups of the [large E theorem](PRIMITIVITY_SUFFICES_E.md).
This includes unrestricted relative growth, arbitrary bounded
backgrounds, twists and central lifts. Thus for a single weight the
group permutes all deck orbits symmetrically. E8 and faithful E6
have singletons. In E7 all even-total flips of the pairs are
available, with central pairs on the root lattice and twisted
inversion otherwise. For E6 on the root lattice the central triple
rotations have just the joint norm constraint in that theorem.
These claims hold on the ordered Cartan, simultaneous quotient and
Lie bases.

This is a project deduction for internal review using the published
[trace construction](https://arxiv.org/abs/math/0109066),
[torus formula](https://arxiv.org/abs/1701.01538), the Weyl formula
and the inputs of the cited project arguments. We neither locate
the finite set nor claim that any genuine exception exists. The
new proof handles proportional triples and allows the
[specialization theorem](WALL_FIELD_SPARSE.md) to use these triples
as additional covering directions.

## 1. The precise polynomial claim

Use the weight torus, weight lattice \(P\) and rank \(r\).
Fix \(\sigma\in P\) dominant with support exactly such a triple,
and an **arbitrary** integral dominant background \(\lambda\).
With independent tori \(x,U\) put
\[
 \Psi=
 \frac{\sum_{w\in W}\det(w)x^{w(\lambda+\rho)}U^{w\sigma}}
      {\sum_{w\in W}\det(w)x^{w\rho}}
 =\sum_{v\in W\sigma} f_v(x)U^v,\qquad
 F=D_x\Psi,\qquad M=D_x^2\Psi.
\]
All derivatives are logarithmic, holding \(U\) fixed.
We prove the following three statements.

1. The Laurent determinant \(\det M\) is irreducible up to units
   over \(\mathbb C(x)\).
2. At its general zero \(M\) has corank one and the third
   derivative of \(\Psi\) on the kernel is nonzero.
3. There \(F\) pairs nontrivially with the kernel.

By Sections 2–3 of [the specialization proof](WALL_FIELD_SPARSE.md)
these are exactly what is needed for the theorem. Indeed when
allowing such triples in that proof, the only extra issue is its
triangle argument between different owners. Each covering direction
still contributes to a single owner by irreducibility. Two different
owners still imply disjoint supports, giving the two independent
simple label columns used in that argument. Thus the sparse
direction theorem extends as stated. Its original version confines
failures for our three varying nodes to finitely many rational lines
and finitely many points. Every unbounded one of those lines with
all three labels growing now has just finitely many possible failures
by applying the extension on the line itself. The other lines already
have that property by the two-label theorem.

Write \(I\) for the complementary inactive set. For \(v=w\sigma\),
\(f_v\) is the \(w\)-translate of the full Levi character of
\(\lambda\) on \(I\) divided by
\(\prod_{\beta\in R^+\setminus R_I^+}(1-x^{-\beta})\).
Let \(\tau\) be the \(W_I\)-average of \(\lambda+\rho\).
Exactly its three active labels are positive. As in (1) of the
specialization proof, this is the linear correction at the identity,
and each vertex Hessian is invertible. Thus the determinant has
phase polytope \(r\operatorname{conv}(W\sigma)\).

For the third statement, once irreducibility holds, use adjugate
divisibility. The product \(\operatorname{adj}(M)F\) has phase
polytope contained in that same polytope, so if zero on the
determinant it equals the determinant times a constant vector in
the phases. Multiplying by \(M\) forces all vertex
\(C_v^{-1}G_v\) equal, where \(G_v,C_v\) are the first and second
derivatives divided by their term. This is impossible. Indeed at
\(x=\exp(\epsilon y)\), their coefficients of order two modulo the
line of \(y\) are \(H_v^{-1} w\tau/(N+1)\), where
\(N=|R^+\setminus R_I^+|\) and \(H_v\) is the leading normalized
Hessian of the reciprocal root product on that list translated by
\(w\), as in [the two-label proof](WALL_FIELD_TWO.md). The exact
rank test below shows that comparing the identity to the three
simple active reflections gives an injective differences map on
the three-dimensional plane. This uses only \(\tau\ne0\).

We first treat triples with at least two ends. Section 7 gives the
extension to one end.

## 2. Choosing two paths and retaining a regular term

For each triple the checks below give two pairs linking the three
active nodes. For each pair \(i,j\) the third active node \(k\) is
off its path. Expose its path face as in the
[adjacent](WALL_FIELD_ADJACENT.md) and
[longer path](WALL_FIELD_PATH.md) proofs. Up to translation its
vertices are \(a e_u-b e_v\), \(u\ne v\), where \(a,b>0\) are
the two labels of \(\sigma\), with original index \(1,n\). The
path has \(n-1\) nodes. An index \(uv\) denotes this vertex, with
the common translation restored when needed.

Take a mirror \(x^\alpha=1\), with normal coordinate
\(h=\log x^\alpha\). Label two pole vertices \(P_0,Q_0\) and
additional regular vertices \(R\) as follows.

* For adjacent \(i,j\), orient them as in the checks, and take
  \(\alpha\) an inactive simple neighbor of \(i\) other than \(j\).
  Take \(P_0=23,\ Q_0=32\). The regular vertices are \(12,13\).
  The first-coordinate score is maximal among surviving poles
  exactly at \(P_0,Q_0\), with both regular vertices strictly
  higher by the same gap.
* For a longer path take \(\alpha=e_1-e_n\), its highest root.
  Take \(P_0=12,\ Q_0=(n-1)n,\ R=(n-1)2\). Pole vertices are
  exactly those whose index contains 1 or \(n\). Give the
  coordinates rational scores with \(n-1\) highest, 1 next,
  2 lowest, \(n\) next lowest, the others in between. Choose
  \(a\) times the top gap equal to \(b\) times the bottom gap.
  Then \(P_0,Q_0\) tie as highest poles and \(R\) alone lies
  strictly above them.

Here a pole means a simple pole in \(f_v\). Its occurrence is
decided by the root list, since the Levi numerator is nonzero at
the identity. Use \(A_v\) for the residue in \(h\) at a pole,
or the value at a regular vertex on the mirror. The mirror is
connected since \(\alpha\) is primitive. For coordinates on its
tangent space drop the first path node in the longer case, and
the chosen inactive neighbor in the adjacent case. Keep the other
simple-root log coordinates. Write \(u_k\) for the direction
varying just coordinate \(k\). It exists in both choices.

Multiply the face Hessian by \(h\) and scale its normal row and
column by \(h\). The pole terms limit to \(U^v A_v M_v\), where
\[
        M_v=\begin{pmatrix}2&-g_v^t\\-g_v&D_v+g_vg_v^t\end{pmatrix},
 \qquad g_v=D\log A_v,\quad D_v=D^2\log A_v.
\]
Here and in the rest of the proof \(D\) uses just the tangential
coordinates. Regular terms disappear. After dividing those by
one further \(h\), their leading matrices, with \(U^v A_v\)
removed, have only the bottom block \(D_v+g_vg_v^t\).

The derivatives \(g_v(u_k)=c\) and \(D_v u_k\) are **common to
every displayed vertex**, including the regular ones. To see it,
express \(f_v\) as the alternating numerator over \(w W_I\)
divided by the full alternant at \(\rho\). All differences of
its numerator exponents from \(\lambda+\rho\) are sums of simple
roots off \(k\), since \(w\) uses only the path. Thus the full
\(k\)-derivative divided by the function is common. Taking the
leading coefficient in \(h\) preserves this since \(h\) does
not use the \(k\)-coordinate.

### Which factors have to be joined?

In local formulas abbreviate \(P_0,Q_0\) by \(P,Q\) as indices.
Write \(z\) for the primitive phase coordinate along the chord,
\(U^{Q-P}=z^d\) with \(d\ge1\). On first reducing at the pole and
then taking the chord the normalized determinant becomes
\[
             D_*(u)=\det(M_P+u M_Q),\qquad
                      u=(A_Q/A_P)z^d .
\]
As in the two mirror proofs, **every** phase factor with a
nonpoint polytope on the path face must contribute positive length
here. The same proofs of width preservation apply because the
vertex pole matrices are invertible by their homogeneous limits
below. In the adjacent case every such summand has positive width
comparing coordinates 2 and 3 and retains it in the trapezoid,
whose every nonpoint summand uses the long base. On a longer path
every such summand has positive width comparing by the sum of the
first and last coordinates, and the chord attains both extrema.

There is now an extra exact factor. Put \(l=(c,u_k)\). All pole
matrices have
\[
       M_v l=(c,D_v u_k),\qquad
       l^t M_v l=C=c^2+D_v[k,k],
\]
common and \(C\ne0\) generically. Consequently \(1+u\) divides
\(D_*\). After substituting \(z\), this binomial is irreducible over
the mirror function field. Indeed the two projected pole root
lists after deleting \(\alpha\) differ by multiplicity one on
some line, by the check below. At the corresponding root divisor
through the identity on the mirror, \(A_Q/A_P\) has valuation
\(1\) or \(-1\). Count multiplicities there even for nonprimitive
restrictions, since each denominator vanishes simply and the Levi
numerators are units. Apply Eisenstein, inverting if needed.

Section 3 proves that the remaining quotient is irreducible
even after this substitution. To join these two factors we retain
the higher-scoring **regular** terms. More precisely scale the
phases by their scores (larger means greater pole), using a new
parameter \(t\), clearing denominators in the scores. Put
\(h=t^b H\), now writing \(b>0\) for the integral score gap to
the indicated regular terms. Divide the scaled matrix by its
common chord power and by the leading term at \(P\), up to units.
Its limit has determinant
\[
  \det\!\left(M_P+u M_Q+
           H\sum_R U^{R-P}\frac{A_R}{A_P}
                       \begin{pmatrix}0&0\\0&D_R+g_R g_R^t\end{pmatrix}
       \right).                                                     \tag{1}
\]
Here \(U\) denotes the surviving phase units. Absorb the first
regular phase monomial into the independent variable \(H\).
In the adjacent case the second differs by a nontrivial power
of \(z\) of absolute exponent strictly below \(d=a+b_{\rm label}\).

Any separation of the two chord factors by path-face factors
would give a factorization of (1) separating them on \(H=0\).
Indeed first normalize each path factor by its scalar order
in \(h\), including an overall scalar to make the product equal
to the scaled determinant. These factors have integral expansions
in \(h\) with nonzero reductions. The sum of the chord orders
of those reductions is the full chord order. The new weighted
substitution can only lower the order of an individual factor,
while the full order stays the same because (1) has nonzero
specialization on \(H=0\). Hence it preserves every order.
The individual initial factors are polynomial in \(H\) with the
stated reductions. The argument works in Laurent coordinates,
with monomial units removed. We can treat any other phase units
as independent parameters since \(z\) is primitive.

## 3. The nontrivial part of the mirror pencil

Hereafter in limits at \(x'=\exp(\epsilon y)\) on the mirror,
scale tangential inputs by \(\epsilon\) in all the matrices and
tensors. Thus \(g_v,D_v,c,C,l\) in scaled formulas refer to
their scaled versions, and all common-coefficient identities
continue to hold. For \(v=w\sigma\) let \(B_v\) be the projection
to the mirror of \(w(R^+\setminus R_I^+)\), after removing the
pole root up to sign at pole vertices. Signs are irrelevant and
repetitions must be counted. With \(N\) the original root count,
\[
 \gamma_v=-\sum_{\beta\in B_v}\frac{\beta}{\beta(y)},\qquad
 E_v=\sum_{\beta\in B_v}\frac{\beta\beta^t}{\beta(y)^2},\qquad
 L_v=E_v+\gamma_v\gamma_v^t,
\]
\[
        g_v=\gamma_v+\epsilon t_v+O(\epsilon^2),
 \qquad D_v=E_v+O(\epsilon^2),\qquad
        t_v=(w\tau)|_{\alpha=0}.
\]
These are the same identity expansions as in the adjacent proof,
taking the leading coefficient at the mirror. At real regular
\(y\) the resulting pole matrix is positive definite because the
projected list spans. Indeed it comes from a spanning list with
only the killed root removed. Thus \(C\ne0\) generically as well.

For poles \(L_v y=-N\gamma_v\) and
\(\gamma_v(y)=-(N-1)\). The full leading pole matrices send
\(e=(1,-y/N)\) to \(((N+1)/N,0)\). The homogeneous limit of
\(D_*(u)/(1+u)\) is therefore a nonzero scalar times
\(\det(L_P+uL_Q)\). This has **one further factor \(1+u\)**.
Indeed at this limit write \(c_0=\gamma_P(u_k)\). In the
tangent space the vector \(a=u_k+c_0 y/N\) is common to the
difference kernel, by subtracting \(c_0 e\) from the full
scalar vector. Thus the full limiting pencil has two common
directions. We will separate them.

### Fixed tests and the Euler crossing

Use \(T=t_P-t_Q\), linear in the two positive labels of \(\tau\)
at \(i,j\). It is nonzero, has no \(k\)-coordinate, and depends
on no other label. The finite tests at the end give the following.

* \(\det(L_P+uL_Q)/(1+u)\) is irreducible of degree \(r-2\)
  over the field of \(y\) with algebraically closed constants.
  At a general root, with kernel \(p\), the corresponding
  combination \(Q_P(p)+u Q_Q(p)\) is nonzero, where \(Q_v\)
  is the third derivative of the reciprocal projected product
  divided by that product.
* There is a simple zero of \(\det L_P\) where \(L_Q\) is
  invertible and the root \(u=0\) is simple.
* Delete coordinate \(k\), using a subscript \(0\) for this
  restriction when needed. Put
  \(B=(E_P-E_Q)_0\). There is a smooth zero of \(\det B\)
  with kernel \(n\), extended by \(n_k=0\), meeting the following
  conditions. Both \(L_P,L_Q\) are invertible,
  \(C,c_0,a^t L_P a\) at the limit are nonzero. Put
  \(q=n+\gamma_P(n)y/N\) and orthogonalize \(q\) against
  \(a\) using \(L_P\), denoting the result by \(p\). Then
  \[
       p^t L_P p\ne0,\qquad Q_P(p)-Q_Q(p)\ne0,\qquad
           T(p+\gamma_P(p)y)\ne0.                                \tag{2}
  \]
  All denominators are nonzero. Where two correction directions
  are possible, the tests supply enough points to give this for
  every such \(T\).

For the kernel assertion let \(g=(\gamma_P+\gamma_Q)/2\).
Since \((E_P-E_Q)y=-(\gamma_P-\gamma_Q)\) and
\(y^t(E_P-E_Q)y=0\), one has
\[
  L_P-L_Q=(1-g y^t)(E_P-E_Q)(1-y g^t).
\]
These outside matrices are invertible. Their action gives
precisely the two kernel vectors \(a,q\) at the tested zero.
Also \(\gamma_P(p)=\gamma_Q(p)\) there.

Suppose the unpowered \(D_*/(1+u)\) factors. Monic specialization
at \(\epsilon=0\) as in the adjacent proof forces a rational root
reducing to \(-1\), since the remaining homogeneous factor is
irreducible. The substitution into formal series is injective on
the mirror field by independence of distinct exponential slopes
at generic \(y\). At the point of (2) vary \(y\) by \(s\) times
an independent generic direction. The monic root must be a series
in \(\epsilon,s\) by normality since the leading coefficient stays
a unit. At \(\epsilon=0\) it still reduces to \(-1\) identically
in \(s\), since \(y\) there is generic.

Locally \(D_*/(1+u)\) is the determinant on the common
\(M_P\)-orthogonal complement of \(l\), up to a unit, since
\(C\ne0\). At the crossing the remaining kernel has basis
\(e'\), the orthogonal projection of \(e\) there, and
\((0,p)\). Indeed \(p\) is orthogonal to both \(e\) and
\(l=c_0e+(0,a)\). The norm of \(e'\) is nonzero by the
nonzero norms of \(e,a,l\). In that kernel block the coefficient
of \(z'=u+1\) is diagonal, with nonzero entries. The \(s\)
coefficient is confined to the \(p\)-diagonal, since at the
homogeneous limit \(e'\) is a persistent kernel direction.
It is nonzero there by the cubic difference in (2), since
differentiating the normalized Hessian along \(p\) cancels the
two normalization terms by equality of the gradients on \(p\)
and the common kernel equation.

The off-diagonal coefficient of \(\epsilon\) equals
\(-T(p+\gamma_P(p)y)/N\). Indeed one may compute with \(e\)
since \(l\) persists as a kernel at \(u=-1\), so derivatives
paired with it and another kernel vector vanish. Multiply the
first-order blocks
\[
   \begin{pmatrix}0&-t_v^t\\-t_v&\gamma_v t_v^t+t_v\gamma_v^t\end{pmatrix}
\]
and use \(\gamma_P(p)=\gamma_Q(p)\). The resulting coupling is
nonzero by (2). Schur elimination of the invertible complement
preserves this linear kernel block. Its determinant is a
nonsingular ternary quadratic initial in \(z',s,\epsilon\),
being a product of two independent forms minus a square in
a third independent form. A power-series root would split this
initial. This proves unpowered irreducibility.

The simple zero test then gives irreducibility after
\(u=(A_Q/A_P)z^d\), exactly as in
[the adjacent power argument](WALL_FIELD_ADJACENT.md).
In the two-parameter lift near that zero the root itself is
a parameter together with \(\epsilon\), while the coefficient
ratio is a unit up to powers of \(\epsilon\). Its valuation
at the root parameter therefore gives Eisenstein. The scalar
and the powered quotient are thus the only two possible chord
factors.

## 4. Coupling the exact scalar back in

In (1) we need a collision at \(u=-1,H=0\) on the **actual**
mirror pencil after tangential deformation. The Euler crossing
alone would leave the scalar separate. Use the scaled coordinates
as in Section 3, at small nonzero \(\epsilon\). Let
\[
     B_*=(D_P-D_Q)_0,\qquad d_*=(g_P-g_Q)_0
\]
where subscript 0 drops \(k\), and transpose vectors as appropriate.
Both full differences vanish in that coordinate (row and column
for matrices). On quotienting out the scalar kernel \(l\),
the difference \(M_P-M_Q\) has the following matrix up to shear:
\[
           \begin{pmatrix}0&-d_*^t\\-d_*&B_*\end{pmatrix}.
\]
Indeed use representatives with tangential \(k\)-coordinate zero
and subtract the average gradient on the normal coordinate.
Suppose \(B_*\) is invertible. There is one more kernel vector
precisely if \(d_*^tB_*^{-1}d_*=0\). Put \(p_*=B_*^{-1}d_*\),
extended by zero at \(k\). Before shear the vector is
\(b_*=(1+g_P(p_*),p_*)\). The two conditions needed are

* the extra-kernel equation has a simple zero in tangential
  variation, with \(M_P,M_Q\) invertible and \(c,C\ne0\),
* for at least one regular vertex in (1)
  \[
                        (g_R-g_P)(p_*)-1\ne0 .                     \tag{3}
  \]

Here is why. Orthogonalize \(b_*\) against \(l\) using \(M_P\).
Measure variations of the two-dimensional kernel block of (1).
The \(u\)-derivative is diagonal with \(l\)-entry \(C\ne0\).
Tangential variation at \(u=-1\) affects only the other diagonal,
since \(l\) persists as a kernel. Some such derivative is nonzero
there by the simple zero (compute the quotient determinant by the
bordered formula). The mixed entry from a regular matrix is
\[
                      c\big[(g_R-g_P)(p_*)-1\big].
\]
Indeed the regular matrix has the same \(l\)-norm \(C\),
and before orthogonalization its mixed entry differs from that
of \(M_P\) by exactly this amount, using the common \(k\)-row.
In the adjacent case the sum of regular contributions is nonzero
for at least one choice of the root \(z\) over \(-1\). The two
powers of \(z\) differ by less than the extraction degree and are
distinct. In the longer case there is just one regular contribution.

At such a choice the initial in \(u+1,H\) and a transverse
tangential variable \(s\) is again a nonsingular ternary quadratic,
by the same kernel block elimination. This uses no nonzero norm
assumption on the orthogonalized \(b_*\). Hence a separation
of the two chord factors is impossible.

For precision about specializing factors, work over a series
field containing the chosen \(\epsilon\)-dependent point, then
vary the mirror coordinates by a generic independent direction
in the formal parameter \(s\). This embeds the mirror field
by taking independent local slopes. It preserves the nonzero
transverse derivative since one such variation works. One can
normalize the proposed factors of (1), as Laurent polynomials
in \(z\) and ordinary polynomials in \(H\), by taking out the
scalar valuation in \(s\) from each. Any unused phase units are
parameters. The whole polynomial has valuation zero, already
at \(H=0\), by endpoint invertibility. Thus both factors remain
nonzero on specializing \(H=s=0\). At \(H=0\) the two factors
had to be the scalar and the quotient, up to Laurent units,
over the original field. Both of those have unit leading and
constant coefficients in \(z\), since \(A_P,A_Q\ne0\) and both
endpoints are invertible. Divisibility by them is therefore
preserved on reduction in \(s\). Each vanishes at the collision,
since the kernel there has dimension two. This would split the
quadratic initial, a contradiction. In this argument the basic
variables \(u+1\) and displacement in \(z\) may be interchanged
locally, since the power equation is étale at the chosen point.

### Construction of the collision

With \(y\) varying near a regular direction, put \(Y=y_0\) here
for its list with \(k\) deleted, and regard \(T\) as restricted in
the same way. Then
\[
 B_*=B+O(\epsilon^2),\qquad
 v=d_*+B_*Y=\epsilon T+O(\epsilon^2),\qquad
                   Y^t B Y=0 .
\]
The last equation uses the equal counts of projected roots at the
two poles. Clear the extra-kernel equation, writing
\[
 d_*^t\operatorname{adj}(B_*)d_*=
 \det B_*\,\big(Y^t B_*Y-2v^t Y\big)
               +v^t\operatorname{adj}(B_*)v .                    \tag{4}
\]
After dividing by \(\epsilon\), the constant term is
\(-2 T(Y)\det B\). We use either of its two factors, according
to the fixed tests.

**First method.** At a smooth zero of \(\det B\) with kernel
\(n\), require \(T(Y)\ne0,\ T(n)\ne0\),
\((\gamma_R-\gamma_P)(n)\ne0\) for some \(R\), and the same
invertibility, nonzero \(c,C\) and denominator conditions at
the limit. These are additional checks in the modular test of
Section 3 when this method is used. Vary \(y\) transversely.
The implicit equation (4) after division gives \(y(\epsilon)\)
through this point with a simple crossing. Along it
\[
  \det B_*\sim
       \epsilon\,T^t\operatorname{adj}(B)T/(2 T(Y)),
\]
nonzero by corank one. Consequently
\[
   p_*\ \longrightarrow\ -Y+2T(Y)n/T(n)
\]
on the retained coordinates, since the adjugate is proportional
to \(nn^t\). The gradient difference in (3) vanishes at coordinate
\(k\), and \((\gamma_R-\gamma_P)(y)=-1\) since the regular list
has one additional term. This proves (3) by the check on \(n\).

**Second method.** This one is used only on longer paths. Choose
\(y\) with \(T(Y)=0\), \(B\) invertible and
\[
 (\gamma_R-\gamma_P)_0^t B^{-1}T-(t_R-t_P)(y)\ne0 .              \tag{5}
\]
The exact rational check below gives real regular points, with
\(c_0\ne0\), so invertibility and \(C\ne0\) follow by positivity.
Again the leading term of the divided equation (4) has a simple
zero. Tune \(y\) by implicit variation transverse to \(T(Y)=0\).
On this solution \(p_*=-Y+\epsilon B^{-1}T+O(\epsilon^2)\)
on the retained entries with \(Y\) following the variation.
The identity \((\gamma_R-\gamma_P)(y)=-1\) holds throughout.
Thus the first-order coefficient of the left side of (3) is
exactly (5). This proves both methods without assuming any
special ratio between the sizes of the labels or any vanishing
of higher background terms.

## 5. Completion

For each chosen pair all of its path face now belongs to one
factor, once. Indeed every contributing factor reached the chord
and neither separation nor repetition is possible there. The
two pairs connect the three simple edges at the vertex. The same
holds on all Weyl translates since the unrestricted equation
is equivariant. Inactive reflections connect every simple edge
to its translates in the stabilizer. Each generator either fixes
a simple edge or moves it through an ordinary triangle face,
which forces the same owner by closure of edge displacements
for each summand. Translating this argument along words in the
stabilizer gives all incident edges. Connectivity proves the
irreducibility assertion.

For the cubic choose a generic root of the homogeneous tangential
quotient in Section 3, different from \(-1\). The full leading
kernel is purely tangential by the common \(e\) equation, so its
scaled cubic is up to units precisely the tested combination.
The root is simple and nonzero. Lift through the tangential limit,
the power extraction, the ordinary pole chord degeneration
(without retaining regular terms), the mirror and the path face,
as in the [adjacent cubic proof](WALL_FIELD_ADJACENT.md). Each
step is transverse in one Laurent variable since the chosen root
is simple, and the kernel lifts using a nonzero adjugate column.
The same scalar and input scalings on the third derivatives
after differentiation keep the cubics regular up to the common
normalization of vertex terms. Hence a generic vanishing in the
original equation is impossible. This completes all three claims.

## 6. What the executable checks prove

Run the [three-label checker](tools/check_wall_field_three_cert.py)
with ordinary Python and SymPy. Its default mode tests saved
trial numbers and rechecks all the inequalities. With
\(\texttt{--discover}\) it searches again. It uses Bourbaki
numbering internally indexed from zero. There are respectively
10, 13 and 16 triples with at least two ends. It verifies two
distinct path pairs for each, plus one path for each of the
9, 18 and 30 remaining triples in Section 7. For a longer path the words moving \(n\) to 2 or 1 to
\(n-1\) give the pole vertices. To obtain the regular vertex first
move 1 to \(n-2\), then \(n\) to 2. Roots may use either sign.
The projection simply subtracts the coefficient of the dropped
simple root times \(\alpha\), then deletes that coordinate.

* Over the field of 257 elements a full-rank test on the three
  shift columns verifies the inverse-gradient differences map,
  using columns spanning the common direction \(y\) separately
  in the three outputs to implement the quotients. A nonzero
  minor certifies generic rank in characteristic zero.
* The projected lists are also compared over the rationals up to
  proportionality to verify the unit multiplicity difference for
  the scalar power extraction. All testing of the Euler pencil
  at modular points keeps its listed denominator units.
* The residual degree \(r-2\) is at least four. The three
  squarefree factor patterns certify symmetric arithmetic group
  by the same finite étale specialization as in the
  [one-node verification](WALL_SHIFTED_RAYS.md). A long cycle
  and a cycle fixing just one letter give double transitivity,
  and powering the permutation with one 2-cycle and otherwise
  odd cycles gives a transposition. Opposite signs at the same
  prime show nonsquare discriminant even over algebraically closed
  constants by testing the ratio at independent arguments.
  Normality gives symmetric geometric group, including in degree
  four. The cubic test at a simple modular root then excludes
  generic vanishing by adjugate division with unit leading term.
* For the simple zero of \(\det L_P\), the checked cubic gives
  its nonzero transverse derivative by differentiating along
  the kernel. The derivative in \(u\) is nonzero by the tested
  \(L_Q\)-pairing. For the crossings (2), smoothness of \(\det B=0\)
  is tested by the difference of sums of third powers of
  \(\beta(n)/\beta(y)\), proportional to the directional
  derivative on the simple kernel. Each modular point thus lifts
  to characteristic zero by fixing integral lifts of all but a
  transverse parameter and using a simple root lift. In the
  two-column case the checker supplies two points. Every required
  linear functional of \(T\) at the first is independent of every
  required one at the second. This property persists by taking
  the lifts at a common prime. Thus for every nonzero correction
  at least one point meets all the tests.
* For (5), scale the correction labels to \(a,1\), \(a>0\), and
  work in the rational function field of \(a\). Give the path
  endpoints simple costs \(a,1\), choose costs of the interior
  nodes summing to \(-(a+1)\), and give every outside node a
  large positive multiple of \(a+1\). The precise choices are
  in the checker. This lies in the mirror and kills \(T\)
  exactly. The root denominators, determinant of \(B\) and
  coupling (5) have numerator and denominator polynomials
  each with all nonzero coefficients of one sign, checked
  exactly. Thus these rational functions do not vanish for
  any positive ratio. In evaluating the determinant by field
  elimination only the **final** reduced functions matter,
  since the original denominators are all nonzero. Also
  \(c_0\ne0\) since every positive root involving \(k\) has
  positive cost, by the large outside costs and the path formula,
  as checked in the script.

The sharp point in this proof is the return of a discarded
regular term in (1). The two-label argument taken literally would
leave the exact scalar factor separate. The new argument has a
limit as well. If there are further untouched coordinates instead
of just \(k\), the common scalar kernel can have larger dimension
and the tested coranks and crossings need not hold. The proof
does not classify all triples or settle the remaining finite
exceptions.

## 7. A single active end suffices

Suppose now that exactly one of the three supported nodes is an
end, denoted by \(k\). The path between the two interior ones
\(i,j\) avoids \(k\). For **that one path**, all the preceding tests
work, with the one modification below. Hence one factor owns all
edges of that path face, once, and we have the kernel cubic test as
before. The three-column inverse-gradient test still holds.

### A replacement for the Euler crossing in one support

In E6 with support \(2,3,5\) the test (2) was unsuccessful. Instead
use a point with \(B,L_P,L_Q\) invertible, \(C\ne0\), where
\[
     N E_P[k,k]-c_0^2=0,\qquad T(y)\ne0 .
\]
The checker tests two smooth modular zeros, with independent
functionals \(T\mapsto T(y)\). Smoothness is tested by differentiating
the displayed expression in coordinate \(k\), so these witnesses
lift as before. This support uses the second method for Section 4,
which does not require a zero of \(\det B\).

Now \(e'\), the projection of the Euler vector \(e\) off \(l\),
has norm zero. Indeed its squared norm equals
\((N+1)/N-((N+1)c_0/N)^2/C\), with \(C=c_0^2+E_P[k,k]\) at the
limit. The quotient kernel has dimension one by invertibility
of \(B\) and the congruence of Section 3. Consequently at
\(u=-1\) the derivative in \(u\) of the scalar-divided determinant
is zero. Its derivative in \(\epsilon\) is nonzero. This follows
by contracting the first-order matrix difference on \(e'\), where
one may again use \(e\) since \(l\) persists as a kernel. Direct
multiplication gives \(2T(y)/N^2\). A series root reducing to
\(-1\) is impossible by differentiation, using the same normality
and independent variation argument as before. This replaces the
first crossing only.

### Transport of the known owner

At each vertex all incident edges of the two interior types
therefore belong to a common factor. Indeed the path argument ties
their simple representatives and every translate of that pair
by the inactive stabilizer. To move through a generator of the
stabilizer, each simple edge is fixed or moved across a triangle,
so ownership is retained. Repeat along words in the stabilizer.
This argument applies at all Weyl translates.

That common owner is the **same** at every vertex. It is preserved
along either interior edge. Along an edge of the remaining type
use one of the interior nodes not neighboring \(k\). Such a node
always exists, since \(k\) is an end. Their simple edges occur in
a rectangle. In each Minkowski summand opposite displacements
there agree by closure, so the owner on an interior edge is also
the owner on the opposite edge. Translate this argument to every
remaining edge and use connectivity.

Any other factor contributes only to edges of type \(k\). If
one exists, choose a vertex where it contributes on the simple
edge of type \(k\), changing chamber if necessary. We rule it out.

### When the nearest active node is nonadjacent

Expose the longer path face from \(k\) to a nearest active node.
Our summand on it must be a simplex, up to translation and scale,
using just the defining or dual defining index associated with
\(k\). Indeed holding that index fixed gives a simplex of edges
of the other type. All its vertices thus contribute the same
point of the summand. Changing the \(k\)-index between any two
values gives a displacement parallel to the corresponding
coordinate difference, since one may hold the other index
fixed at a third value. Triangle closure gives one common scale,
nonzero by the chosen edge.

Use the highest-path-root pole again. In the reduced determinant,
the vertices \(P,Q\) of the new chord from Section 2 survive.
Hence every summand retains its corresponding two vertex
monomials. This follows since their decompositions are unique
at extremal vertices and the scalar-normalized reductions multiply.
On the exposed chord the two surviving summand vertices must have
displacement parallel to the chord. This is impossible for our
simplex. Its displacement is a nonzero multiple of a single
coordinate difference, whereas the chord has four nonzero entries.
This argument does not need any spectral tests on the longer path.

### When the nearest active node is adjacent

Choose a chain of consecutive supported nodes ending at \(k\),
with an inactive neighbor \(p\) of its first node. The chain
length \(l\) can be two or three. Indeed use the neighbor of
\(k\) as first node if possible. Otherwise its other neighbor
must be the other interior node, since it is not an end and all
its neighbors are active. Start there instead. It has an inactive
neighbor since it too is interior. Since the diagram is a tree,
\(p\) prepended to the chain still gives a type A path.

Expose the chain face, a permutahedron on slots
\(1,\ldots,l+1\) with strictly decreasing entries. Its edges
swap consecutive **values**, in arbitrary slots. Our summand on
it is a simplex indexed just by the slot of the lowest value.
Indeed swaps of other consecutive values contribute nothing and
connect all permutations with this slot fixed. The two lowest
values can be interchanged at arbitrary slots, and again the
displacements close on triangles of coordinate differences with
one common positive scale.

Pass directly to the full homogeneous identity limit
\(x=\exp(\epsilon y)\) of the path-face determinant. Up to a
common scalar, the vertex matrices, including coefficients, become
\[
     a_w H_w,\qquad
     a_w=\prod_{\beta\in B_w}\beta(y)^{-1},\qquad
     B_w=w(R^+\setminus R_I^+),
\]
\[
 H_w=\gamma_w\gamma_w^t+
       \sum_{\beta\in B_w}\frac{\beta\beta^t}{\beta(y)^2},
       \qquad \gamma_w=-\sum_{\beta\in B_w}\frac{\beta}{\beta(y)}.
\]
These are full-rank matrices since the lists span. Hence all
vertices survive and every summand retains its vertices after
dividing out a scalar order. On an edge swapping the last two
values the two root lists agree up to signs. Indeed the end
reflection fixes all inactive simple nodes, so the omitted
root sets are identical up to signs. The initial determinant
on that edge is therefore a scalar times a monomial times
\((1\pm z^d)^r\) in a primitive edge variable \(z\), \(d>0\).
In particular on **every edge of our simplex summand** all
nonzero roots are constant in \(y\). For any two slots expose
such an ordinary edge in the full face. The summand's initial
is exactly its edge polynomial on those slots and divides the
full edge polynomial. This proves the assertion.

Now adjoin slot 0, so the inactive root \(p\) is \(e_0-e_1\)
and the ordered chain roots are \(e_j-e_{j+1}\) for
\(1\le j\le l\). If the highest value is at slot \(a\), the
list \(B_w\) on this extended subsystem consists up to signs
of **all positive roots except** \(e_0-e_a\). This follows before
permutation since the extended subsystem contains only one
inactive simple root.

Take successive leading coefficients in \(y\). First let the
simple-root coordinate at \(p\) tend to zero, then that at 1,
and so on, stopping after collapsing the cluster of slots
\(0,\ldots,l-1\). Thus for \(l=2\) use only the first limit.
At each step scale the shrinking coordinate's Hessian row and
column by that coordinate and divide out the common scalar pole
of highest order in the vertex matrices before taking the limit.
The surviving terms are precisely those with the highest value
outside the cluster. Here are details.

At the step growing a cluster by one slot, among the terms
retained so far only the new internal roots can create further
scalar poles. Their count is maximal unless the newly added
slot carries the highest value. This follows from the missing
root just identified, since any ambient root whose support lies
in the collapsed chain belongs to that subsystem. Each new
internal root gives one pole. A missing one drops the whole
term since all normalized matrices remain bounded. More
explicitly each scaled covector \(\beta/\beta(y)\) becomes a
single independent coordinate direction at the step when its
last surviving simple coordinate is collapsed, and retains
that direction in later steps. Roots still having support
outside the cluster give their projections there divided by
the projected values. For surviving lists the scaled covectors
still span. There is a root for every collapse direction, and
the outside projections span the quotient by the original
spanning assertion. Thus at generic real costs the scaled
\(H_w\) stay positive definite in the limit. This proves both
the survival claim and full vertex retention for the surviving
terms in the determinant.

Only slots \(l,l+1\) can now carry the highest value. Give those
two slots equal lowest scores and all others distinct higher
scores. This exposes the chord interchanging the **highest and
lowest** values there, with all remaining entries fixed in the
score order. The two corresponding vertices of our simplex
summand have survived, again by uniqueness of vertex decomposition
at each reduction. The chord thus selects their entire edge in
the reduced summand. Its roots are still constant. Indeed the
polynomial on the same simplex edge before reduction had only
constant nonzero roots, hence its coefficient ratios were
constant, and no endpoint was lost.

But the full chord determinant can have **no** nonzero constant
root. Collapse also slot \(l\), scaling the matrix as before.
Exactly one of the two vertex terms loses a pole and disappears.
The other keeps an invertible scaled matrix by the same spanning
argument. Thus at any constant nonzero edge value the determinant
after scalar normalization has nonzero limit. This contradiction
rules out the last possible different factor.

We have proved determinant irreducibility and the same cubic
and kernel tests for all triples including just one end. Hence
the theorem and its specialization consequence hold whenever
the three nodes contain **at least one end**.

## 8. Independent recheck and scope

A [second implementation](tools/check_wall_field_three_sage.py) runs
under Sage's Python. It independently builds the root lists by coroot
pairings, uses an echelon tangent basis in fundamental coordinates
and tests the full limiting pencils at the distinct prime 173. Its
Euler coefficients are obtained from the full moving kernel block,
and in the first method of Section 4 it computes the mixed entries
of the returning regular matrices on orthogonalized vectors directly.
In the second method it solves a bordered system on the full tangent
space, checking rational-function nonvanishing by real algebraic
root isolation. Its projection of the Euler vector in Section 7
also checks the derivative on that vector directly.

~~~sh
python tools/check_wall_field_three_cert.py
sage -python tools/check_wall_field_three_sage.py
~~~

Both checks passed on all 96 supports, using two tested paths for
the 39 with two or three ends and one for the 57 with one end.
These are tests of fixed root data and identities used in the proof.
The assertions for all positive integral labels, including highly
unequal labels, need the polynomial and specialization arguments.
Among the 111 triples, the 15 with no end are outside this theorem.
The original [sparse result](WALL_FIELD_SPARSE.md) confines their
possible infinite failures to finitely many proportional lines.
The [interior proof](WALL_FIELD_INTERIOR.md) then reduces those
possibilities to finitely many points. Neither proof supplies a
numerical cutoff.
