# Singular components in a regular hyperplane at the angular scale

These are project deductions complementary to
[the binary radial chart](A_STRICT_CONTACT_BINARY.md).
The geometric lemma concerns the **entire** initial nilpotent
determinant, without any grading assumption. It gives an
exclusion at the angular scale when the leading gradient
diverges and the scalar constant is strictly higher. It
applies to both the double and the triple vanishing tests
below.

## A codimension-two lemma

Over an algebraically closed field of characteristic zero let
\[
       D(X)=\det[\exp(X_j B)c_j]_{j=1}^n,\qquad B\text{ nilpotent}
\]
be nonzero and squarefree. Let \(L(X)=\sum \lambda_j X_j\)
have pairwise distinct entries, at most one zero and at
least three nonzero. Suppose an irreducible subvariety
\(S\subset\mathbb A^n\) of codimension two lies in
\[
                         D=0,\qquad \nabla D=0,\qquad L=0 .
 \tag{1}
\]
Then \(S\) is an affine linear subspace.

We use the rational normal curves and the elementary
root-exchange argument of
[the affine-factor theorem](A_STRICT_ALTERNATE_ALTERNANT.md).
For a set of slots \(I\), put \(V_I=\langle B^k c_i:
i\in I,\ k\ge0\rangle\), a \(B\)-stable space.
Its dimension is at least \(|I|\) since \(D\ne0\).

### Splitting off proper subsets

If a nonempty proper \(I\) gives equality, the determinant
factors in disjoint variables on \(V_I\) and the quotient.
Both factors are squarefree. An irreducible component of
the singular locus of codimension two is then either the
product of a hypersurface component from each factor, or
the product of a codimension-two singular component on
one side with the entire other space. Indeed the singular
locus of a nonzero squarefree polynomial has codimension
at least two, and the product rule gives exactly these
alternatives. In the first case each of the two parts of
\(L\) is constant on its hypersurface component. Neither
linear form on its block can be identically zero. A block
with no active letters has at most one slot and its
nilpotent determinant is constant. Both components are
therefore affine hyperplanes. In the second case \(L\)
is zero on the entire other space and we pass to the
singular factor with the same active entries. Repeat
until
\[
                         \dim V_I\ge |I|+1                   \tag{2}
\]
for all nonempty proper \(I\), renaming the dimension \(n\).

### The annihilating covector

At a generic point of \(S\) choose a general projective
covector \(f\) annihilating the selected columns. Write
\[
          F_i(t)=f(\exp(tB)c_i),\qquad J=\{i:F_i\equiv0\}.
\]
The marked parameters \(X_i\) outside \(J\) are algebraic
over \(f\). If \(J\ne\varnothing\), it is proper, since
all columns together span the ambient space as functions.
Then
\[
 \operatorname{trdeg}(X,f)\le n-1-\dim V_J+|J|\le n-2.
\]
But \(\operatorname{trdeg}X=n-2\). Equality forces \(f\)
general among the covectors annihilating \(V_J\), and
the \(X_i\) in \(J\) algebraically independent over \(f\)
and the remaining \(X_i\). The condition \(L=0\) implies
that \(J\) consists just of the one omitted index. Moreover
the selected columns must have rank \(n-1\), as otherwise
the general \(f\) contributes positive transcendence degree
over \(X\).

In that rank, with unique column relation \(b\) up to
scaling, the gradient entries are proportional to
\(b_i F_i'(X_i)\) by the adjugate formula. At least two
\(b_i\) are nonzero, since every column is nonzero.
For \(J\ne\varnothing\) the curves outside \(J\) project
to the quotient by \(V_J\) with its induced nilpotent
generator. None projects identically to zero, by definition
of \(J\). A general \(f\) on the quotient has only simple
roots on each such curve: the nonzero initial vector and
its successive nonzero nilpotent iterates are independent,
so the coefficients of that polynomial are free. A constant
nonzero polynomial has no root. There can thus be no
vanishing derivative at a selected root outside \(J\),
a contradiction. This eliminates \(J\ne\varnothing\).

### Rank exactly \(n-1\)

Now all \(X_i\) are algebraic over \(f\), which is unique
given \(X\) in this rank. Thus \(f\) has transcendence
degree \(n-2\), and at least two of the selected roots are
multiple. Both curves have degree at least two. For each
such curve its double-root locus is an irreducible hypersurface
in the projective dual, by the free coefficients on its
cyclic span. Its general point gives one double root with
nonzero second derivative and otherwise simple roots.
The two discriminants must coincide since both contain \(f\).
Their conormals at a general point recover the two selected
projective curve points, by differentiating the value equation
at the double root. Hence those projective points coincide.

The two curves are translates in their parameters, since
both are orbits of the same one-parameter group. The
translation is a fixed constant: the two projective orbit
images intersect over the algebraically closed base field,
and the parametrizations are injective by nilpotence and
(2). Thus \(X_i-X_j\) is fixed on \(S\). This relation
is independent of \(L\), whose support has size at least
three. Their intersection has dimension \(n-2\), proving
linearity.

### Rank at most \(n-2\)

Here \(f\) has at least one free parameter over \(X\),
so, since \(J\) is empty, \(f\) is general in projective
dual space. If any two selected projective points coincide,
we again obtain a fixed translated equality, proving the
result. Assume there are no such coincidences.

For any degree-at-least-two curve the roots of its general
hyperplane section admit every transposition independently
of the other distinct curves. This is the root-exchange
argument in the affine-factor proof: the binary-form
coefficients are free, and a general point of its
irreducible discriminant lies on no other distinct
discriminant by conormal recovery. The inertia exchanging
two roots there fixes all other curves. Conjugation by the
symmetric group of the general binary form gives every
exchange on this one curve, with identical translated
copies acted on together. Since no two selected roots
on translated copies coincide, an exchange involving
an active selected root would change \(L\) by a nonzero
multiple of the root difference. An unselected root
has coefficient zero and all active coefficients are
distinct. This is impossible for the relation \(L=0\).

Thus every active curve has degree one by (2). Its root
is \(X_i=-f(c_i)/f(Bc_i)\). Group the active indices into
sets \(I\) with proportional nonzero \(Bc_i=b_i' v_I\).
In the rational identity \(L=0\) in the general \(f\),
the pole on \(f(v_I)=0\) must cancel within its own set.
Consequently
\[
                       \sum_{i\in I}(\lambda_i/b_i')c_i
                                 \in\langle v_I\rangle .
\]
This gives \(\dim V_I\le |I|\), forbidden for a proper
set by (2). If \(I\) is all slots, all nonlinear Taylor
columns vanish and all linear columns are proportional
to \(v_I\). The determinant is at most affine linear
and has no singular zero. This finishes the lemma.

## Angular application

Use \(c>1,\ j=0,\ \lambda(w)=0\) and (1)–(2) of
[the adjusted proof](A_STRICT_CONTACT_ADJUSTED.md),
with
\[
                    C<\rho+q=\beta,\qquad p<\rho .
\]
Write \(a\) for the least order of the nonconstant terms
of \(G(\epsilon^C X)\), with \(G=Dg\), and
\(\gamma=\nu g(0)\). The order \(C\) is positive:
otherwise the \(r-2\) normalized angular residues and
\(w\) would give angular rank \(r-2\) in the singular
leading face, contrary to
[the rank bound](A_STRICT_CONTACT_SCHUR.md) for the
real comparison. At the faster scale \(\beta\),
[the binary test](A_STRICT_CONTACT_BINARY.md) gives
\[
      \nu D G(0)=-\rho,\qquad
      v\in U=\langle\bar u_i:\text{all angular columns}\rangle .
 \tag{3}
\]
Indeed the linear coefficient of the binary potential
gradient is invertible on \(U^\perp\), and the actual
conormal equation survives there. In particular
\(a\le C-\rho<q<1\). Write \(H\) for the potential
of the leading angular variation, with no constant or
linear term.

Let \(l\) be the multiplicity of \(C\), \(T\) the
span of normalized slower angular residues, \(E=T^\perp\),
\(W=K\cap E\) in the sum-zero space. Then
\(\dim E=l+2,\ \dim W=l+1\). All angular residues
belong to \(K\) by the binary proof. Differentiating
in slower directions shows \(H\) depends only on \(E\).
Use the fixed-\(\epsilon\) fast angular flows corrected
by the slower angular motions to stay in \(E\), as in
[the adjusted argument](A_STRICT_CONTACT_ADJUSTED.md).
Their scaled reduced displacement \(X\) is in \(W\)
and has rank \(l\), the slow span \(T\) stays fixed,
and the projected first targets vary with rank \(l\)
in \(\bar Y+W\). Along this family
\[
  \nabla H(X)=0,\qquad
     a<C-\rho\quad\Longrightarrow\quad D^2 H(X)=0 .            \tag{4}
\]
The first follows since \(a<1\). The second follows
by (3) at the moved points: the order of the moving
angular derivative matrix before extracting order \(a\)
is \(C-\rho>a\). Thus the potential and its first
derivatives vanish along this family, as do the second
derivatives under the strict inequality. In particular
this is double, respectively triple, vanishing along
the smooth locus of its closure, by Taylor expansion
in local parameters.

This family is **not contained in a fixed proper
affine hyperplane of \(W\)**. Indeed its tangent space
at a general point is the projection of the normalized
fast angular residues to \(E\), as can be seen either
by differentiating the corrected flows or using any
integral combinations of their moving angular columns.
In detail the scaled derivatives of the displacements
are integral. Expanding their unscaled versions in
the moved normalized angular frame, independent residues
force every coefficient to have order at least \(C\).
The reduced tangent space is thus in the new angular
span and in \(E\), which has intersection dimension
\(l\) with that span since it is perpendicular to the
fixed slow span. The rank gives equality. By (3) at
the moved points the projection of \(v'\) to \(W\)
belongs to this tangent space. If the displacements
lay in a fixed proper hyperplane, its normal in \(W\)
would be killed by every \(v'\), impossible by
[the strict curvature argument](A_STRICT_ALTERNATE.md).

**Consequence.** One cannot have both
\[
                          a<0,\qquad \gamma>C+a .              \tag{5}
\]
Indeed at scale \(C\) the scalar initial form is then
exactly \(H\) at order \(C+a\). The prescribed linear
term is later since \(a<0\). Multiplying \(H\) by the
initial denominator, possibly containing wall factors,
gives a nonzero common-nilpotent determinant \(D\)
up to a scalar by the [lattice proof](A_STRICT_ALTERNATE_ALTERNANT.md).
It is squarefree. In fact every common-nilpotent determinant
satisfies \(\Delta D=\operatorname{tr}(B^2)D=0\),
by differentiating each column twice and summing.
Here it is real up to a scalar by the original real
letter ratios and real angular potential, so harmonic
squarefreeness applies over the algebraic closure as
well. Further, \(L=\lambda(X)\) cannot divide \(H\),
since then the affine-factor theorem would make the
whole determinant linear.

Thus \(H|_W\ne0\), and the rank-\(l\) family of (4)
fills a hypersurface in \(W\). Lift its closure to
the full \(n\) letters by adding back the fixed slow
directions and the common translation line. The result
has codimension two, lies in \(L=0\), and satisfies
(1) by (4) and the product rule, irrespective of any
vanishing of the denominator. The lemma makes this
closure affine linear, contrary to the tangent and
curvature argument. This proves (5) impossible, using
even the weaker double vanishing.

For instance if \(C<\rho\) and \(2C-\rho<1-q\),
then (5) holds automatically. Indeed
\[
                          \gamma\ge\min(\rho,1-q).
\]
Otherwise the leading central coefficient would be
angularly constant by the scalar differentiation in
[the unscaled proof](A_STRICT_CONTACT_VELOCITY.md),
since \(\gamma<1\). In
\[
   \epsilon^\rho G(0)\cdot e
       =(\dot{\ }-A)g(0)
             -\sum_i\epsilon^{-C_i}a_i D_i g(0)
\]
the angular sum costs at least \(1-q\), whereas
the radial term has order \(\gamma<A\), impossible.
Now \(a\le C-\rho<0\) gives the comparison.

The argument needs a singular **zero** of the entire
determinant on the lifted family. A nonzero leading
scalar constant at the same order, or a surviving
linear term at \(a=0\), is not removed by (4).
The lemma alone also does not identify the first
variation of a determinant ratio with a full determinant.

## Triple vanishing and the shortest directed cycle

There is a complementary test when the constant scalar does
survive. Under the same angular assumptions no family exists
with
\[
        a<\min(0,C-\rho),\qquad
        D_*=C+a-\gamma\ge0,\qquad 2(C-p)>D_* .                 \tag{6}
\]
The notation \(D_*\) here denotes an order, not a derivative.
In particular with \(p=0\), equations (5) and (6) together
exclude every \(a<\min(0,C-\rho)\). This test uses all
three vanishing orders of (4).

Work with the lifted affine angular family of the preceding
section. More precisely, take an irreducible subvariety \(S\)
of dimension \(n-2\) in its closure, lifted by the slow
space and common translation, on which \(H,\nabla H,D^2H\)
all vanish. Its existence follows by the rank count in
\(W\). In fact the closure in \(W\) cannot be all of \(W\).
Otherwise \(H\) has a repeated linear factor normal to \(W\),
impossible by harmonicity. Here \(C>p\) by (6), and the
scalar radial equation gives harmonicity since \(a<0\).
Thus \(S\) has codimension two and is contained in \(L=0\).
We work at its generic point \(X\), extending the ordered
series coefficients by this function field. Orders of
coefficients are preserved or increased by differentiating
on \(S\), since \(\epsilon\) is held fixed.

Use the shifted center \(s\exp(\epsilon^C X)\) and let \(B\)
be its scaled numerator evaluation matrix at displacement
order \(C\), as in [the pinned proof](A_STRICT_PINNED_CYCLES.md).
The scalar at the center has order \(\gamma\), since the
coefficient \(H(X)\) vanishes and the linear term has
order \(C>C+a\). The denominator is nonzero there by
\(C>p\). The log ratio of the scalar at \(X+Z\) to its
value at \(X\), as a formal series in \(Z\), has coefficient
orders at least \(D_*\) in every positive degree. Its
linear and quadratic terms have orders strictly greater
than \(D_*\) by (4). Some higher term has order exactly
\(D_*\), since \(H\) is nonconstant. At \(D_*=0\) this
also follows by taking the first nonzero positive degree
of the reduced scalar ratio before applying the formal log.

Call the order of \(B_{ij}\) the cost of the arrow \(i\to j\),
allowing infinity, and add costs along walks. We claim
the following.

* Every loop has strictly positive cost.
* Every pair \(B_{ij}B_{ji}\) has cost strictly above \(D_*\).
* Every simple nonloop cycle costs at least \(D_*\),
  and some such cycle has cost exactly \(D_*\).

Indeed the reference matrix has entry orders at least
\(C-p>0\) in its gauge, so every nonloop reference cycle
costs more than \(D_*\). The first two statements follow
from the linear and mixed quadratic log coefficients.
The squarefree log coefficients compare the signed Hamiltonian
sums modulo order \(D_*\). The minimum-cycle argument of
[the cycle proof](A_STRICT_CYCLES.md) then gives the lower
bound individually. Namely at a first failing length two
distinct minimizing cycles of cost \(b<D_*\) split along
a differing arrow into shorter cycles and at most one
Hamiltonian. With one Hamiltonian the cost would be at
least \(b+2D_*>2b\), and otherwise at least \(3D_*>2b\).
These inequalities include \(D_*=0\) because then \(b<0\).
A unique lower-cost term contradicts the signed sum.
For existence, every higher log coefficient is a sum over
products of closed walks by the exponential column expansion.
The terms using only loops cancel in every degree at least
two, as is clear by setting the off-diagonal entries to zero.
Thus the surviving coefficient at order \(D_*\) forces a
simple nonloop cycle of that cost.

Choose a shortest such cycle \(\mathcal C\), of length
\(m\ge3\). Let \(i,j,k\) be three consecutive vertices and
let \(b_{ij},b_{jk}\) be the corresponding arrow costs.
Then
\[
       \nu B_{ik}>b_{ij}+b_{jk},\qquad
       \nu(B_{il}B_{lk})\ge b_{ij}+b_{jk}\quad\text{for all }l,
 \tag{7}
\]
with equality on the cycle only for \(l=j\).
Indeed any shortcut between two vertices skipping at least
one intermediate vertex must cost strictly more than the
path it replaces, by minimality of the length among cycles
of cost \(D_*\). For another internal \(l\) the two
corresponding forward paths together include the original
two arrows and a full cycle of nonnegative cost. An endpoint
\(l=i,k\) gives a loop with the strict shortcut. An external
\(l\) in place of \(j\) gives a cycle of the same length,
proving its weak inequality.

Let \(\mathrm d\) denote differentials with respect to \(X\)
over the coefficient field. Differentiating the evaluation
matrix, including its inverse, gives
\[
                 \mathrm d B_{ik}=
                       \sum_l B_{il}B_{lk}
                             (\mathrm dX_k-\mathrm dX_l).
\]
Divide the right side by \(\epsilon^{b_{ij}+b_{jk}}\)
and reduce. By (7) the resulting covector \(\omega_{ik}\)
annihilates the tangent to \(S\). On the coordinates of
\(\mathcal C\) it has form
\(A_j\mathrm dX_k-B_j\mathrm dX_j\), \(B_j\ne0\).
The coefficient \(A_j\) includes all external paths,
and can differ from \(B_j\). These \(m\) restrictions
have rank at least \(m-1\). In a relation their
coefficients \(t_j\) must satisfy
\(t_j B_j=t_i A_i\) successively around the cycle,
so one coefficient determines all, and any nonzero
relation has every coefficient nonzero. All \(m\)
covectors are in the two-dimensional conormal space of
\(S\), so \(m-1\le2\), forcing \(m=3\).

For the oriented triangle \(i,j,k\) an outside vertex
\(l\) can occur with nonzero coefficient in at most one
of \(\omega_{ik},\omega_{ji},\omega_{kj}\).
For instance if it occurred in the first two, the combined
cost of \(i\to l\to k\) and \(j\to l\to i\) would be
\(D_*+b_{jk}\). But the pair \(i,l\) costs strictly more
than \(D_*\), and \(j\to l\to k\) costs at least \(b_{jk}\)
by replacing that arrow in the triangle. This is impossible.
The other choices are cyclic rotations.

The three restricted covectors on the triangle have
a unique linear dependence up to scale, with all coefficients
nonzero. This dependence holds already in the entire
conormal plane, since restrictions span dimension two.
Consequently no outside vertex can occur in any of the
three covectors. Their span contains \(L\), so \(\lambda\)
would have support of size at most three. This contradicts
strict dominance for \(n\ge5\), proving the test.

The strict comparison \(2(C-p)>D_*\) ensures that the
two-cycle of an outside vertex cannot have exactly the
cost used in a minimum triangle. The proof does not
assert such a comparison at a larger pin.

## Multiplicity on a codimension-two component

We strengthen the geometric lemma when \(L\) has at least
four active slots. Under its hypotheses the generic order
of \(D\) on \(S\) is **exactly two**.

The disjoint-factor argument reduces to the case of (2),
since at a generic point of a product of two hypersurface
components each is simple in its own variables. In rank
\(n-1\) the second derivative in any slot with \(b_i\ne0\)
is a nonzero multiple of \(b_i F_i''(X_i)\), nonzero
at a general double root by the proof. This gives the claim.

In lower rank the annihilating \(f\) is general. Group the
selected columns by coincidence of the translated projective
curve points. There can be at most two independent coincidences,
since each within-group equality fixes one difference of
coordinates and the codimension is two. We show there must
be two. There cannot be none by the lemma. Suppose exactly
one, so there is one double group and all others are
singletons. On any nonlinear curve of degree \(m\ge2\)
the sum of the \(\lambda_i\)'s selecting each of the \(m\)
roots must be constant across the roots, using the independent
root exchanges as before. A nonzero common sum would require
every root to be selected. Since singleton coefficients are
distinct, this requires the double group on that curve,
at most one other selected group, hence \(m=2\) with
three slots. Their common cyclic span has dimension three.
This is a proper tight subset, impossible by (2) since
at least four slots are active.

Thus every nonlinear group has coefficient sum zero.
Their contributions to \(L\) are constants, allowing
for parameter translations. Any active singleton must
then have degree one. There is at least one such singleton.
The same pole cancellation on each group of degree-one
curves with proportional \(Bc_i\) gives a tight subset.
If it were the whole set, the determinant would have
degree at most one, again impossible. This proves that
there must be two independent coincidences.

Those two cannot be a triple group, since the two defining
affine differences would span a conormal space supported
on three letters and could not contain \(L\). They are
therefore two disjoint pairs. Their translated equalities
define \(S\) itself, so the two pair parameters and all
the other letters are free there. Differentiating one
column in each pair gives a nonzero determinant at general
such parameters. Indeed with all parameters initially
free the columns are generically independent as \(D\ne0\).
Fix all except the first pair. In the quotient by these
fixed columns the first pair traces one projective curve
in a projective line, nonconstant by independence. Thus
at a general common parameter its column and its derivative
are independent by separability. Now fix these two jets
and all but the second pair, and repeat the argument in
the new two-dimensional quotient. This proves the claimed
nonzero mixed second derivative, including when the two
pairs are drawn from translated copies of the same curve.
The multiplicity statement follows.

### A consequence of triple vanishing at infinity

Return to the angular chart and let \(a<C-\rho\).
Suppose
\[
                        a\le0,\qquad \gamma\ge C+a .           \tag{8}
\]
The leading scalar at order \(C+a\) now has form
\(\Gamma+H\) or \(\Gamma+L+H\), including possibly
\(\Gamma=0\). Its product with the initial denominator
is a nilpotent determinant. Its top homogeneous part
\(F\) is also such a determinant, by the second dilation
in [the order-zero argument](A_STRICT_CONTACT_CYCLE_FACTOR.md).
Thus \(F\) is a nonzero real harmonic polynomial up to
a scalar, hence squarefree, and \(L\nmid F\) by the
affine-factor theorem since \(\deg F\ge2\).

Let \(S_W\) be the closure of the angular displacement
family in \(W\). It fills a hypersurface since
\(H|_W\ne0\), as \(F\) is the product of the top form of
\(H\) with the top denominator. The degree of its irreducible
equation \(P\) is at least two by the nonaffinity argument.
Every derivative of \(H\) of order at most two restricts
on \(W\) to a multiple of \(P\), by (4). Taking the
respective top degrees, the restrictions of all derivatives
of the top form of \(H\) through order two vanish on the
zero set of the highest homogeneous part of \(P\).
The assertion also holds when the highest-degree restriction
vanishes identically. Consequently \(F\) and all its
derivatives through order two vanish on any irreducible
component of that zero set lifted by \(T\) and the common
translation. This has codimension two and lies in \(L=0\),
contradicting the multiplicity statement. Thus (8) is
impossible. This step did not need a zero scalar constant
or an unpinned denominator at the angular scale.

## A triple critical locus with nonzero linear terms

We give a further extension. Keep \(a<C-\rho\), set
\(t=C-\gamma\) when \(\gamma\) is finite, and allow
\(t=-\infty\) otherwise. For \(a\ge0\) the harmonicity
of \(H\) follows from \(C-p>C-\rho>a\). Its gradient
and Hessian vanish on the family as before. We must have
\(\deg H\ge4\). Otherwise on \(W\) each Hessian entry
is affine linear, hence identically zero by nonaffinity.
In particular \(H\) vanishes to order at least three
on the full hyperplane \(W\) in \(E\), contrary to
harmonic squarefreeness. The same conclusion holds
whenever \(C>p\) and \(a<0\) by the scalar harmonic
argument.

### Strict order cases

If \(a>0,\ t<a\), use the scalar comparison of
[the binary proof](A_STRICT_CONTACT_BINARY.md) with
displacement \(C\), variation \(a\), so its normalized
linear order is \(\max(0,t)/a<1\). The denominator in
its gauge has entry orders at least \((C-p)/a>1\).
The active-chord or rank-one estimates rule out degree
at least four. At normalized order zero one again uses
the quartic identity together with \(\partial_w H=0\).
For this last equality, differentiate the full series
in the spatial direction \(\dot{\log s}\). This is
\(\epsilon^C\) times the radial derivative of the
series minus the scalar and Euler corrections, so
the nonconstant leading gradient of order \(a<C\)
is killed by \(w\). The assertion follows by symmetry
and the absence of a linear part in \(H\).

If \(a\ge0,\ t>a,\ 2(C-p)>D_*=t+a\), the shortest
cycle proof of (6) still applies. Indeed now the scalar
ratio at a generic point of \(S\) has linear order
\(t>0\), with \(2t>D_*\), and its quadratic terms
have order strictly greater than \(D_*\) by (4).
All higher terms have order at least \(D_*\) with
some equality. These same assertions hold for the log.
Thus the loops have positive cost and the pair products
cost more than \(D_*\), exactly the hypotheses used
there. The log coefficient bound \(D_*\) is needed
only in degrees at least two, not in degree one.

### The tie \(t=a>0\)

Now \(D_*=2a>0\). Again at a generic point \(X\) of
the lifted irreducible family \(S\), the shifted scalar
ratio has linear part
\(\epsilon^a(L/\Gamma+o(1))\), where
\(\Gamma=\operatorname{res}\epsilon^{-\gamma}g(0)\ne0\).
Its nonlinear part at order \(D_*\) equals
\(H(X+Z)/\Gamma\) in the new displacement \(Z\), by
(4). The nonlinear log at that order therefore equals
\[
        H(X+Z)/\Gamma-\tfrac12 L(Z)^2/\Gamma^2 .
\]
All reference entries in their gauge have orders at
least \(C-p>a\). Thus every loop of \(B\) at the shifted
center has cost at least \(a\). Every pair costs at
least \(D_*\), with equality for every active pair
since its leading product is
\(\lambda_i\lambda_j/\Gamma^2\). Every longer simple
cycle has cost at least \(D_*\) by the same signed-sum
argument.

Let \(\mathcal T=D^3 H(X)\) at this general point.
It is nonzero. In fact some log degree at least three
survives at order \(D_*\). Multiple nonloop cycles,
or a nonloop cycle together with a loop, cost more
than \(D_*\), and pure loops cancel at degree at least
two. Thus some simple cycle of length at least three
has cost \(D_*\). A longer cycle can be split along
an active chord, which always exists since at most
one vertex is omitted. Both shorter cycles have cost
\(D_*\), because the splitting adds exactly the chord
pair cost \(D_*\). Thus a triangle occurs. Its opposite
orientation costs at least \(2D_*\), by multiplying the
three pairs. The squarefree cubic coefficient on the
triangle is therefore nonzero. This argument also shows
that every vertex on a cycle of cost \(D_*\) of length
at least three occurs in a triangle of cost \(D_*\),
by retaining that vertex through the splitting.

The cubic tensor \(\mathcal T\) is real harmonic on the
conormal two-plane to \(S\). Indeed the Hessian vanishes
identically on \(S\), so the third derivative is killed
in each tangent direction. Harmonicity follows by tracing.
Use an orthonormal frame of that plane with
\(u=\lambda/\|\lambda\|\) and a unit normal \(n_0\)
in \(K\), and put
\(\zeta_i=u_i+\mathrm i(n_0)_i\). Thus for some
nonzero complex \(b\) over the real function field,
\[
                       \mathcal T_{ijk}
                        =\operatorname{Re}(b\zeta_i\zeta_j\zeta_k).
 \tag{9}
\]
The real generic field is available from the original
real formal rank-\(l\) family and the fixed translation
directions. We may adjoin square roots for the frame.
Every active \(\zeta_i\) is nonzero. An omitted vertex
on a minimum cycle is also nonzero in this frame, since
it must appear in a triangle with nonzero cubic entry.

For any two active vertices choose a cycle of cost \(D_*\)
through both of **greatest length subject to containing
that pair**, possible since their two-cycle has the
specified cost. For each directed edge \(i\to j\)
on this cycle,
\[
                            \mathcal T_{ijj}=0 .                \tag{10}
\]
Indeed by the repeated derivative (3) of
[the pinned comparison](A_STRICT_PINNED_CYCLES.md),
a nonzero entry in (10) would require some triangle
\(j\to i\to k\to j\) of cost \(D_*\), as any loop times
a pair costs strictly more. But then
\[
                    \nu B_{ik}+\nu B_{kj}\le \nu B_{ij}
\]
by the cost bound on the pair \(i,j\). Substituting
the path through \(k\) in the original cycle would
produce a longer minimum cycle if \(k\) were external.
For an internal \(k\) it would produce a walk splitting
into at least two nonloop cycles, costing at least
\(2D_*\). Both are impossible.

Set \(r_i=\zeta_i/\overline{\zeta_i}\) on this cycle.
Equations (9)–(10) imply
\[
                 r_i r_j^2=-\overline b/b
                          \quad\text{on each edge }i\to j .
\]
Cycling this recurrence on a cycle of length \(m\) shows
that every ratio of two \(r_i\)'s there is a root of
unity of order dividing \(|1-(-2)^m|\). Since every
active pair is covered, \(\mathrm d\log r_i\) is common
to all active \(i\), with differentials over the angular
coefficient field. Equivalently, for
\(s_i=(n_0)_i/u_i\), the differentials
\(\mathrm ds_i/(1+s_i^2)\) are all equal. Orthogonality
gives \(\sum u_i^2\,\mathrm ds_i=0\) over active slots,
so the common differential is zero by the strictly
positive coefficient \(\sum u_i^2(1+s_i^2)\).
The remaining coordinate, if any, is fixed by the
sum-zero equation. The normal \(n_0\) is constant,
making \(S\) affine linear inside \(K\) by differentiation
in characteristic zero. This contradicts the nonaffinity
already proved.

**Uniform consequence.** If \(p\le\rho/2\) the strict
triple case \(a<C-\rho\) is impossible. Indeed (8)
handles \(a\le0,\ \gamma\ge C+a\), and if \(a<0\)
with \(\gamma<C+a\) the strict comparison of (6) follows
from
\[
               2(C-p)-(C+a-\gamma)=C-a-2p+\gamma>0 .
\]
For \(a\ge0\) the same inequality covers \(t>a\);
the tie and the smaller \(t\) cases have just been
excluded. More generally the same conclusion holds
if \(2p\le\rho+\gamma\), keeping \(p<\rho\).
This does not exclude \(a=C-\rho\), when the availability
of a rank-two Hessian rather than a vanishing Hessian
changes the argument.

## A unique singular component of the homogeneous determinant

The same geometric method handles **double** vanishing in
(8) under the extra hypothesis of at least five active
letters. In particular the argument covers every \(n\ge6\).

Let \(F\) be homogeneous, a real squarefree common-nilpotent
determinant up to scalar, and write \(L=\lambda(X)\) with
at least five nonzero entries, all entries pairwise distinct.
Then there is at most one codimension-two component of
\(\operatorname{Sing}(F=0)\) in \(L=0\). If present,
it is linear and real.

First, by the grading argument in §5 of the
[stationary proof](A_STRICT_CONTACT_STATIONARY.md),
with all exterior powers of a monomial fixed there are
at most two possibilities for the exponents of any given
pair of variables. This applies to \(F\) itself by
homogeneity. It persists after fixing an exponent to
one and another to zero, and taking the coefficient in
those slots.

For a polynomial with this property there cannot be two
distinct real linear factors on the **same** support of
at least three letters with all coefficients there nonzero.
Indeed fix two such letters and take terms of minimum
total exterior degree. Each nonzero binary coefficient
with the exterior exponents fixed at this degree is
divisible by the two restricted linear forms. It has
at most two monomials, so every nonzero root ratio is
simple, and any two such real ratios agree up to sign.
Applying this to all pairs shows that the ratios of
corresponding coefficients of the two linear forms are
equal up to sign. Two among at least three of these
ratios must coincide, forcing a repeated binary factor,
impossible. The repeated-factor argument alone also
excludes distinct linear factors sharing a pair on which
they have proportional restrictions with both coefficients
nonzero.

We now prove uniqueness. As in the codimension-two lemma
split off a tight subset if possible. All hypersurface
components and singular components of homogeneous equations
are cones, by the connected scaling action. For the product
of two hypersurface components, each component has to be
the zero set of the restriction of \(L\) to its block,
giving just one possible product, defined over the reals.
If all active letters instead lie on one side, any other
side has just one omitted slot, with constant determinant.
Drop it and repeat. The binary support property persists
when the polynomial ignores a slot.

In the remaining indecomposable case the rank drop at
a general point of such a component can only be one.
Indeed the lower-rank alternative of the multiplicity
proof requires two coincidence relations defining the
component. Their conormals involve at most four letters,
impossible for \(L\). Thus every component under
consideration is
\[
                           X_i=X_j,\qquad L=0
\]
for some pair of coincident projective curve points.
The translation in the geometric proof is zero by
homogeneity. Hence \(c_i,c_j\) are proportional, and
\(F\) changes sign under this transposition.

For such a pair, put
\[
                  P_{ij}=\left.\partial_i F\right|_{X_i=X_j=0}.
\]
It is nonzero since \(X_i-X_j\) divides the squarefree
\(F\) exactly once, and translation invariance identifies
a general point of the collision with one at common
coordinate zero. By singularity \(P_{ij}\) is divisible
by \(L\) restricted to the remaining slots. This is
a linear form with at least three active letters.
The polynomial \(P_{ij}\) has the binary support property
just proved.

If another such component has disjoint pair \(k,l\),
transposing \(k,l\) preserves \(P_{ij}\) up to sign,
so the transposed linear form divides it too. If both
slots are active the two forms are distinct on the same
support, impossible. If one slot is omitted, at least
two unchanged active entries give a common pair with
proportional restrictions, also impossible. If the other
pair instead overlaps, say \(i,k\), all three initial
vectors are proportional. Transpose \(j,k\) on the
second singular component to obtain a singular component
on \(X_i=X_j\) with \(L\) replaced by its transposition.
This gives another factor of \(P_{ij}\) differing only
at \(k\), again with at least two unchanged active
entries. This proves uniqueness.

### Consequence for the leading angular Hessian

Assume at least five active entries,
\(a\le0,\ \gamma\ge C+a\), now allowing equality
\(a=C-\rho\). The same top determinant \(F\) as in
the proof of (8) is real harmonic up to a scalar,
squarefree and not divisible by \(L\).
Let \(P\) be the irreducible angular equation in \(W\)
through the moving family as there. Its degree \(b\)
is at least two, since the family is not in an affine
hyperplane. By double vanishing the restrictions to
\(W\) of \(H\) and all first derivatives are divisible
by \(P\). Taking top degrees and multiplying by the
top denominator shows that \(F\) and all first derivatives
restricted to \(K\) are divisible by \(P_b\), the highest
piece of \(P\) extended by the slow and common directions.

Each distinct irreducible factor of \(P_b\) supplies a
codimension-two singular component of \(F\) contained in
\(L=0\). By uniqueness and reality, \(P_b\) must be a
multiple of the \(b\)-th power of one real linear form.
Since \(b\ge2\), the restricted gradient vanishes to
order at least two there. Hence the Hessian of \(F\)
annihilates all directions in \(\ker L\) on this component.
By symmetry it is a multiple of \(\lambda\lambda^t\).
Harmonicity and \(\lambda\cdot\lambda>0\) make it zero.
This contradicts exact multiplicity two. Thus the stated
scalar comparison is impossible even at \(a=C-\rho\).
