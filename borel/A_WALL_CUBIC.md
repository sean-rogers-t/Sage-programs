# Cubic contact at greater monomial height

## Statement

Use the assumptions of [the rank proof](A_WALL_RANK_TWO.md),
including the real moving angular family, \(n\ge5,\ r=n-1\)
and \(H>A\). The marking can be strict or on a simple wall
with an active interval of length at least two. All assertions
here are project deductions. We use the moving top form of
[the primary comparison](A_STRICT_ALTERNATE.md), the
[joint radial comparison](A_STRICT_ALTERNATE_RADIAL.md)
in degree at most two, and the angular velocity argument
of [the equal-height comparison](A_WALL_ZERO_VALUE.md).

Continue using the higher scaling,
\[
 \delta=H-A>0,\quad g(X)=\epsilon^H\Phi(s\exp X),\quad
 J=\nabla^2 g(0),\quad T=\nabla^3g(0),\quad T_0=\operatorname{res}T,
 \qquad K=\lambda^\perp.
\]
Thus all order-zero spatial derivatives exist and the
reduction vanishes through degree two. Let \(F\) be the
cubic form \(T_0[X,X,X]\).

**Theorem.** \(F|_K\) is zero or a scalar times the cube of
a linear form. Consequently the leading face cannot have
three independent smooth vanishing blocks or one smooth and
one double vanishing block, all other factors nonzero.

No hypothesis on parity, the pairing \(\lambda(w)\), the
orders of root collisions or a relative size of the two
highest weights is needed. The argument for a cubic does
not exclude a higher-order vanishing face.

## 1. Angular orders

Suppose \(F\ne0\). Write \(L=1+\delta\). Use \(C_i,u_i\)
and the integral angular frame \(D_i\) of §1 of the rank
proof, and set \(C=\max C_i\). Thus
\[
 D_i\log s=\epsilon^{C_i}u_i,\qquad
 J u_i=\epsilon^{L-C_i}(\bar D_iY+o(1)).
\]
The \(r-2\) normalized residues are independent.

In fact \(C>0\). Otherwise the \(r-2\) dimensional
leading-unit family has logarithmic tangent annihilated
by \(\lambda\), by the radial pairing (2) in the rank
proof. The Newton projection in §2 there applies, with
one improvement. The projected repeated prime would
have multiplicity **at least three**, since the whole
spatial two-jet vanishes on the family. In characteristic
zero a multiplicity-two factor has nonzero second
derivative at a generic smooth point of its support.
But every projected edge lifts to a string or a
two-dimensional face with direction plane containing
\(\lambda\). Only a product of two independent strings
can occur in dimension two since \(\lambda\) has at least
four nonzero entries. Neither string projects to a point
and each gives a reduced Laurent edge factor. Thus no
projected edge has a factor of multiplicity three.

For each \(i\), differentiate \(Jv_\epsilon=0\) by \(D_i\)
and pair with \(u_i\). This gives
\[
 \epsilon^{C_i} T[u_i,u_i,v_\epsilon]
       =-\epsilon^{L-C_i}(\bar D_iY\cdot\bar D_i v+o(1)).
\]
Strict curvature and integrality imply
\[
                               2C\le L .                       \tag{1}
\]

## 2. The joint velocity bound

We need the following consequence of the joint comparison.
Writing \(c\) for the largest order in the augmented matrix
\([\,\epsilon\dot{\log s},\partial_z\log s\,]\), we have
\[
               c>C,\qquad U=\langle\bar u_i\rangle\subset K,
                            \qquad \nu J\le L-c .               \tag{2}
\]
Here \(\nu J\) is the minimum order of its entries.
We detail the transfer, since a pin or a repeated entry
of \(\lambda\) could obstruct the general higher-degree
analysis of the strict comparison.

In [the joint comparison](A_STRICT_ALTERNATE_RADIAL.md)
use the original lower scaling, so the spatial gradient
there is \(\epsilon^{-\delta}\nabla g\) here. Apply the
column operations on the joint matrix to the target columns
\((-A\lambda,\partial_zY)\) in residue. They are independent
by (1) of the angular proof. Suppose the fastest \(k\)
columns have positive projected rank \(j\) modulo
\(\lambda\). The joint comparison rules this out by
degree. The following are the precise hypotheses used.

* Its section on the family in the plane of dimension
  \(k+1\) applies. The marked transverse first target has
  definite curvature, the actual normal is a kernel vector,
  and the reciprocal product has \(r\) linearly independent
  letters before restriction to \(K\). The primary top form
  uses only a basis, positive rational heights, their sum and
  the single relation with all coefficients nonzero. Thus
  its degree obstruction applies to the simple-vertex
  lowering letters as well. In particular it excludes
  any positive-rank rational parametrization passing through
  the generic marked value as in that argument.
* Since \(c\ge1\), the first nonconstant coefficient of
  \(\nabla g(\epsilon^c X)\) has degree at most two in \(X\).
  Indeed its order is at most \(2c\) by \(T_0\ne0\), and
  every degree above two has order at least \(3c\).
  The lower scaling subtracts \(\delta\) from the orders,
  without changing this comparison. The leading variation
  is a gradient on the fast plane by the symmetry and
  slow-column differentiations in the joint proof. Its
  order in the lower scaling is at most one by the
  fast target columns.
* If that order is less than one, the gradient vanishes
  on the displaced \(k\)-parameter family. Its potential
  has degree at most three. Thus the repeated prime
  containing that family is linear, with multiplicity
  two or three. This conclusion needs no radial equation,
  pin estimate or regularity of \(\lambda\).
  The remaining steps of the joint proof use only that
  conclusion and positive projected rank. For a nonradial
  normal to this hyperplane, the conormal equation controls
  the missing derivative. Multiplicity two is impossible
  and multiplicity three gives rational output reductions.
  For a radial normal the sections on the purely radial
  cubic and integral units exclude even an output in a
  quadratic integral extension, using the same marked
  reciprocal product. The proof in both cases uses the
  nonzero projection of the moving normal and the fact
  that a constant direction in the fast plane killed by
  those normals is radial. Both follow from definite
  curvature.
* If the order equals one, the last section of the joint
  proof requires a polynomial gradient map of degree at
  least three in the fast plane. A rank-deficient map
  gives the excluded rational image. At full rank the
  critical determinant or the minors on the transverse
  hyperplane are too small by the top form. This
  contradicts the degree bound two.

Thus \(j=0\). Because projection is injective on the
angular target columns, the sole fastest column is radial
in parameter residue. In particular \(C<c\). For a direct
check, the inverse on the saturated column lattice has
worst pole \(c\); after multiplication by \(\epsilon^c\)
its image in residue lies in the radial line. Yet it
takes the integral vector \(u_i\) to the \(i\)-th angular
basis vector times \(\epsilon^{c-C_i}\), so all \(C_i<c\).
The fastest normalized column has image by \(J\) a
nonzero multiple of \(\lambda\) at order \(L-c\).
Pairing with the \(u_i\) via symmetry proves (2).

## 3. Removing a possible early radial term

Let \(l\) denote the number of angular indices at \(C\)
and \(B=\langle\bar u_i:C_i<C\rangle\subset K\).
Use \(a\) for a fast angular index. As in (5) of
[the angular proof](A_WALL_ZERO_VALUE.md),
\[
                  B\perp\bar D_aY,\qquad \bar D_a B\subset B .
\]
Thus \(B\), the vector \(v\), and its \(l\) fast derivatives
together span \(K\). Indeed the \(l\) derivative classes
are independent modulo \(B\) by strict curvature; \(v\)
cannot lie in \(B\) by stability and is independent of
those classes modulo \(B\) by the normal equation. This
also proves the following useful implication. An integral
matrix whose reduction kills \(B,v\) and is constant under
the fast residue derivations must in reduction kill all
of \(K\).

Put \(\eta=\nu J\). If \(\eta<C\), the leading matrix
\(J_*=\operatorname{res}\epsilon^{-\eta}J\) kills \(U,v\)
by (1). It is constant under fast residue derivatives
since \(D_aJ=\epsilon^C T[u_a,-,-]\). Hence \(J_*\)
is supported on \(\lambda^2\), by symmetry and the
preceding implication.

Construct a matrix \(M\) on \(K\). If \(\eta\ge C\)
take the restriction \(J|_{K\times K}\). Otherwise,
with \(e=\lambda/\|\lambda\|\) and \(\pi\) the projection
onto \(K\), use the scalar Schur complement
\[
      M=J|_{K\times K}-\frac{\pi Je(\pi Je)^t}{e^tJe}.
\]
The denominator has exact order \(\eta\) since \(J_*\)
is supported on \(\lambda^2\). In this case put
\(B_\epsilon x=x-e(e^tJx)/(e^tJe)\) for \(x\in K\);
otherwise take \(B_\epsilon\) to be inclusion. It is
integral and reduces to inclusion. We have
\[
        M=B_\epsilon^t J B_\epsilon,\qquad
        D_i M=\epsilon^{C_i}B_\epsilon^t
                            T[u_i,-,-] B_\epsilon,              \tag{3}
\]
since the derivative of the tilt takes values in the
eliminated direction.

For the Schur complement, \(M\pi v_\epsilon=0\)
and \(M\pi u_i=B_\epsilon^tJu_i\). Without the tilt
these equalities still hold modulo \(o(\epsilon^C)\),
because \(v,\bar u_i\in K\) and \(\nu J\ge C\).
Consequently \(\nu M\ge C\). If the order were
smaller, its first matrix would kill \(U,v\) by (1),
and be constant along the fast parameters by (3).
It would kill all of \(K\), a contradiction.
Define \(M_*=\operatorname{res}\epsilon^{-C}M\).
We get
\[
 \begin{split}
      M_*B=0,\quad M_*v=0,\quad
         \bar D_a M_* &= T_0[\bar u_a,-,-]|_{K\times K},\\
         T_0[B,K,K]&=0,\qquad \bar D_a T_0=0 .                 \tag{4}
 \end{split}
\]
The slow vanishing follows by dividing (3) by
\(\epsilon^{C_i}\) at \(C_i<C\). Constancy of \(T_0\)
in the fast directions uses the integral fourth derivatives.

## 4. Strict inequality in (1)

Suppose \(2C<L\). Then \(M_*U=0\). Differentiate
\(\bar u_i^t M_* \bar u_j=0\) along each fast derivative.
Both terms differentiating the vectors vanish. Using
(4), we obtain \(T_0[U,U,U]=0\).

If \(F|_K=0\) there is nothing more to prove. Otherwise
the hyperplane \(U\) of \(K\) belongs to a finite list,
the linear factors of \(F|_K\). Thus it is stable under
the fast residue derivatives. In detail, choose the
defining linear form with one coefficient normalized to
one. The remaining coefficients are algebraic over the
field generated by the coefficients of \(F|_K\), since
the normalized set of factors is finite. They are killed
by every fast derivative by (4) and characteristic zero.

It follows that \(v\notin U\). Otherwise all its fast
derivatives would also belong to \(U\), contradicting
the spanning assertion in §3. Since \(M_*\) kills
\(U\) and \(v\), it vanishes. Applying (4) now gives
\[
                            T_0[U,K,K]=0 .
\]
Thus \(F|_K\) comes from the one-dimensional quotient
\(K/U\), as claimed.

## 5. Equality in (1)

Suppose \(2C=L\). Then \(c>C\) implies \(\eta<C\)
by (2). With the tilt of §3 we have
\[
                    M_* \bar u_a=\bar D_a\,\pi Y .
\]
Let \(E\) be the orthogonal complement of \(B\) inside
\(K\), of dimension \(l+1\). Along the fast motions it
is fixed by stability of \(B\). The restriction to \(E\)
of \(T_0\) is fixed as well. We exhibit an at most
quadratic map on \(E\) realizing the angular variations
as critical values, contrary to the primary top form.

Here are details integrating the derivative statements.
Use the successive formal flows of the \(l\) derivations
\(D_a\) at fixed \(\epsilon\), with parameters \(t\).
All preserve orders and the log displacement of \(s\)
has order at least \(C\) coefficientwise. Indeed the
first applied derivative on \(\log s\) introduces that
order, and every subsequent derivative preserves it.
After division by \(\epsilon^C\), denote the reduced
displacement by \(X(t)\). At any moving point a parameter
derivative is an integral combination of the transported
angular frame, by differentiating the angular coordinates.
For a slow frame direction \(i\) the coefficient is of
order at least \(C-C_i\), since the differentiated
displacement has order at least \(C\) and normalized
columns have independent residues. Thus in differentiation
of any unscaled integral coefficient family only the
fast directions contribute in residue. The slow
directions can still contribute to \(dX\), but only
in \(B\).

Use primes for transported residues and put
\(Z(t)=\operatorname{pr}_E X(t)\). Its differential
has rank \(l\) at zero. The transported \(B\) equals
the original \(B\), since its generators have derivatives
in their span under the moving fast directions. Equation
(4) and the angular derivative formula give
\[
              d(\pi Y')=M_*'dZ,\qquad
              d(M_*'|_E)= T_0[dZ,-,-]|_{E\times E} .
\]
The first equality is in \(K\) with range in \(E\).
Integration as formal series gives the polynomial map
\[
       P(Z)=\pi Y+M_*Z+\tfrac12 T_0[Z,Z,-]|_E,
            \qquad     \pi Y'=P(Z(t)),
\]
using the dot product to identify vectors and covectors.
Its derivative along the family is the symmetric
\(M_*'|_E\), which kills the projection of \(v'\)
by (4). This projection is nonzero, already at zero
since \(v\notin B\). The output rank is \(l\) by
strict curvature.

Over the algebraic closure of the angular coefficient
field, if the generic rank of \(P\) were at most \(l\),
its image closure would be that of the family by
dimension. Restricting to an affine \(l\)-plane of
full differential rank would give the forbidden
rational parametrization of a moving piece of the
reciprocal hypersurface. Otherwise the determinant of
the derivative is a nonzero polynomial of degree at
most \(l+1\) on \(E\). The family \(Z(t)\) fills a
prime hypersurface of that determinant, since it has
rank \(l\). Its image has rank \(l\) over the coefficient
field and is dominant on the marked hypersurface over
\(\mathbb C\), since the starting value is generic.
Inequality (3) of [the primary comparison](A_STRICT_ALTERNATE.md)
requires degree at least \(l+2\). As in §2 of this
note its top form applies with the actual lowering basis
of the marking. This contradiction proves the theorem's
cubic restriction in all cases.

## 6. Smooth factors

A product of three smooth vanishing block factors has
cubic \(F\) proportional to the product of their log
gradients. These are independent since they are supported
on disjoint blocks and kill common scaling on each.
No one can be parallel to \(\lambda\), which has at most
one zero entry. Restriction to \(K\) drops the dimension
of their span by at most one, so the product is neither
zero nor a cube.

For one smooth and one double block factor the cubic
is a linear form times a quadratic on disjoint blocks.
The quadratic is the Hessian form of the double factor,
of rank at least two by the real trace argument of
[the rank proof](A_WALL_RANK_TWO.md), §4, applied on
that block. Restricting to \(K\) retains its rank since
\(\lambda\) has a nonzero coordinate on the smooth
block, so the projection from \(K\) onto the internal
sum-zero space of the double block is onto. More
precisely, \(\lambda\) does not lie in that internal
space. The linear factor likewise remains nonzero.
Again this is neither zero nor a cube.

These conclusions refer to the lowest spatial jets.
They do not assume that the face factors extend to
the whole torus near the competing point.

## 7. A cubic on two clusters

**Corollary.** If the competing representation has at most
three odd Dynkin labels, the exposed face has multiplicity
at least four at the leading units. Under this bound the
only remaining higher-height possibility has a single
vanishing Schur block with three odd differences, two
distinct leading letter values, confluent evaluation
corank two, and multiplicity exactly four.

By §§6–7 of [the rank proof](A_WALL_RANK_TWO.md), any
cubic not already excluded by §6 here would be supported
in one block, with exactly two clusters of real letters.
At that singular point its nonzero cubic \(F\) is unchanged
by common translation of the log displacements within
the block. It is symmetric in the two clusters separately.
Nonzero factors, monomial shifts and changes to internal
sum-zero variables affect only its overall scalar.

The marked \(\lambda\) must be in the internal sum-zero
space of that block. Otherwise \(K\) projects onto the
entire space, so \(F\) itself is a cube by the theorem.
This is impossible by the real trace identity.
Use the radial equation giving (3) of the rank proof
before evaluating at the multiplicity-three zero.
A linear form whose cube gives
\(F\) is invariant under every within-cluster permutation,
by reality and the odd power. Thus for each equal pair
its normal derivative of the cube is zero. In scaling
all displacements by a parameter, the first-order term
of the drift from such a pair vanishes, since the
derivative of the cubic is zero in the root direction
and the drift coefficient has only a simple pole at
a general displacement. All other drift and eigenvalue
terms are later. The linear part of the Laplacian of
a nonzero real cube cannot vanish. This contradiction
can equally be read by applying the leading homogeneous
part of the radial equation before specialization.
Since \(\lambda\) has at most one zero entry and the
face is proper, our block has length \(n-1\), at least
four, and all its \(\lambda\)-entries are nonzero.

Let the cluster lengths be \(p,q\). Write their log
increments as \(x+\xi_i,\ y+\eta_j\), respectively, where
\(\sum\xi_i=\sum\eta_j=0\). Put \(d=x-y\). The space of
cubic forms with the stated invariances consists of
\[
       a d^3+d\left(b\sum_i\xi_i^2+c\sum_j\eta_j^2\right)
                     +e\sum_i\xi_i^3+f_*\sum_j\eta_j^3 .       \tag{5}
\]
This follows by symmetric polynomial generation in degrees
at most three, dropping sums that are identically zero.
In particular the restrictions varying each cluster alone
determine the form.

Use the notation of §7 of the rank proof. In corank two
vary a single cluster of size \(s\) with the other fixed.
Expand its columns at its common letter in successively
higher Taylor powers. To get a nonzero term at least
two column indices must be \(\ge s\), since the original
rank is deficient by two. The Taylor indices must be
distinct. Relative to \(0,\ldots,s-1\) the increase of
their sum is therefore at least four, from replacing
\(s-2,s-1\) by \(s,s+1\). For \(s=1\) there is no
possible term. Dividing out the cluster Vandermonde
shows both pure cubic restrictions vanish. This would
give \(F=0\) by (5).

In corank one the two clusters have
\(h_1+h_2=2,\ h_b+p_b=2\), where \(h_b\) counts dropped
top columns and \(p_b\) counts extra roots. Also
\(s_b\ge h_b+1\). The pure cubic at cluster \(b\)
is a nonzero multiple of the Schur polynomial
\[
                             s_{(3-h_b,1^{h_b})}.
\]
Indeed two column replacements would already cost four.
The least single replacement giving nonzero determinant
omits column \(s_b-1-h_b\) and adds column \(s_b+p_b\)
by the dependence and the first extra derivative of the
kernel polynomial. Its cost is exactly three. The
alternant of these powers divided by the Vandermonde gives
the stated hook. The log increment scales the linear
part of each ordinary increment in a cluster uniformly.

If a cluster has size one, its \(h_b\) is zero. Translating
so its increment is zero leaves the elementary symmetric
cubic \(e_3\) on the other cluster. The relation defining
\(K\) becomes a single linear equation with all coefficients
nonzero in these difference variables. The vectors supported
on pairs and satisfying that equation span its kernel.
On all of them \(e_3\) vanishes, so a cube restriction
would be zero. But on any triple of indices choose a
vector with those three entries nonzero satisfying the
relation, giving a nonzero value. This excludes that case.

Now \(p,q\ge2\). Normalize \(a=1\) in (5), possible by
the nonzero hook value on all ones. Then \(b,c\ne0\);
the cubic power-sum coefficients \(e,f_*\) are nonzero
whenever the corresponding length is at least three.
For example on \(s\) letters with mean \(z\) and
centered deviations \(u_i\), the three hooks have terms
in \(z^3,\ z\sum u_i^2,\ \sum u_i^3\) as follows.

| Hook | \(z^3\) | \(z\sum u_i^2\) | \(\sum u_i^3\) |
| --- | ---: | ---: | ---: |
| \((3)\) | \(\binom{s+2}{3}\) | \((s+2)/2\) | \(1/3\) |
| \((2,1)\) | \(s(s^2-1)/3\) | \(-1\) | \(-1/3\) |
| \((1,1,1)\) | \(\binom{s}{3}\) | \(-(s-2)/2\) | \(1/3\) |

If the relation defining \(K\) leaves \(d\) free,
the restriction being a cube forces it to be precisely
\(d^3\), by its \(d^3\) and \(d^2\) coefficients.
Putting just one block of deviations nonzero and
satisfying the relation forces that block to have length
at most two, since its quadratic contribution has
nonzero coefficient. Thus \(p=q=2\).

Otherwise the relation is \(d=L_1(\xi)+L_2(\eta)\)
for linear forms \(L_1,L_2\). The terms of bidegrees
\((2,1),(1,2)\) in the restricted polynomial are
\[
    (3L_1^2+b\|\xi\|^2)L_2,\qquad
    (3L_2^2+c\|\eta\|^2)L_1 .                                   \tag{6}
\]
If exactly one \(L_i\) is zero then just one of (6)
vanishes, impossible for a cube or zero. If both are
zero, any centered cubic sum on at least three variables
is nonzero and cannot be a cube. Indeed a real linear
cube root would have to be symmetric on the sum-zero
space, hence zero. Restriction to each separate centered
block forces \(p=q=2\).

If neither \(L_i\) vanishes, either both expressions in
(6) vanish, forcing both centered blocks to have dimension
one by the quadratic ranks, or both are nonzero. In the
latter case the putative cube root must be the sum of
nonzero multiples of \(L_1,L_2\), by comparison of
the linear factors in (6) on their separate blocks.
Hence each norm square must be a multiple of its
corresponding \(L_i^2\), again forcing \(p=q=2\).

Finally two clusters of size two mean precisely four
letters in this block. All three exponent gaps are even.
Up to a monomial its polynomial is then the product of
all pair sums times a positive Schur polynomial in
the squares. At a zero with these multiplicities both
clusters have opposite values and the order is four.
This excludes the cubic. Combined with the bounds of
§7 of the rank proof, the corollary follows.
