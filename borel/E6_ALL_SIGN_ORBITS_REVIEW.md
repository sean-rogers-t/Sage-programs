# Counting distinct germs at infinity in the E6 sign estimate

Use the notation and ordering of [the sign orbit theorem](E6_ALL_SIGN_ORBITS.md).
Work over \(\mathbb C\) on the ordered Cartan of simply connected E6
with the original trace normalization, nonzero dominant integral
weights and effective character lattice \(Q+\mathbb Z\lambda\).
Roots have squared length two and the edges are \(13,34,45,56,24\).
Write \(D\) for the reduced nonconical ramification support of any
nonempty product of distinct packet signs.

**Sharp bound (project deduction with exact finite checks).**
For every such product,
\[
                         \boxed{\deg D\ge6480}.
\]
Equality holds exactly for the singleton \(\omega_1\) or
\(\omega_6\). In fact the distinguished branch in the sign
orbit theorem has degree strictly greater than 6480 for
every other nonzero weight. This says nothing about the
number of folds over a general point of that branch.

**First bound.** Sections 1–4 give the intermediate estimate
\[
                             \deg D\ge2160.                    \tag{1}
\]
For this improvement it suffices to use a second choice of omitted
nodes and a single extra calculation for \(d\omega_2\). In the
latter calculation one can distinguish at least 16 local graphs
at the same hyperplane even without computing a resultant. The
bound uses the earlier packet signs and critical primes as inputs.

## 1. Which critical prime is being used?

Write \(J=K A\) for the log Jacobian determinant, with \(K\) the
distinguished prime. These are the points of the argument where
the hypotheses on the factors matter.

* The end and internal ray results give \(J=K\) up to units.
  For the other supports the [simple tangent theorem](WALL_FACE_SIEVE.md)
  and the [mixed vertex theorem](E6_ALL_VERTEX.md) give a
  complementary orbit hull even if the actual polynomials differ.
  At a dominant cost the face of this hull, up to translation,
  uses only the roots of zero cost. Hence after division by its
  monomial order its initial is nonzero at general retained torus
  arguments and independent of the ratios of the omitted letters.
* On deletion of 1 and 6 with nonconstant \(D_4\) top character,
  the leading determinant in the two omitted letters has a
  nonzero derivative in the second letter at the origin. Its
  unique analytic graph belongs to \(K\) at general angles by
  the preceding observation. This membership extends to the
  angle at the identity by closure, allowing the initial of
  \(A\) to vanish there. To work with nonintegral projected
  exponents, take a finite torus cover and use local branches
  away from zero in the omitted letters. The limiting graph
  of their ratio is determined by ordinary integral deficit
  powers. Thus the plane meridian really measures \(K\).
* When just 1 and 6 are active the initial of the entire
  complement for equal active costs is a monomial by the mixed
  vertex table. It cannot vanish along the selected ordinary
  arcs at small nonzero parameter. For the exceptional 650
  the extra argument in §3 of the sign orbit theorem works
  without a determinant factorization computation. After
  deletion of 6 the centered \(D_5\) vector gives the bordered
  determinant \(4e_4(z_i+z_i^{-1})\), by a Schur complement
  on the diagonal. Its dominant hull vertex \((1,1,1,1,0)\)
  pairs to zero with the first vector simple coroot. A positive
  first label in the complement would contribute a segment on
  the corresponding simple wall in the \(D_5\) face. The full
  face there is a point, impossible for such a Minkowski sum.
  The reverse end works too, and no other labels are allowed.
  This gives \(J=K\) up to units in this case.

Thus one may use **the same** irreducible odd branch
\(B_\lambda=\overline{F_\lambda(K)}\) from the first row
appearing in the product. The triangular comparison with later
rows is the input of [the joint sign argument](E6_ALL_JOINT.md)
and [the ordinary rows](WALL_E6_JOINT.md). The remaining task
is to bound the degree of this one branch.

## 2. Two-node deletions

The calculation of §2 of the sign orbit theorem also works for
any pair whose retained diagram has rank four with a positive
label in every connected component, provided there is a weight
with deficit one at either omitted node and zero at the other,
in each order. In fact the retained log covariance is nonsingular
by the active components, the leading Hessian has just the one
missing direction, and the two first layers are nonzero. With
\(a_i=(\lambda,\omega_i)\), the same linear term of the
determinant yields a graph, normal \(a_j\omega_i-a_i\omega_j\)
and height \(a_i+a_j\). Its top-form multiplicity bound is the
numerator of this height. The complementary initial is nonzero
at general angles as in §1.

By diagram symmetry assume \(d_1\ge d_6\), using \(d_i\) for
the ordinary labels. Exclude for the moment \(d\omega_2\) and
\(d(\omega_1+\omega_6)\). Delete 2 and 6. The retained chain
\(1,3,4,5\) has a positive label, and paths from such a label
supply both first layers. One has
\[
 \begin{split}
 3(a_2-a_6)&=d_1+3d_2+2d_3+3d_4+d_5-d_6>0,\\
 3(2a_6-a_2)&=d_1+2d_3+3d_4+4d_5+5d_6>0,\\
 3(a_2+a_6)&=5d_1+9d_2+10d_3+15d_4+11d_5+7d_6.
 \end{split}
\]
The normal \(a_6\omega_2-a_2\omega_6\) is conjugate to
\[
                  (2a_6-a_2)\omega_1+(a_2-a_6)\omega_3 .
\]
Apply simple reflections at
\(6,5,4,3,1,2,4,3,5,4,2,6,5,4,3\) in that order.
The stabilizer is \(W(A_4)\) and opposition changes the support,
so there are \(51840/120=432\) distinct hyperplanes.
The numerator of \(a_2+a_6\) is at least five. Indeed the
only possible positive multiples of three below 15 in the
last row compatible with \(d_1\ge d_6\) are 9 and 12, coming
from the two excluded families. This proves (1) here.

For \(d(\omega_1+\omega_6)\) delete 2 and 3. Both retained
components, \(1\) and \(4,5,6\), are active. A path from 6
to 2 and the edge from 1 to 3 supply the layers. The heights
are \(2d,3d\), and the normal \(3\omega_2-2\omega_3\) has
dominant representative \(\omega_1+\omega_5\). Its stabilizer
has type \(A_3+A_1\), and opposition again changes the support.
This gives
\[
                      \deg B_\lambda\ge1080\cdot5d.
\]

## 3. An extra hyperplane for \(d\omega_2\)

For \(d=1\) the [adjoint branch degree](E6_ARITHMETIC_MONODROMY.md)
is 8748. Assume \(d\ge2\). The determinant is irreducible by the
[end theorem](WALL_DET_END_RAYS.md). We expose the leading
character by cost one at node 5 and zero elsewhere. This leaves
the active \(A_4\) on \(2,4,3,1\) and the inactive \(A_1\) at 6.
Use centered radial lowering letter \(x\), five defining letters
\(t_i\) of the chain with product one, and \(z\) with
\(z^2=t_{\rm tor}^{\alpha_6}\), on a finite monomial cover.
Write \(h_d\) for a complete symmetric function. Then
\[
     \Phi=x^{-2d}\big[H(t)+x K_1(t)(z+z^{-1})+O(x^2)\big],
      \qquad H=h_d,\quad K_1=s_{(d,1,1)} .                       \tag{2}
\]
Indeed \(a_5=2d\). In grade one the roots using 5 once form
the tensor product of the second exterior power on the chain
and the defining two-dimensional representation at 6, after
centering. One can see this by the root list, or by lowering
the root vector for \(-\alpha_5\) under the retained Levi.
The grade-one Weyl numerator correction subtracts the term
of highest weight increased at both attachments, since
\(d_5=0\). In a reduced expression a first use of 5 after
any lowering at a neighbor already costs at least two, so the
only contributing coset besides the identity is the simple
reflection there. Thus the coefficient on the chain is
\(h_d e_2-s_{(d+1,1)}=s_{(d,1,1)}\) by Pieri. This fixes the
choice of chain orientation in (2).

Take general angular letters \(t\) with \(H K_1\ne0\) and
invertible Hessian of \(\log H\) in the four chain coordinates.
These conditions hold near the positive identity by covariance
and positivity. In the log Hessian of (2) divided by \(x^{-2d}\)
the block on the radial and chain coordinates is invertible
at \(x=0\). This follows by the radial Schur complement, giving
\(H D^2\log H\) on the chain. The final diagonal after eliminating
that block is
\[
                     xK_1(z+z^{-1})+O(x^2).
\]
The mixed terms involving \(z\) have order at least one before
this elimination. Dividing by \(x\) gives a simple zero at
\(z=i\), so \(z=i+O(x)\) solves the critical equation. All
such points are on the specified branch after applying the map.

Use \(Y=-(2d)^{-1}D_x\Phi\), \(w=D_z\Phi/Y\), with \(D\)
logarithmic. Use the four chain components divided by \(Y\)
as the other normalized outputs, denoted \(G\). The limiting
values on the critical graph are
\[
  Y=x^{-2d}(H+O(x)),\qquad w=2i x K_1/H+O(x^2),\qquad
  G=\nabla\log H+O(x).
\]
Thus \((w,G)\) are regular local coordinates for the critical
graph near infinity. In the variable \(T=1/Y\) its image is
a graph with leading term
\[
       T=(2i)^{-2d} w^{2d} L(t)+O(w^{2d+1}),\qquad
          L(t)=\frac{H(t)^{2d-1}(\prod_i t_i)^d}{K_1(t)^{2d}} .
                                                                  \tag{3}
\]
The product factor writes the coefficient in arbitrary homogeneous
letters, first defined with product one. It follows from the
degrees \(d,d+2\) of \(H,K_1\). The variable \(t\) on the
right is a local inverse of the limiting angular map at \(G\).
The hyperplane \(w=0\) is perpendicular to \(\alpha_6\).

## 4. Separating sixteen graphs

In arbitrary projective letters the limiting angular map can be
written with five outputs
\[
       G_i=t_i\partial_i H/H,\qquad \sum_i G_i=d,                \tag{4}
\]
equivalent to the four chain coordinates by a fixed affine
change. We distinguish germs at the target \((d,0,0,0,0)\).
This special target is used only for the rational angular
calculation. The critical points of §3 themselves will use
nearby general \(G\).

Set \(t_1=1\). For each subset \(S\subseteq\{2,3,4,5\}\) of
size \(m>0\) put \(t_i=r\) on \(S\) and \(t_i=0\) on the
other three or fewer positions. Choose any root \(r\) of
the derivative of
\[
  P_m(r)=h_d(1,\underbrace{r,\ldots,r}_{m})
        =\sum_{j=0}^d\binom{m+j-1}{m-1}r^j .
\]
Such a root exists since \(d\ge2\) and is neither zero nor
one by positivity of the relevant coefficients. From
\[
    (1-r)P_m'=mP_m-(d+m)\binom{m+d-1}{m-1}r^d
\]
and its derivative, \(P_m\) and \(P_m''\) are nonzero there.
For \(S\) empty just take the coordinate vertex.

These are 16 regular inverse germs of (4). The derivatives of
\(H\) on \(S\) vanish by symmetry and \(P_m'=0\). In that
block the Hessian of \(H\) in ordinary letters has equal
off-diagonal entries with diagonal twice their value, by the
generating function \(\prod_i(1-t_i u)^{-1}\). Thus it is
\(P_m''(I+\mathbf1\mathbf1^t)/(m(m+1))\), also valid for
\(m=1\). The Jacobian of (4) in this block is the same matrix
times \(r/H\). Each row outside \(S\) other than the first
has just its nonzero diagonal derivative \(h_{d-1}/H\), since
\[
 h_{d-1}(1,r,\ldots,r)
   =P_m-\binom{m+d-1}{m-1}r^d
   =\frac d m\binom{m+d-1}{m-1}r^d.
\]
At the coordinate vertex all four diagonal derivatives equal one.

For \(i\ge2\) outside \(S\), in the corresponding local ring
\(G_i\) is \(t_i\) times a unit. The function \(K_1\) does not
vanish identically on \(t_i=0\), since it is the nonzero Schur
polynomial of length three in the remaining four letters.
Consequently on this inverse germ \(L\) has order exactly
\(d\) along \(G_i=0\). For \(i\in S\) all coordinates of
the numerator in (3) that vanish at the special point give
only the other divisors \(G_j=0\) there. Hence the order along
\(G_i=0\) is nonpositive. This separates all 16 meromorphic
germs even where their values at the center are undefined.

Choose nearby general \(G\). The 16 values become nonzero,
finite and pairwise different. All letters are now nonzero
and the chain Jacobian is invertible, as required by §3.
For each such angular inverse there is a graph (3) at the
same target direction. In the local ring of convergent power
series in \(T,w,G-G_*\) at a general such \(G_*\), the
homogenized branch equation is divisible by each of the 16
distinct graph equations \(T-\psi(w,G)\). Each is prime,
by substitution. Hence their product divides the equation.
Setting \(T=0\) proves that its leading homogeneous part
has multiplicity at least \(16\cdot 2d\) along \(w=0\).
The calculation counts distinct image equations and requires
no generic one-to-one assertion on the source critical divisor.

There are 36 root hyperplanes. In addition deletion of the two
long ends 1 and 6 gives 27 minuscule hyperplanes, each with
multiplicity at least \(2d\), by the sign orbit theorem.
These sets are disjoint. We obtain
\[
                  \deg B_{d\omega_2}\ge
                       (36\cdot16+27)\,2d=1206d .
\]
This proves (1) in every case.

## 5. Distinct angular values count with the full numerator

Return to the two-node calculation of §2. Write \(a=a_i,\ b=a_j\)
and \(a+b=u/\ell\) in lowest terms. For the applications in
§§6 and 8 both \(A_i=\ell a\) and \(A_j=\ell b\) are integral.
Let the first layer characters be \(X_i,X_j\), so the expansion
in centered letters starts with
\[
     \Phi=x^{-a}y^{-b}\big(H+xX_i+yX_j+O((x,y)^2)\big).
\]
Use the normalized plane components \(Y,w\) of the sign orbit
theorem and four angular outputs divided by \(Y\). At leading
order the latter are \(G=\nabla\log H\). Consider inverses of
this limiting angular map with nonzero \(H X_i X_j\) and
invertible Jacobian. The calculation of the critical graph
works at any such general angle, by the same radial Schur
complement as in §3. It gives
\[
   \frac yx\longrightarrow-\frac{b^2 X_i}{a^2 X_j},\qquad
   \frac wx\longrightarrow\frac{(a+b)X_i}{a^2H},\qquad
   x^a y^bY\longrightarrow H .
\]
Consequently
\[
     w^uY^\ell\longrightarrow c\,\mathcal L,\qquad
     \mathcal L=X_i^{A_i}X_j^{A_j}H^{\ell-u},                    \tag{5}
\]
where \(c\ne0\) depends only on the fixed normalization and
\(a,b\). These formulas hold on the common finite torus cover
centering the letters. We use ordinary local sections for the
angular letters and account for radial powers below.

If \(\mathcal L\) takes at least \(k\) different values on
regular inverses at the same angular output, the top homogeneous
term of the reduced equation of \(B_\lambda\) contains the
associated hyperplane to multiplicity at least **\(ku\)**.
Indeed the values stay distinct for nearby general output, so
we can avoid vanishing of the complementary initial as in §1.
Each inverse gives a graph, since \(w\) moves to order one
and the remaining normalized outputs are regular parameters.
Put \(w=s^\ell\) and \(T=1/Y\). On a graph \(T\) starts
with \(s^u\) times a unit whose constant term has \(\ell\)-th
power \(1/(c\mathcal L)\). This follows by solving first
for \(x\) and the angles, then extracting a local root of
the resulting analytic unit in \(T^\ell\). Replacing \(s\)
by every \(\ell\)-th root of unity times \(s\) gives \(\ell\)
distinct choices because \((u,\ell)=1\). All solve the same
homogenized branch equation, which depends only on \(s^\ell\).
The \(k\ell\) resulting equations in \(T\) are distinct prime
graph equations as in §4. Set \(T=0\) in their product to
get order at least \(k\ell u\) in \(s\), thus \(ku\) in \(w\).

We will certify such regular angular values by reduction modulo
a prime. Use rational functions over the integers with all
denominators units at the chosen points. Lift the four independent
target coordinates to common integers. Each regular solution over
a finite field lifts by Hensel's lemma in the corresponding
unramified extension. Nonzero distinct residues stay nonzero and
distinct. These isolated nonsingular solutions of polynomial
equations over \(\mathbb Q\) are algebraic, so one can embed
the joint number field in \(\mathbb C\) and apply the preceding
argument. Only the limiting angular system is reduced in these
tests. No assumption on good reduction of the full branch
hypersurface is required.

## 6. The A4 angular system and the small weights

Retain the orientation \(d_1\ge d_6\) of §2 and first exclude
\(d\omega_2\) and \(d(\omega_1+\omega_6)\). The test at
\(2,6\) gives a lower bound \(432u\). For \(u>15\) this
already exceeds 6480. The remaining box has
\[
      5d_1+9d_2+10d_3+15d_4+11d_5+7d_6\le45.
\]
We apply (5) in the chain order \(1,3,4,5\) with five
defining letters \(t\). Write
\[
   \tau=(d_1+d_3+d_4+d_5,\ d_3+d_4+d_5,\ d_4+d_5,\ d_5,\ 0).
\]
In product-one letters the characters in (5) are
\[
   H=s_\tau,\qquad
   X_r=H e_j-\mathbf1_{d_r=0}\,s_{\tau+(1^j)},
      \qquad (r,j)=(2,3),(6,4).
\]
Here \(e_j\) is elementary symmetric. With the other missing
letter held at grade zero, the roots using node \(r\) once
supply the exterior power at its attachment. Equivalently
the grade-one negative root spaces are generated by the
negative simple vector at \(r\) under the retained Levi. This
follows by bracketing with the retained simple vectors and
using Jacobi to put the unique omitted vector first. Its
retained highest weight is the fundamental at the attachment.
In the Weyl numerator the first possible omitted reflection
costs \(d_r+1\), increased by any preceding lowerings at a
neighbor. At cost one preceding nonneighbors commute past
that reflection, giving precisely the simple-reflection
coset and the displayed subtraction as in (2).

The angular coordinates are as in (4), now with sum \(|\tau|\).
For arbitrary homogeneous letters (5) becomes
\[
     \mathcal L=X_2^{A_2}X_6^{A_6}H^{\ell-u}
                         \big(\textstyle\prod t_i\big)^{-C},
     \qquad C=\frac{3A_2+4A_6+\ell|\tau|}{5}.
\]
Indeed this corrects exactly the total homogeneity when
centering \(t\). Here \(a_2\) is integral and \(a_6\) has
denominator dividing three, giving integral \(A_2,A_6\).
Also \(3C=\ell(4d_1+6d_2+8d_3+12d_4+10d_5+5d_6)\).
If \(\ell=1\), the parenthesis is divisible by three by
integrality of \(a_6\).

The [finite check](tools/check_e6_all_sign_orbits_review.py)
enumerates the box with \(u\le15\) and the indicated exclusions.
There are 101 tuples. For 95 of them it finds the following
numbers of distinct values at one regular target per tuple.

| Field | Two values | Three values | Four values |
|---|---:|---:|---:|
| \(\mathbb F_7\) | 86 | 1 | 0 |
| \(\mathbb F_{11}\) | 4 | 2 | 2 |

Specifically, it constructs the Schur polynomial by interlacing
partitions, enumerates letters \((t_1,t_2,t_3,t_4,1)\) up to
permuting the first four, and reorders each solution to match
a common ordering of the output. It reevaluates every chosen
witness in this order. For \(H=\sum m_\nu t^\nu\) the tested
four by four matrix is
\[
   \left(\sum m_\nu t^\nu\nu_i\nu_j-H G_iG_j\right)_{1\le i,j\le4},
\]
which is the log Jacobian of \(G\) multiplied by \(H\).
All the required nonvanishings are checked directly. Except
at \(\omega_4\), the target count is \(\lfloor15/u\rfloor+1\),
so \(432ku>6480\). At \(\omega_4\) we have \(u=5,\ k=3\).
Deletion of 1 and 6 adds a disjoint orbit of 27 hyperplanes
with height four, giving strict inequality there too.

The six remaining tuples have direct tests.

* \(\omega_5\) is the diagram mate of the tested \(\omega_3\).
  For \(\omega_1\) the [minuscule theorem](EXCEPTIONAL_MINIMAL_MONODROMY.md)
  gives degree exactly 6480.
* For \(\omega_1+\omega_2\) we have \(u=14\). Deletion of
  1 and 6 adds the normal \(5\omega_1-7\omega_6\) with
  line orbit 270 and height four. Thus \(432\cdot14+270\cdot4>6480\).
* For \(\omega_1+e\omega_2+\omega_6\), \(e=1,2,3\), delete
  2 and 3. The two retained components are active as in §2,
  and the two heights are \(2+2e,\ 3+2e\). The dominant
  normal is \((1+2e)\omega_1+\omega_5\), giving
  \(1080(5+4e)>6480\).

For the excluded \(d(\omega_1+\omega_6)\) the estimate of §2
already suffices for \(d\ge2\). At \(d=1\) delete also 1 and 3.
The retained chain \(2,4,5,6\) is active, and node 1 itself
and the path \(6,5,4,3\) provide the first layers. The normal
\(3\omega_1-2\omega_3\) has dominant representative
\(\omega_2+\omega_6\) with line orbit 432. This adds
\(432\cdot5\) to \(1080\cdot5\). All disjointness claims here
follow already from unequal orbit sizes.

## 7. More angular values for multiples of the adjoint weight

For \(d\omega_2\) the degree is 8748 at \(d=1\) and the
bound \(1206d\) of §4 suffices for \(d\ge6\).
For \(d=3,4,5\) we separate **every** root of \(P_m'\)
in §4, with the subset \(S\) fixed. Abbreviate
\(h_j=h_j(1,r,\ldots,r)\) with \(m\) equal letters \(r\).
Pieri gives \(K_1=e_2 h_d-e_1 h_{d+1}+h_{d+2}\) in the
five letters of §3. At the specified stationary point with
\(m\ge2\) this is
\[
       Z=\left(mr+\binom m2r^2\right)h_d-(1+mr)h_{d+1}+h_{d+2}.
\]
For these three \(d\)'s the nonvanishing at every such root
is checked by a gcd below. At \(m=1\) this specialization
vanishes identically. Its derivative in each outside letter
at zero equals \(r h_{d-1}\), by removing the bottom box of
\((d,1,1)\) in the branching rule to two letters. Since
\(t_j=G_j(h_d/h_{d-1}+O(G_2,\ldots,G_5))\) on the outside
positions \(j\ge2,\ j\notin S\), the first-order term of
\(K_1\) is then \(r h_d\sum_{\rm outside}G_j\).
In this case put \(Z=r h_d\).

Approach the target along a general line in \(G_2,\ldots,G_5\).
Remove from \(L\) of (3) the common factor
\(\prod_{\rm outside}G_j^d\), divided additionally by
\((\sum_{\rm outside}G_j)^{2d}\) in the case \(m=1\). The
resulting leading coefficient is
\[
        L_0=\frac{h_d^{\,2d-1+(4-m)d}r^{md}}
                    {h_{d-1}^{(4-m)d}Z^{2d}} .
\]
In each of the twelve pairs \((d,m)\) the finite check in
\(\mathbb Q[r]/(P_m')\) verifies that the denominator is
coprime to \(P_m'\) and that the powers
\(1,L_0,\ldots,L_0^{d-2}\) have rank \(d-1\) over \(\mathbb Q\).
Since \(P_m'\) is squarefree the latter test says exactly
that \(L_0\) has distinct values at the \(d-1\) roots, by
the Vandermonde determinant. Together with §4 this gives
\(k=1+15(d-1)\) distinct graphs. The bound
\(2d(36k+27)\) is respectively \(6858,13464,22230\).

## 8. The remaining weight \(2\omega_2\)

Delete 1 and 6 and choose the vector end of \(D_4\) at node
2 by triality. Write \(z_i\) for four orthogonal torus letters,
\(x_i=z_i+z_i^{-1}\), \(E_j=e_j(x)\) and \(V=E_1\). Then
the retained character is the traceless symmetric square
\[
                    H=V^2-E_2-5.
\]
Indeed the complete symmetric square of the eight vector
weights gives \(V^2-E_2-4\). For the half-spin characters
\(S_\pm\), the two first layers are, up to interchange,
\[
             X_1=V S_- - S_+,\qquad X_6=V S_+ - S_- .
\]
To see this, use the grade-one calculation of §6. In
\(H S_+\) the highest component is subtracted because the
omitted label is zero. The minuscule tensor rule applied
to \(2\epsilon_1\) leaves precisely the component with
highest weight \(\epsilon_1+\omega_-\), where \(\omega_-\)
denotes the opposite spin highest weight. Indeed a dominant
sum with a spin weight must have the second and third signs
positive, and the first sign determines the last by parity.
This lower component is also \(V S_- - S_+\) by the same
rule. The other layer follows by interchanging signs.

In particular
\[
 \begin{split}
    K_*&=X_1X_6=(V^2+1)(E_3+4V)-V(E_4+4E_2+16),\\
    \mathcal L&=K_*^2/H^3,\qquad
    G_i=(z_i-z_i^{-1})(V+x_i)/H .
 \end{split}
\]
Here \(a_1=a_6=2\), and \(K_*\) follows by squaring
\(S_+ \pm S_-=\prod_i(z_i^{1/2}\pm z_i^{-1/2})\).
The product thus descends to the displayed vector letters,
so a choice of spin lifts cannot identify distinct values.

The finite check takes \(G=(3,6,12,24)\) over
\(\mathbb F_{1009}\) and forms the four-variable algebra
\[
    R=\mathbb F_{1009}[x_1,x_2,x_3,x_4]\big/
       \big((x_i^2-4)(V+x_i)^2-G_i^2H^2\big)_{1\le i\le4}.
\]
Using a Gröbner basis and the standard monomial basis, the
check verifies the following facts.

* The dimension is 256. The multiplication matrices of \(K_*^2\)
  and \(H^3\) both have rank 256.
* The characteristic polynomial of multiplication by
  \(K_*^2/H^3\) has degree 256 and its gcd with its derivative
  has degree 128.

The characteristic is greater than 256, so there are 128
distinct eigenvalues over the algebraic closure. Each is
a value at some geometric point, counted with its local
length, by the decomposition of a finite algebra into
local factors. Opposite points \(x,-x\) give the same value.
They are different since \(G_iH\ne0\) and \(x=0\) fails
the equations (there \(V+x_i=0\)). This exhausts all 256
dimensions, so all points are simple. The equations recover
\[
              z_i=\tfrac12\big(x_i+G_i H/(V+x_i)\big)
\]
uniquely. Both \(V+x_i\) and \(z_i-z_i^{-1}\) are nonzero,
so changing to \(z\) and unsquaring the angular equations
preserve nonsingularity. More explicitly the derivatives
of \(x_i\) in \(\log z_i\) and of the squaring map at each
\(G_i\) are nonzero, and the clearing factor \(H^2\) is a
unit. Section 5 therefore yields
\[
                    \deg B_{2\omega_2}\ge27\cdot4\cdot128
                    =13824.
\]

## 9. Equality and reproducibility

We have proved the claimed strict inequality for every
distinguished branch other than the two minuscule ones.
If the first entry of the sign product is minuscule, the
only possible other entries are the other minuscule and
the 650. Each of these last three entries has irreducible
critical divisor, by §1 and the end theorem. Finite escape
is conical by the [joint argument](E6_ALL_JOINT.md), so
each of the three signs has just its one nonconical branch.
They are pairwise distinct. Thus the presence of a second
entry makes the bound strict. Either singleton minuscule
has degree 6480 by the minuscule theorem, proving the sharp
statement.

From the borel directory run

```sh
sage -python tools/check_e6_all_sign_orbits_review.py
```

The optional flag `--witnesses` prints the 95 modular targets,
angular values and regular letter tuples of §6. The checker also
verifies the specified Weyl words and orbit sizes, the rational
univariate calculations of §7 and the finite algebra calculation
of §8. It uses exact arithmetic throughout. The passage to
characteristic zero and the identification of the critical
prime are the mathematical arguments above.
