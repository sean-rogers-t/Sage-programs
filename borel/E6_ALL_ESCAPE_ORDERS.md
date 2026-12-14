# Angular stationarity and finite escape in E6

Use characteristic zero and the ordered Cartan. Write
\(F=D\Phi\) for the logarithmic gradient of the irreducible
character \(\Phi=\chi_\lambda\), with any nonzero dominant
integral E6 highest weight. A fixed invertible linear change
of target coordinates accounts for trace normalization.
Use the effective torus \(T_M\) with character lattice
\(M=Q+\mathbb Z\lambda\), packet degree \(p\) and log
Jacobian \(J=\det D^2\Phi\). The first calculation applies
in arbitrary rank \(n\), assuming a generically finite
gradient, zero interior to the weight polytope, and reduced
zero divisors for all proper face sums on their tori.

**Project deduction.** At an escaping place over a finite
target divisor, of index \(e\), the order of \(1/J\) is
at least \(e\). On an ordered general line let \(R_{\rm int}\)
be total finite packet ramification contributed by points
**inside** the torus. Then
\[
                R_{\rm int}\ \ge\ 6p+\sum_{\rm esc} e ,
                                                        \tag{1}
\]
where the sum uses all geometric escaping points over finite
targets on the line, even the unramified ones. In particular
the entire \(6p\) lower bound already holds away from escape.
Section 4 gives a conditional arithmetic application without
a full-volume hypothesis. Section 5 records what remains
uncontrolled.

## 1. The local identity

Normalize the projective target in the packet field. Work at
a prime above an affine divisor where the characters have a
nonzero order vector \(a v\), with \(a>0\) and \(v\) primitive.
Choose a basis of \(M\) with first letter \(t_0\) of order \(a\)
and angular letters \(t_i\), \(1\le i<n\), of order zero.
Write the target coordinates as \(h_0,\ldots,h_{n-1}\) in
the dual logarithmic frame, so that
\[
              d\Phi=\sum_{i=0}^{n-1}h_i\,d\log t_i .
\]
Boundedness of the \(h_i\) excludes a pole of \(\Phi\),
by the order of its differential on a transverse arc.
Taking residues gives \(a h_0=0\) at the divisor. Thus the
image divisor is the hyperplane \(h_0=0\). At a general
geometric point choose coordinates
\[
           h_0=s^e,\qquad h_i=y_i,\qquad
           t_0=s^a u_0(s,y),\qquad t_i=u_i(s,y)\ (i>0)
\]
with \(u_i\) units. Indeed the residual extension is
generically étale and the leading unit of \(h_0\) admits a
local \(e\)-th root. These are analytic coordinates over
the complex numbers, or formal ones after étale localization.

Take the exterior derivative of the preceding identity.
The \(ds\wedge dy_i\) coefficient gives
\[
             \partial_s\log u_i
                   =e s^{e-1}\partial_{y_i}\log u_0 .
\]
Consequently
\[
        u_i(s,y)=u_i(0,y)(1+O(s^e)),\qquad i>0 .                \tag{2}
\]
This improves first-order control to stationarity through
order \(e-1\) in every angular direction. It is essential
here that the map be a logarithmic gradient.

## 2. Inverse determinant and minors

Let \(\rho\) be the rank of the matrix of angular derivatives
\[
           C_0=(\partial_{y_j}\log u_i(0,y))_{i,j>0}.
\]
The least order of a character term of \(\Phi\) is negative.
Write the leading face sum as \(t_0^{-h}H(t_1,\ldots,t_{n-1})\)
for \(h>0\). The bounded gradient forces \(H=0\) and
\(D_i H=0\) on the angular residues. Hence
\(\rho\le n-3\) by reducedness. For E6 the reducedness
argument of [the path calculation](E6_ALL_PATH_REVIEW.md),
§3, applies to every lattice in use here. A repeated
nonmonomial factor would have to contribute positive width
to some edge of the face polytope, whereas every edge sum
is a geometric progression with simple roots even after a
finite monomial substitution.

In the ordered target coordinates the matrix of log derivatives
of the inverse is
\[
 M_*=\frac{\partial\log t}{\partial h}
   =\begin{pmatrix}
       a/(e s^e)+O(s^{1-e})& b^t\\
       b & C_0+O(s^e)
     \end{pmatrix},
      \qquad b_i=\partial_{y_i}\log u_0 .
\]
The cross terms are regular by (2) and the exact identity
preceding it. An angular minor of size \(k\) has order at
least \(e\max(0,k-\rho)\) by expansion around the rank-\(\rho\)
matrix. Expanding the full determinant along its first row
and first column now gives
\[
       \operatorname{ord}(1/J)
            \ge (n-2-\rho)e\ \ge e.                           \tag{3}
\]
Indeed the term using the exceptional diagonal loses \(e\)
and uses \(n-1\) angular rows, while every other term uses
at least \(n-2\) angular rows. Similarly all minors of
size \(n-1\) are regular, since even terms losing \(e\)
use \(n-2>\rho\) angular rows. In particular the entries
of \(D^2\Phi/J\) are regular there.

Write \(\eta=\bigwedge d\log t_i\) in the ordinary
\(ds,dy_i\) frame. Its order is at least
\[
                  (n-1-\rho)e-1\ \ge\ 2e-1.                   \tag{4}
\]
For a change to a finite torus isogeny above this packet
field, formula (3) scales by the extra local index. The
invariant form and Jacobian change by nonzero constants in
the chosen frames, so (4) scales with the usual differential
correction. This local assertion does not identify packet
permutations with permutations of isogeny lifts.

## 3. A line identity

For a general affine line in dimension \(n\) the complete
inverse curve is smooth on the normalization and cuts the
reduced divisors above infinity transversely, as in the
path calculation. Let \(R_{\rm fin}\) be its finite
ramification sum. The zero degree of the ambient log
volume on this curve, as a section by adjunction, is
\(R_{\rm fin}-np\). Equivalently use the divisor of the
rational function \(1/J\). At a general finite point
inside the torus its order is \(1-e\) exactly, since the
invariant volume is a unit. This also follows from the
open immersion of the quasi-finite locus of the normal
torus into the normalization in its field. A divisorial
place with unit characters lies in this locus at its
general point, since its center has dimension at least
\(n-1\) by the dimension of its target image.

At a general point above infinity the order of \(1/J\)
is \(ne+\delta_\infty\), where \(\delta_\infty\ge0\) is
the order of the invariant volume in a log frame there.
This is immediate from the pole \(ne+1\) of the pulled-back
affine volume. Summing the divisor gives the exact identity
\[
      R_{\rm int}=np+\sum_{\infty}\delta_\infty+
                         \sum_{\rm esc}\operatorname{ord}(1/J).
\]
Apply (3) to obtain (1) and
\[
       R_{\rm fin}\ge np+\sum_{\infty}\delta_\infty+
                     \sum_{\rm esc}\big((n-1-\rho)e-1\big).
\]
For a general path given by sections with prescribed polar
divisor of degree \(m\), the finite counts multiply by
\(m\), via transverse intersection with the finite target
divisors. The statement compares with line counts and
makes no assumption about the actual ramification at
poles of higher multiplicity.

As a check, for the [\(2\omega_1\) computation](E6_ALL_POWER_REVIEW.md)
we have \(p=60480\) and 80 escaping points of index two on
each of 27 hyperplanes. Thus (1) gives \(R_{\rm int}\ge367200\).
The known \(R_{\rm fin}=403920\) gives \(R_{\rm int}=401760\).
The bound allows substantial excess.

## 4. Intransitive subgroups under a single-interior-fold condition

Suppose for one highest weight that over the general point of
each affine divisor at most one interior packet is critical,
and if present it is an ordinary fold. Arbitrary escaping
points are allowed over the same divisor or any other one.
Take the split number-field and general ordered path setting
of [the interpolation theorem](E6_ALL_INTERPOLATION.md),
with base \(Y\) and base-point-free polar divisor \(A\)
of degree \(m>0\). If a subgroup preserves a subset \(I\)
of \(k\) packets for this entry with \(2\le k\le p-2\),
its coset curve has only finitely many degree-\(d\) points
with the same residue field as their projection whenever
\[
                                  d<9m .
\]
The argument passes through the subset curve and applies
also in larger joint lists with auxiliary isogenies by that
projection. The common constants are first adjoined as in
[the isogeny theorem](E6_ALL_ISOGENIES.md).

Indeed take \(q_i=\Phi(t_i)\) and
\[
            q=\sum_{i\in I}q_i,\qquad
            U=\sum_{\{i,j\}\subset I}
                      \frac{(q_i-q_j)^2}{J(t_i)J(t_j)} .
\]
The proof in [the full-fold calculation](E6_ALL_FULL_FOLDS.md),
§6, already gives the pole bound on \(q\), the infinity
estimate for \(U\), its nonvanishing, and the finite
estimate for pairs inside the torus. Any escaping reciprocal
determinant has **positive** order by (3), and its character
is regular by §1. Thus a pair involving escape still has
order strictly greater than minus the local index, even
after passage to a common splitting field, and this is
preserved under summation and descent. The same proof gives
\(f^*\omega_Y(10A)\hookrightarrow\omega_X\), as required
for interpolation. This covers the five full-volume rows
and, in particular, the [adjoint](E6_ARITHMETIC_MONODROMY.md)
with its nonempty escape locus.

## 5. Limits of the pair argument

Equation (3) controls the inverse determinant at finite
escape. It does not bound the pole orders of all torus
characters there by \(e\), or control the number of
simultaneous interior critical points. If two distinct
ordinary folds over the same divisor have different
character values, a pair consisting of one inverse from
each can have order \(-2\) in the common quadratic
parameter in §4. The descent estimate then fails for that
summand. A lower bound for the degree of the sign support,
even the [sharp one](E6_ALL_SHARP_AUDIT.md), does not
separate these folds. No all-weight assertion about the
single-interior-fold condition is used.

## 6. A height bound using the full Weyl numerator

This section sharpens the root monomial criterion of
[the arithmetic extension](E6_ALL_EXTENSION.md), §7.
For a divisorial place over an affine divisor or infinity
write \(-v\) for its torus order vector, now with the
entire multiplicity included. Assume \(v\ne0\) and make
it dominant. Write
\[
 H=(\lambda,v),\qquad B=(\theta,v),\qquad
 c=(\varrho,v),\qquad r=
 \begin{cases}
 0&\text{at an affine divisor},\\
 e&\text{at infinity},
 \end{cases}
\]
where \(\theta=\omega_2\) is the highest root,
\(\varrho=\sum_i\omega_i\) and \(e\) is the local index.
Write \(s_1\ge\cdots\ge s_6\ge0\) for the elementary
divisor orders of the matrix expressing the invariant
torus one-forms in a local log frame at the place. Thus
\(\delta=\sum_j s_j\) is the order of the invariant volume
in that frame. We claim
\[
             H\le r+10s_1+9s_2\le r+10\delta.                 \tag{5}
\]
The last inequality is strict at finite escape. This
replaces the coefficient 19 of the arithmetic extension.

The argument uses the **whole** numerator
\[
   N=\Delta\,\Phi=\sum_{w\in W}\det(w)t^{w(\lambda+\varrho)},
   \qquad
   \Delta=\sum_{w\in W}\det(w)t^{w\varrho}.
\]
These are defined on the effective torus, since
\(\varrho\in Q\) by opposition and \([P:Q]=3\).
The pole orders of \(N\) and of all its first invariant
derivatives are at most \(r+c\). Indeed this holds for
\(\Phi,D\Phi\) with \(r\) by the differential identity
of §1, and for \(\Delta,D\Delta\) with \(c\) by the
individual terms. Some invariant derivative of \(N\)
of order at most 20 has pole order exactly \(H+c\),
allowing order zero. In fact the maximal face terms
are a regular shifted orbit of the Levi with zero
\(v\)-cost simple roots. Evaluation of polynomials of
degree at most the number of positive Levi roots
separates every point of this orbit, as proved in §7
of the arithmetic extension by divided differences of
the basic invariants. The number is at most 20 since
the Levi is proper. Choose such a polynomial selecting
one term and substitute the logarithmic derivatives.

We give a derivative bound retaining the two largest
elementary divisors separately. Work over the local
discrete valuation ring. By Smith reduction choose a
unimodular basis \(b_j\) of invariant derivative directions
with **variable** regular coefficients so that
\(S_j=b_j\cdot D\) lowers orders by at most \(s_j\).
Indeed the dual log vector fields preserve valuation
ideals, and the coefficients of \(S_j\) in that frame
have poles bounded by \(s_j\). For each order \(m\)
consider all contractions
\[
              (D^m N)(b_{i_1},\ldots,b_{i_m}) .
\]
Here \(D^m\) means the tensor of the original commuting
constant-frame derivatives, with the \(b_j\) substituted
only afterwards. Suppose all contractions of order \(m-1\)
have pole orders bounded by \(C\). Then a contraction
of order \(m\) involving \(b_j\) has pole order at most
\(C+s_j\). Apply \(S_j\) to the shorter contraction and
subtract every term where it differentiates a direction
coefficient. Each such term still has order of differentiation
of \(N\) equal to \(m-1\), with one vector of pole order at
most \(s_j\) expressed in the unimodular basis. Hence the
same bound holds. This step accounts for the moving basis.

For \(2\le m\le11\) take the cost \(s_1\) per step.
At every \(m\ge12\) we may use **only** \(s_2\) per step.
Indeed every contraction except the pure \(b_1\) contraction
already has that bound. Let \(\xi\) be the first vector of
the dual basis. Its residue is nonzero. Among the homogeneous
basic E6 invariants of degrees \(2,5,6,8,9,12\), as in the
[coordinate line argument](E6_ALL_KOSTANT.md), some \(p_d\)
has \(p_d(\xi)\) a unit. Their common zero is the origin,
since an invariant product of translates of a general linear
form does not vanish at any prescribed nonzero vector.
The equation
\[
       p_d(D)N=p_d(\lambda+\varrho)N
\]
holds on every term of the entire numerator. Differentiate
in the constant frame another \(m-d\) times, then contract
these extra slots with \(b_1\). On the left the coefficient
of the pure \(m\)-fold \(b_1\) contraction is exactly
\(p_d(\xi)\). The remaining terms of order \(m\) involve
at least one cheaper direction, and the right side has
lower order. All coefficients here are regular. Thus
the pure contraction has the same bound, without extra
terms from differentiating the moving frame.

Induction gives pole bound \(r+c+10s_1+9s_2\) through
order 20, in either frame, proving (5). At finite escape
the matrix of torus differentials in the log frame has
residual rank at most \(1+\rho\le4\) by §2. Hence
\(s_2>0\) and \(10s_1+9s_2<10\delta\).

It is important to retain the full numerator in this
proof. A lower-degree invariant of the leading Levi
generally gives an equation only on the top face. The
discarded terms can still have poles and need not respect
the inductive estimates.

## 7. Application to larger weights

In §1 and §§7–9 of the arithmetic extension one may
replace the last row's sufficient hypothesis by
\[
 \boxed{\ \lambda-30\theta\ \text{has nonnegative
                 coefficients in the simple roots.}\ }
\]
In the same setting of general ordered paths this gives
finiteness for \(2d<13m\) on a packet curve, and on
joint coset curves whose subgroup fixes a packet of
this weight, with residue field unchanged by projection.

In fact \(H\ge30B\), and the pole order of a product of
up to three root monomials is at most \(3B\). At finite
escape (5) gives \(\delta>3B\), so multiplying the product
by \(1/J\) gives order strictly greater than \(-e\).
At infinity (5) gives \(\delta+e\ge3B\), so the
corresponding order is at least \(5e\). A finite point
with unit torus letters needs no estimate beyond ordinary
regularity of the volume. These are precisely the common
twist bounds on the nonempty products in the cited proof.
Thus its interpolation, low-degree torus curve and
variation arguments apply unchanged. This improvement
does not assert that the stated coefficient 30 is optimal.
