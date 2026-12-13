# Partial zero rows on signed angular facets in F4

## Scope and reduction

Consider the actual logarithmic character gradient of an F4
representation with strictly positive Dynkin labels. This is the
[Rogers torus formula](https://arxiv.org/abs/1701.01538) for the
[generalized Cayley map](https://arxiv.org/abs/math/0109066)
up to an invertible target normalization. Follow its general
vertex fold. By the [height reduction](F4_HEIGHT_REDUCTION.md)
and the [face analysis](F4_SINGLE_FACE_REVIEW.md), a competing
critical inverse can only have higher pole on a connected
three-dimensional facet, of type B3 or C3.

Here the angular limit is **off the angular Weyl denominator**.
The signed Weyl numerator is a determinant of three rows
\[
       S(t)=(\sin k_1 t,\sin k_2 t,\sin k_3 t)
\]
at three limiting arguments. The \(k_j\) are distinct positive
integers after a common uniform angle scaling. They are the
coordinates of the retained shifted highest weight, doubled for
B3. Call a row zero when its three entries vanish, and a derivative
row its derivative in its own angle.

**Partial-zero exclusion.** A competitor cannot have exactly
one or two zero rows. In particular this holds for two zero rows
whose derivatives are proportional, when the unperturbed angular
polar can have a curve of stationary points. The result includes
rank-one and rank-two degeneracies. The proof below is a local
project deduction. It extends to **all supports of size at least
two**. Section 9 treats a nonzero radial target and §§10–13
treat the orthogonal case using a different degree comparison.

We use the [angular critical-value obstruction](F4_SINGLE_FACE_REVIEW.md),
§5. Let \(e\) be the facet growth vector in simple gap one,
\(m\) the target Weyl direction and \(v\) a general leading
conormal in \(\ker m\). Here \(m(e)\ne0\) because a strictly
dominant weight pairs nontrivially with every root, and \(e\)
is parallel to one. In angular coordinates the projection \(w\)
of \(v\) is therefore general in three-space. At a fixed angular
center write \(f\) for the determinant in displaced angles.
The function in that obstruction at radial parameter zero has
the form
\[
           L=U\big(\partial_w f+B f\big),              \tag{1}
\]
where \(U\) is a unit and \(B\) is regular. Indeed angular
projection identifies \(\ker m\) with the perpendicular of
\(e\), and the face translation and denominator are units.
A common scalar multiple of \(w\) is immaterial. If
\(dL=0\) at the origin has isolated local length \(\mu\), a
competitor requires
\[
           \mu\ \ge\ (\sum_i a_i)/\gcd_i a_i\ \ge\ 55 ,
\]
with \(\lambda=\sum_i a_i\alpha_i\). When the initial stationary point is isolated we get at most 14.
For a moving critical line we prove a deformation version in §§4–8.

The elementary cubic, rank and contact classifications below
do not need strict dominance. At fixed centers with invertible
cubic polar we can alternatively apply the
[cubic polar theorem](F4_CUBIC_POLAR.md), including when
\(m(e)=0\). The length comparison of §§1–9 requires the stated nonzero
pairing. We distinguish the strict and mixed numerical bounds
in §§8–9.

## 1. Angular observations

Shift a zero argument to zero by subtracting it from all three
angles, and divide column \(j\) by the corresponding sign times
\(k_j\). All rows now come from
\[
 R(t)=(\sin(k_j t)/k_j)_j,\qquad R'(t)=C(t)=(\cos(k_jt))_j,\qquad
 R''(t)=-D R(t),\qquad D=\operatorname{diag}(k_j^2).
\]
Write \(A=(1,1,1)\), so
\(R(x)=xA-x^3 DA/6+O(x^5)\).
We use \(D\) on triples regardless of row or column convention.
Angles are complex logarithmic coordinates. Finiteness of a
list of angles means finiteness of their exponentials, sufficient
also upon taking finite lifts. In particular all zero rows have
finitely many angular choices.

The singular-zero and Hessian equations follow by taking the
highest part of the gradient and normal equations. Thus
\(f=df=0,\ f''w=0\) at the limiting point. Also \(f\) is a
Laplace eigenfunction, by permutation of frequencies in each
term. Its first nonzero homogeneous Taylor polynomial is harmonic.
This observation uses only the numerator.

Project \(R(t)\) modulo \(\mathbb C A\). Its projective ratio
is a nonconstant rational map in \(\exp(\mathrm i t)\), since
the three sine functions are linearly independent. Thus its base
points and stationary arguments outside the base points form
finite sets. We will use the following sharper facts.

1. If \(R(t)=\beta A\ne0\), then \(A,C(t),DA\) are independent.
   Indeed \(C_j^2=1-\beta^2 k_j^2\), so an affine expression
   for \(C_j\) in \(k_j^2\) would make the square of an affine
   polynomial equal to a nonconstant linear polynomial at
   three distinct points, impossible.
2. If \(R=R(t)\) and \(A\) are independent and \(P\) is their
   plane, the contact of \(R(t+z)\) with \(P\) has order at most
   three. Otherwise \(C,DR,DC\in P\). Write \(C=sA+t_1 R\).
   If \(s\ne0\), then \(DA\in P\) as well, making \(P\)
   invariant by \(D\), impossible since \(A,DA,D^2 A\)
   are independent. If \(s=0\), use \(DR=b A+c R\).
   Then \(1=bR_j+(c+t_1^2)R_j^2\) by the sine-square identity.
   In particular every \(R_j\ne0\). No two \(R_j\) can be equal
   since \(DR\in P\) and the \(k_j^2\) are distinct. Three
   values cannot solve this quadratic.

At isolated roots we use the following length rule. If leading
weighted homogeneous equations in three variables of weights
\(w_i>0\) have only the common zero at the origin, and their
degrees are \(d_i\), then the lifted local equations have length
\(\prod d_i/\prod w_i\). Indeed the leading equations form a
homogeneous regular sequence. In the weighted deformation the
parameter and the three equations are a system of parameters
in a regular local series ring. Thus they form a regular sequence
in either order, giving a finite flat deformation by preparation.
The special length follows from the Koszul Hilbert series. To
identify the length with that of the original completed local
ring one can also lift the homogeneous relations directly.
Any cancellation among initial multiples is generated by the
Koszul syzygies, which lift exactly. Subtract their lifts and
repeat to higher weight. This gives the leading ideal of the
completed equations. In the degree-three polar cases below
ordinary implicit elimination gives the same length directly.

## 2. Exactly one zero row

Use rows \(R(x),R(b+y),R(c+z)\), denoting the latter limiting
values by \(B,C\) and derivatives by \(B',C'\). Write brackets
for a three-row determinant. The required value and gradient
impose \([A,B,C]=0\). The Hessian has no entries except possibly
the two mixed ones \([A,B',C]\), \([A,B,C']\) and their
transposes. Both must vanish since a general \(w\) has
\(w_x\ne0\), even before proving finiteness of the angular
centers.

### Neither nonzero row projects to zero

There is a common plane through \(A,B,C\) and both derivatives.
Thus the two projected arguments are stationary, giving finitely
many choices by §1. Their contacts with the plane have orders
\(m_b,m_c\) in \(\{2,3\}\). The cubic part of \(f\) is
\[
                   x(a x^2+b_0 y^2+c_0 z^2),\qquad
                   3a+b_0+c_0=0 .                       \tag{2}
\]
The mixed \(xyz\) term vanishes by coplanarity. The coefficient
\(b_0\) is nonzero precisely at \(m_b=2\), and likewise for
\(c_0\). When both are nonzero the cubic Hessian is invertible
at general \(w\), giving \(\mu=1\) by (1). Indeed its determinant
is \(8b_0 c_0 w_x(3a w_x^2-b_0 w_y^2-c_0 w_z^2)\).

If \(m_b=2,m_c=3\), the polar in \(x,y\) is nondegenerate by
(2), since \(a=-b_0/3\). Solve \(L_x=L_y=0\) to obtain
\(x,y=O(z^2)\). At \(x=y=0\), \(L\) has order three in \(z\)
with leading coefficient a nonzero multiple of \(w_x\), by
the exact contact at \(c\). Substitution leaves this coefficient
unchanged since the first partials in \(x,y\) there are
\(O(z^2)\). Thus \(\mu=2\), also for the interchanged case.

If both contacts are three, the cubic vanishes. The first form
is the quartic
\[
              x\{b_1(y^3-x^2y)+c_1(z^3-x^2z)\},
                      \qquad b_1 c_1\ne0 .              \tag{3}
\]
In fact terms involving one first and one second derivative
of the nonzero rows vanish by coplanarity. The displayed
relations on the other coefficients follow by harmonicity.
The quartic has only ordinary nodes in the projective plane.
The cubic in braces meets \(x=0\) in three distinct points.
Away from that line at \(x=1\) its singularities require
\(3y^2=3z^2=1\), with nondegenerate diagonal Hessian.

For any quartic with only ordinary nodes, a general first polar
is a smooth projective cubic. Indeed the system of first polars
is base-free away from the nodes by Euler's formula. Bertini
smoothness applies there in characteristic zero. At a node
the quadratic part has rank two in a local affine chart, so
a general polar has nonzero differential there. The leading
gradient equations of (1) are therefore three homogeneous quadrics
with only the origin as common zero. This gives \(\mu=8\).

### Just one nonzero row projects to zero

Take \(B=\beta A\), \(C\notin\mathbb C A\). Since \(B'\)
is independent of \(A\), the condition \([A,B',C]=0\) fixes
a plane \(P=\langle A,B'\rangle\) containing \(C\).
There are finitely many choices of \(b,c\) by independence of
the three sine functions. Write \(m\) for the order of contact
of \(R(c+z)\) with \(P\), at most three by §1. Assign weights
\(m,m,1\) to \(x,y,z\). The first part is
\[
            x(a x^2+b_0 y^2+c_0 y z^m),\quad
            a b_0 c_0\ne0,\qquad 3a+b_0=0 .            \tag{4}
\]
Indeed \([DA,B,C]\ne0\) by §1 since \(C\) is in \(P\)
and independent of \(A\). The \(y^2\) term comes from
\(B''=-\beta DA\), and the linear-in-\(y\) coefficient from
\([A,B',R(c+z)]\). There is no term \(x z^j\) since \(B\)
is proportional to \(A\).

For \(m=1\) this has invertible cubic Hessian at a general
point by nondegeneracy of the transverse quadratic form, giving
\(\mu=1\). For \(m>1\) complete the square in \(y\) in (4)
with \(Y=y+c_0 z^m/(2b_0)\). At leading weight the polar
only uses \(w_x,w_y\). It is a nondegenerate binary quadratic
in \(x,Y\), plus
\(-w_x c_0^2 z^{2m}/(4b_0)\), up to the constant unit.
This follows because \(3a=-b_0\ne0\), and the \(z\)-derivative
has higher weight. The length rule gives \(\mu=2m-1\le5\).

### Both nonzero rows project to zero

Take \(B=\beta A,C=\gamma A\), a finite list. If \(A,B',C'\)
are independent, the cubic is a nonzero multiple of \(xyz\),
giving \(\mu=1\). Otherwise \(C'=rA+sB'\) with \(s\ne0\).
The three distinct entries of \(B'\) then satisfy
\[
           (r+sB'_j)^2=1-(\gamma/\beta)^2(1-(B'_j)^2).
\]
Comparing polynomials gives \(r=0,\ s^2=(\gamma/\beta)^2=1\).
After signing the row and displacement independently we can take
\(\gamma=\beta,\ C'=B'\). The first term is now
\[
                  -\tfrac{\beta}{6}[A,B',DA]\,
                        x(z-y)(x^2+3yz).
\]
Its coefficient is nonzero by §1. The two lines and smooth
conic have transverse intersections with no triple point, so
the polar test of (3) again gives \(\mu=8\). This completes
the one-zero case.

## 3. Two zeros with independent derivatives

After column normalization at the first zero, take the second
row to be \(E R(y)\), where \(E\) is diagonal with signs and
\(EA\) is independent of \(A\). By permutation and an overall
row sign take \(E=\operatorname{diag}(1,1,-1)\).
The third row is \(R(c+z)\) with \(C=R(c)\ne0\). The Hessian
forces \([A,EA,C]=0\) by its \(xy\) entry, hence \(C_1=C_2\).
This gives finitely many arguments. If \(C'_1\ne C'_2\), the
cubic is a nonzero multiple of \(xyz\), giving \(\mu=1\).
Otherwise the sine-square identities require \(C_1=C_2=0\),
since the two frequencies differ. The derivatives there agree
at \(1\) or \(-1\), so the third derivatives differ.

With weights \(3,3,2\) on \(x,y,z\), the leading form of
\(f\) is
\[
                  xy\{\alpha(x^2-y^2)+\beta z^3\},
                              \qquad\alpha\beta\ne0 .
\]
Indeed \(C\) is along the third axis, so the coefficients of
\(x^3y,xy^3\) are opposite and nonzero by \(k_1^2\ne k_2^2\).
The first polar at this weight, after removal of a constant
unit, is
\[
     P(x,y)+\beta(w_x y+w_y x)z^3,\quad
        P=\alpha(w_x\partial_x+w_y\partial_y)xy(x^2-y^2).
\]
The binary cubic \(P\) is squarefree for general \(w\),
as seen at \((w_x,w_y)=(1,0)\). Hence when \(z=0\) the
polar gradient forces \(x=y=0\). When \(z\ne0\) that
gradient would require \(w_x y+w_y x=0\) and \(P=0\) by
Euler's identity. But
\(P(w_x,-w_y)=-2\alpha w_x w_y(w_x^2+w_y^2)\ne0\)
generically. The case \(x=y=0,\ z\ne0\) is also impossible
by either transverse partial. We obtain
\[
              \mu=\frac{6\cdot6\cdot7}{3\cdot3\cdot2}=14 .
\]
This finishes the case of independent derivatives.

## 4. Two zeros with proportional derivatives

Let the original angles be \(a,b,c\), with the first two zero
rows and the third nonzero. Keep the original origin for this
calculation. Proportionality says the signs \(\cos k_i a\)
and \(\cos k_i b\) differ by a common sign. Write \(x,y,z\)
for displacements. In the numerator, at fixed \(c+z\), the
first two rows after column signs therefore have entries
\(\sin(k_i x),\sin(k_i y)\) up to row signs. We have the
exact factorization
\[
  f=P R,\qquad P=xy(x^2-y^2),\qquad
  R_0(z):=R(0,0,z)\ \doteq\ [K,K^3,S_a(c+z)] .             \tag{5}
\]
Here \(K=(k_i)\), \(S_a\) has the original sine entries
multiplied by the signs at \(a\), and equality \(\doteq\)
allows a nonzero constant. The quotient is even separately
in \(x,y\) and symmetric in them.

Put \(s=\operatorname{ord}_0 R_0\). Then \(s\le2\).
Otherwise \(S_a(c)\) and its second derivative belong to the
span of \(K,K^3\). Since the second derivative multiplies the
entries by \(-k_i^2\), this forces \(S_a(c)\) proportional
to \(K\) and nonzero. The first derivative cannot then lie in
that plane by §1 after normalizing by \(K\). The first
homogeneous part of \(f\), up to a constant, is
\[
              f_* =
   \begin{cases}
       P &s=0,\\
       Pz &s=1,\\
       P\big(z^2-(x^2+y^2)/10\big)&s=2 .
   \end{cases}                                                \tag{6}
\]
This uses symmetry and harmonicity, with
\(\Delta_{x,y}((x^2+y^2)P)=20P\).

### The first radial change

Let \(n_j=d_j+1\) be the shifted labels and \(n\) the one on
the omitted node. In the angular frames of the
[ray calculation](F4_SINGLE_RAYS.md) use
\[
 \begin{array}{c|cc}
       &K &n\\ \hline
 B3 &(2n_1+2n_2+n_3,\ 2n_2+n_3,\ n_3)& n_4\\
 C3 &(n_4+n_3+n_2,\ n_3+n_2,\ n_2)& n_1 .
 \end{array}
\]
In B3 the arguments are half vector angles, in C3 full vector
angles. Use a radial parameter \(u\) with omitted gap one,
so that
\[
     u^{a_*}\chi=\phi=U(u,x,y,z)
             \big(f+u^n f_1+\cdots\big),                       \tag{7}
\]
where \(a_*\) is the facet height, \(U\) a unit. Here \(f_1\)
is, up to a constant, the determinant with shifted frequencies
\(p_i=k_i+n\). Indeed the first omitted reflection adds the
same \(n\) to the three angular frequencies. All further minimal
left representatives have larger omitted deficit since their
inversion expansion contains the omitted simple root with
coefficient \(n\) and further positive roots involving that node.
The other Weyl denominator factors are included in the unit.

Use \(S_+(c+z)=(\cos(k_i a)\sin(p_i(c+z)))_i\). The leading
transverse changes have three cases.

* **Linear change.** If
  \[
       \ell=\sin(nb)\cos(na)x-\sin(na)\cos(nb)y
  \]
  is nonzero as a linear form, then
  \[
       f_1\doteq \ell T(z)+O((x,y)^2),\qquad
               T(z)=[p,\mathbf1,S_+(c+z)] .
  \]
* **Cosine zeros.** If \(\cos(na)=\cos(nb)=0\), the first
  change instead has
  \[
        f_1\doteq (x^2-y^2)V(z)+O((x,y)^4),\qquad
                 V(z)=[p^2,\mathbf1,S_+(c+z)] .
  \]
  Every shifted numerator determinant is divisible by
  \(x^2-y^2\).
* **Sine zeros.** If \(\sin(na)=\sin(nb)=0\), every shifted
  determinant is divisible by \(P\), with quotient symmetric
  and separately even in \(x,y\).

These cases are exhaustive. The displayed coefficients follow
by expansion of the two rows, which are proportional at
\(x=y=0\). To justify full divisibility, take any shifted
frequencies \(p'_i\), from a Weyl translate of \(\lambda+\rho\).
In the last two cases
\[
               (a\pm b)(p'_i\pm p'_j)\in2\pi\mathbb Z .
\]
Indeed in B3 the sums and differences are twice pairings with
long coroots, and each \(n_j(a\pm b)\) is a multiple of \(\pi\)
by the table and proportional signs. In C3 they are pairings
with short coroots, hence integer combinations of
\(2n_1,2n_2,n_3,n_4\). These give multiples of \(2\pi\)
at \(a\pm b\) by the same test. Thus on \(x=\pm y\) the
first two sine rows are proportional. In the sine-zero case
also \(a p'_i,b p'_i\in\pi\mathbb Z\) individually. In B3 an
individual frequency is a short-coroot pairing, an integral
combination of \(2n_1,2n_2,n_3,n_4\). In C3 all \(n_j\)
already give integer multiples of \(\pi\) at \(a,b\). This
proves the additional factors and symmetries in the sine case.

## 5. Necessary orders and fixed centers

Choose initially the radial complement perpendicular to the angular
space. Let \(p_0=\operatorname{ord}_\epsilon u\),
\(\delta=1/p_0,\ d=a_*-A\delta>0\), \(A=\sum_i a_i\), and
use \(u\)-orders below. Along any candidate we have
\[
 \operatorname{ord}(u^{a_*}F)=d,\qquad
 \operatorname{ord}(u^{a_*}v\cdot F)=\gamma=d+\delta,\qquad
 \operatorname{ord}\phi=d,                               \tag{8}
\]
where \(v\) is the moving conormal with projected limit \(w\).
For the last statement differentiate \(\chi\) on the arc using
\(u\,d/du\). The log tangent tends to \(-e\), and \(m(e)\ne0\).
Hence the character has the same pole as its gradient.
The fixed-angle derivative \(u\partial_u\phi\) has order
\(d\) as well, since the difference from the moving derivative
pairs the order-\(d\) angular gradient with angular velocities
of positive order. By (7) this implies \(d\ge n\), since
derivatives of the unit contribute \(O(u\phi)\).

We first treat the linear and cosine changes. The polar
\(u^{a_*}v\cdot F\) is an analytic unit times the angular
directional derivative of the numerator, plus analytic
multiples of that numerator and of its radial log derivative.
Its angular gradient vanishes. Put \(q=\min(\operatorname{ord} x,
\operatorname{ord} y)\), \(r=\operatorname{ord} z\), allowing
infinite orders. For \(q<\infty\) we claim
\[
                 2q+s\min(q,r)\ \ge\ n .                  \tag{9}
\]

For \(q>r\), the leading transverse gradient of the unperturbed
polar is a nonzero scalar times the gradient of
\(P_3=(w_x\partial_x+w_y\partial_y)P\) at the leading pair,
with order \(2q+sr\). Indeed \(P_3\) is squarefree, and
differentiating \(R\) rather than \(P\) has higher order.
For \(q\le r\), the leading test is the full gradient of
\(\partial_w f_*\) away from \(x=y=0\). This has no common
zero there for general \(w\). For \(s=0\) use \(P_3\).
For \(s=1,2\) the arrangement in (6) has only ordinary nodes
away from \([0:0:1]\), since the added line or smooth conic
meets the four lines transversely away from their center.
Apply the first-polar Bertini argument of §2. This proves
(9), as all other numerator terms have order at least \(n\)
even after two angular derivatives, and multiplying by units
cannot cancel the indicated leading gradients.

In the linear case (9) gives
\(3q+s\min(q,r)>n\), so the only possible order-\(n\)
term of the polar is a nonzero unit times \(\ell(w) T(0)\).
This conclusion also holds for infinite \(q\). By (8) we must
have \(T(0)=0\). Thus the center belongs to a fixed finite list
even if it was initially allowed to move.

In the cosine case \(q\) is finite by (8). Since every later
term has transverse degree at least two, (7) and (9) give
\[
                   d\ge n+2q\ge 3n/2.                    \tag{10}
\]
Here \(s\le2\) gives \(q\ge n/4\). If \(s=0\), then \(q\ge n/2\).
We claim that \(V(0)=0\) in this case. Otherwise substitute
\((x,y)=u^{n/2}(X,Y)\) and keep \(z\) unscaled. At order
\(3n/2\) the polar, up to a unit, is
\[
       R_0(z) P_3(X,Y)+c_1 V(z)(w_x X-w_y Y),
                     \qquad c_1\ne0.                     \tag{11}
\]
At \(z=0\) its transverse gradient has four simple zeros, all
with nonzero value. Indeed \(P=(X_+^4-X_-^4)/(8\mathrm i)\)
in \(X_\pm=X\pm\mathrm iY\), and
\(X^2-Y^2=(X_+^2+X_-^2)/2\).
Thus (11) splits into two cubics plus linear terms, one for
each \(X_\pm\), multiplied by \(w_\pm=w_x\pm\mathrm i w_y\).
The four possible critical values are nonzero constants times
\(w_+\pm \mathrm i w_-\), up to signs and a common scalar
depending on \(V,R_0\). They do not vanish for general \(w\),
contradicting \(\gamma>3n/2\). This proves the claim. When
\(s>0\), the equation \(R_0(0)=0\) itself fixes a finite list.
All these lists are finite by independence of distinct sine
frequencies.

### The case where the quartic persists

In the sine-zero case write (7) as \(\phi=U P R_*\), where
\(R_*\) is even separately and symmetric in \(x,y\) for every
\(u\), and \(R_*(0,x,y,z)=R(x,y,z)\).
No factor vanishes identically on the arc by (8).
Every angular and radial logarithmic derivative of \(\phi\)
divided by \(\phi\) is bounded, using the radial log derivative
and ordinary additive angular derivatives. Consequently
\(\partial_z R_*=O(R_*)\), excluding \(s=1\), and
\[
      4 R_*+x(R_*)_x+y(R_*)_y=O(u^q R_*) .                 \tag{12}
\]
This excludes \(s=0\). At \(s=2\), (6) shows that
\((R_*)_x=x(C+o(1)),\ (R_*)_y=y(C+o(1))\) with the same
nonzero \(C\). Hence \(R_*=O(u^{2q})\).

Write \(X,Y\) for the leading pair at scale \(u^q\) and \(B\)
for the coefficient of \(u^{2q}\) in \(R_*\). Then
\[
      4B+C(X^2+Y^2)=0,\qquad
      B\nabla P(X,Y)+C P(X,Y)(X,Y)=0 .                   \tag{13}
\]
The second equation follows from the transverse derivative
bounds at order \(5q\). If \(B=0\), \(X^2+Y^2=0\) at a
nonzero pair, so \(P(X,Y)\ne0\), a contradiction.
Hence \(P(X,Y)\ne0\) as well, since \(P\) has only simple
projective zeros. The ratio \([X:Y]\) belongs to a fixed finite
list by (13). Indeed the angular derivative
\(Y P_X-X P_Y\) is a nonzero binary quartic.

At order \(4q\) in the transverse Hessian the block, up to a
unit, is the Hessian at \((X,Y)\) of
\[
          P(H,K)\big(B+\tfrac C2(H^2+K^2-X^2-Y^2)\big).
\]
It is nonzero by its second radial derivative, \(-24 B P(X,Y)\),
using (13). The mixed entries with \(z\) and the radial log
direction are of higher order. Indeed both of these derivatives
of \(R_*\) are \(O(R_*)\), and either of their mixed derivatives
with \(x,y\) is \(O(u^q)\) by evenness. Unit derivatives give
only higher orders by (8) and (13). The displayed Hessian
depends up to scale only on \([X:Y]\), so cannot kill a general
transverse normal. This excludes the sine-zero case.

## 6. A comparison for a critical line

For the two other changes we now have a fixed angular limit and
an order \(l<\gamma\), with \(l=n\) for a linear change and
\(l=3n/2\) for cosine zeros. Choose the angular complement
\(Z\in\ker m\) as in [the critical-value proof](F4_SINGLE_FACE_REVIEW.md),
§5. Its projection identifies \(Z\) with the three displaced
angles \((x,y,z)\). This replaces the old \(u\) by \(u\)
times a unit in those angles, making no change of order.
The hypotheses of (5)–(7) are unchanged except for units.
In particular the first shifted term acquires an angular unit
\(J(x,y,z)\) with \(J(0,0,0)\ne0\). For fixed
\(v_0\in\ker m\) put
\[
   L(u,Z)=u^{a_*}\, v_0\cdot F(u^{-e}t_*\exp Z),\qquad
   G=d_Z L.
\]
Here \(t_*\) is a fixed lift of the angular limit. In the new
complement \(L\) is simply the directional angular derivative
of (7), with its unit changes, since \(v_0\) is in the
complement. We allow a free scalar on \(v_0\).

The preparation in the cited proof up to its equation (6)
does not need an isolated zero. It produces a Puiseux point
\(Z_*(u)\to0\) over the general **fixed** normal with
\[
       L(u,Z_*)\sim B(v_0)u^\gamma,\qquad
       T_*(u):=G(u,Z_*)=O(u^{\gamma+\delta}),\qquad
       [\mathbb C(v_0,B):\mathbb C(v_0)]\ge55.             \tag{14}
\]
More precisely that degree is \(A/\gcd_i a_i\). To recall
the role of the fixed complement, writing
\(\epsilon=b u^\delta(1+o(1))\), differentiation of the
character in the leading normal parameters at fixed \(u\)
shows \(b\) is constant. The leading target \(m\) kills all
displacements in the complement and \(m(e)\ne0\). Write
\(v=v_S+\sigma e\) with \(\sigma=O(u^\delta)\).
Then \(DF(v_S+\sigma\dot Z)=\sigma\dot F\) by differentiating
along the arc, where a dot is \(u\,d/du\).
The new parameter \(v_S+\sigma\dot Z\) agrees with the original
leading normal on reduction and can be used as independent
parameter before evaluating this identity. This yields the
approximation (14), with \(B\) a nonzero constant multiple of
the vertex support function of the leading normal.

Here is the version of the local length comparison that we
need. We give the justification because the stationary equations
of the polar can have a positive-dimensional central fiber.

**Deformation comparison.** Use a sufficiently small closed
angular cylinder around zero. Suppose that for all sufficiently
small positive \(u\), the equations
\[
                       G(u,Z)=\tau T_*(u),\qquad |\tau|\le2
                                                               \tag{15}
\]
have no boundary zeros in the cylinder and have at most \(M\)
solutions counted with lengths there. Then (14) requires
\(M\ge A/\gcd_i a_i\).

Indeed one can take complex values of the free parameters
algebraically independent over a countable algebraically closed
field of constants containing the fixed data. This includes the
choices in (14). The degree of the vertex support is unchanged,
since its lower bound follows from distinct linear factors over
the constants. The series may be taken convergent: start with
the general algebraic fold and its additional inverse, take
algebraic Puiseux branches away from the parameter discriminant,
then invert the radial parameter and make the regular normal
parameter change above. Equivalently the starting curves are
obtained by the algebraic implicit fold equations with general
remaining coordinates prescribed. The new parameter change
also preserves algebraicity in torus letters since a dotted log
coordinate is a logarithmic derivative.

For fixed small \(u\), (15) gives a finite analytic family over
the \(\tau\)-disc, proper in the cylinder. Each solution at one
can be followed continuously to zero, allowing branch points.
Indeed the equations have no isolated vertical components by
the dimension bound for three equations in four variables and
finiteness of each fiber. Use
the real interval and a continuous, piecewise analytic lift,
allowing finite Puiseux changes at branch points. Integration
by parts along this lift gives
\[
   L(1)-L(0)
     =\int_0^1 \tau T_*(u)\cdot dZ
     =T_*(u)\cdot Z(1)-\int_0^1 T_*(u)\cdot Z(\tau)\,d\tau .
\]
Since the cylinder is bounded this is
\(O(\|T_*(u)\|)=o(u^\gamma)\). In the applications below all
solutions in the cylinder tend to the origin. Equations at
\(\tau=0\) have finitely many local algebraic Puiseux branches
over \(u\), since the nonzero fibers are finite there and the
equations in torus letters are algebraic. Along a sequence
tending to zero, a single such branch realizes the endpoint
value with the same leading coefficient \(B(v_0)\) as in
(14). Every coefficient conjugation over the parameter field
takes it to another solution tending to the same center, thus
again counted in the cylinder. The Puiseux branches are counted
on a fixed determination of the fractional powers, including
all choices of roots. Hence the number of distinct conjugate
leading coefficients is at most \(M\), proving the comparison.

## 7. Counting the deformed stationary points

Write \(G=(G_x,G_y,G_z)\) for the three partials. We compute
the number of solutions of (15) by eliminating the transverse
stationary equations, leaving a holomorphic function of \(z\).
For this calculation let
\[
                    N=(s+2)^2,\qquad Q=\partial_w f_* .
\]
The degree-\((s+3)\) homogeneous form \(Q\) has gradient with
no zero off the \(z\)-axis by the test in §5. Moreover
\(Q(x,y,0)\) is a squarefree binary form for general \(w\).
For \(s=0\) it is \(P_3\), for \(s=1\) it is \(w_z P\),
and for \(s=2\) it is proportional to the general binary
polar of the squarefree sextic \(P\cdot(x^2+y^2)\).
A general polar is squarefree because the two partials are
base-free on the projective line and the associated rational
function is separable.

It follows from the length rule that at \(u=z=0\), the two
transverse equations have an isolated zero of length \(N\).
Local analytic preparation thus makes the first two equations
of (15) finite free of rank \(N\) over the disc in \(z\)
with the other small parameters \(u,T_x,T_y\).
Here \(T_i=\tau(T_*)_i\). Finiteness follows from the isolated
special fiber, and freeness from the regular sequence of the
parameters in the regular total ring after eliminating \(T_x,T_y\).
One can use a fixed sufficiently small transverse ball and
then shrink the parameter discs so there are no transverse
boundary solutions. Let \(\mathcal N\) be the determinant
of multiplication by \(G_z-T_z\) in this algebra. At any
point of the parameter base it is the product of \(G_z-T_z\)
over the \(N\) solutions with their lengths.

Take \(|z|=\rho\) small and fixed. At \(u=0,T=0\), exactly
four of the transverse roots with length are at \(x=y=0\),
using \(R_0(z)\ne0\) and the binary \(P_3\). The others
contribute winding number
\[
                          (N-4)(s+2)                         \tag{16}
\]
to \(\mathcal N\) in the small deformation. Here and below
winding means change of argument divided by \(2\pi\) around
the positively oriented \(z\)-circle. To prove (16), rescale
\(x=zX,\ y=zY\) at \(u=T=0\) and let \(z\to0\). The limiting
transverse equations are \(Q_x(X,Y,1)=Q_y(X,Y,1)=0\),
up to a common unit. There are \(N\) solutions with length by
Bézout, with no solution at transverse infinity by the binary
test. Four are at the origin by \(P_3\), leaving \(N-4\)
nonzero pairs. They are isolated since no pair at infinity
is possible. At all of these \(Q_z(X,Y,1)\ne0\).
By preparation at each of the finitely many pairs, counting
multiplicities, the remaining product is therefore \(z^{(N-4)(s+2)}\)
times a unit with nonzero limit. The counts already exhaust
\(N\). Small deformation at fixed \(\rho\) preserves this
winding by continuity.

For the four roots at the axis we calculate the leading residual
derivative uniformly for \(|z|=\rho\), allowing all \(|\tau|\le2\).
The coefficients below may include analytic units in \(z\),
nonvanishing even at zero, from (7) and the complement change.

**Linear change.** At the four continuing roots,
\(x,y=O(u^{n/2})\). Otherwise after division by the square of
the transverse scale the equations would give a common zero
of the binary gradient of \(P_3\) away from the origin.
Consequently
\[
       G_z-T_z=u^n\ell(w)\,\frac{d}{dz}\big(J_1(z)T(z)\big)
                              +o(u^n)
\]
where \(J_1\) is a unit. Indeed the unperturbed polar vanishes
to transverse order at least three, and \(T_z=o(u^n)\) by
(14). For \(t=\operatorname{ord}_0 T\ge1\), the displayed
coefficient has order \(t-1\). Thus the winding contribution
is \(4(t-1)\).

**Cosine zeros.** The same transverse bound holds, using
divisibility by \(x^2-y^2\). After the scaling of (11) the
transverse polar, divided by \(u^{3n/2}\), has limiting form
\[
          J_2(z)R_0(z)P_3(X,Y)
                +J_3(z)V(z)(w_xX-w_yY).
\]
Both \(J_2,J_3\) are units and the four transverse stationary
points are simple on the chosen circle. Equation (14) and
(10) ensure the perturbations \(T_i\) do not enter the
limiting transverse equations or the leading residual
derivative. The four critical values are, up to the four
nonzero constants from (11),
\[
               J_4(z)V(z)^{3/2}R_0(z)^{-1/2} .
\]
Here \(J_4\) is a unit, admitting local choices of the square
roots on the circle. The leading \(G_z-T_z\), after division
by \(u^{3n/2}\), is the derivative of the indicated critical
value, since the transverse gradient vanishes at the limiting
point. Write \(t=\operatorname{ord}_0 V\). Then \(3t-s\ne0\),
as \(0\le s\le2\) and \(s=t=0\) was excluded in §5.
Each derivative therefore has order \((3t-s)/2-1\).
The product is single-valued and gives winding
\(6t-2s-4\), which can be negative when \(R_0\) vanishes.

In either case the leading formulas are nonzero around the
chosen small circle, and remain so for all small \(u\ne0\).
Thus there are no boundary zeros, and the argument principle
on \(\mathcal N\) gives the counts
\[
 \boxed{\quad M=(N-4)(s+2)+
       \begin{cases}
         4(t-1)&\text{linear change},\\
         6t-2s-4&\text{cosine zeros}.
       \end{cases} \quad}                                   \tag{17}
\]
The local length at a residual zero equals the vanishing order
of the determinant there, summed over the transverse points,
by the elementary divisor theorem over the disc local ring.
This justifies the length count even for collisions. All
solutions tend to the origin as \(u\to0\): the circle
argument holds on every sufficiently small fixed circle with
the same count, and the central transverse fiber at \(z=0\)
is supported at the origin.

## 8. The numerical comparison without a label cutoff

For the linear case one has \(t\le3\). In fact if \(T\)
vanishes to order at least four then the triples
\(S_+(c)\) and \(S_+'(c)\), and their entrywise products
with \(p^2\), all lie in \(\langle\mathbf1,p\rangle\).
An affine function \(a+bX\) on the three distinct \(p_i\)
has this property under multiplication by \(X^2\) only if
\(a+b\sum p_i=0\), by reduction modulo \(\prod(X-p_i)\).
Write \(P_0=\sum p_i\). The two triples are therefore multiples
of \(p-P_0\mathbf1\), with multipliers \(b,d_0\) say. By the
sine-square identity,
\[
       b^2+d_0^2/p_i^2=(P_0-p_i)^{-2}.
\]
The right side is strictly convex as a function of
\(v=1/p_i^2>P_0^{-2}\), since its derivative is
\(-(P_0\sqrt v-1)^{-3}\). It cannot agree at three such
points with an affine function. This proves the bound.

For cosine zeros \(t\le5\) by independence of the six
exponentials with frequencies \(\pm p_i\) and their Vandermonde
of derivatives. In fact \(t\le2\) when \(s>0\).
Otherwise \(S_+(c)\) and its second derivative are in
\(\langle\mathbf1,p^2\rangle\), so \(S_+(c)\) is constant.
The first derivative is affine in \(p_i^2\). Its square is
a fixed multiple of \(p_i^2\), forcing that multiple to vanish
by comparison of polynomials. Thus the signed sines are all
the same \(1\) or \(-1\), and all cosines vanish. Subtracting
\(nc\) in the sine arguments gives a constant \(S_a(c)\),
which is nonzero by hypothesis. But
\([K,K^3,\mathbf1]\ne0\) for three distinct positive \(k_i\)
by strict convexity of the cube. This contradicts \(s>0\).

For \(s=0,1,2\), (17) now gives the respective upper bounds
\(8,23,56\) in the linear case and \(26,21,52\) for cosine
zeros. The vertex degree in (14) is
\[
       (11d_1+21d_2+15d_3+8d_4)/\gcd_i d_i .
\]
It exceeds 56 unless all labels are equal. Then the retained
frequencies are \(r(5,3,1)\) or \(r(3,2,1)\), respectively
for B3 and C3. At the zero argument \(a\) the signs in (5)
can be absorbed by translating \(c\) by \(a\). Up to nonzero
constants the two determinants in (5) then become
\[
    \sin^5 h,\qquad \sin h(1-\cos h)^2,\qquad h=r(c+a),
\]
respectively, by the multiple-angle identities. Vanishing
would force the remaining row zero, contrary to hypothesis.
Thus \(s=0\) in this case. The deformation comparison excludes
both changes in all strictly dominant weights, completing the
partial-zero theorem.

## 9. Extension to wall weights when the radial target is nonzero

Let the ordinary Dynkin support \(S\) have at least two entries.
Consider this same angular chart of a connected signed facet,
still off the angular denominator and still with exactly one or
two zero rows. Assume **\(m(e)\ne0\)** for the Weyl-transformed
leading target. The estimates above then exclude a competitor
on every such support.

Indeed the [height theorem](F4_HEIGHT_REDUCTION.md) still
gives a general normal and strictly larger height, and the
projection of the normal onto the angular space is general
by the pairing assumption. In the local arguments use
\(A=\sum_{i\in S}a_i\). The
[primitive-slice result](F4_SUPPORT_DEGREE.md) and
[Gauss degree](F4_GAUSS_COUNT.md) give the replacement
\(b_0 A/g\) for the degree in (14), where \(b_0\) is the
projective Gauss degree there and \(g=\gcd d_i\).
Everything before the final numerical comparison uses that
degree only as a lower bound on the length. In particular the
normal-parameter adjustment in (14) still applies to a general
normal, since the degree proof identifies the support on the
same leading fold. We use the fixed center only after proving
that the candidates belong to a finite list, except in the
persistent-factor case, which needs no fixed center.

The least degree on the eleven supports is 14. This exceeds
the bound 8 with one zero row. For two zero rows make signed
permutations so the two zero arguments lie in \((0,\pi/2]\)
for B3 or \((0,\pi)\) for C3. They are distinct since the
denominator is a unit. The B3 choice uses half vector angles,
and the C3 choice uses full ones. These choices preserve zero
rows, since translating a B3 half angle by \(\pi\) multiplies
the three entries by a common sign. If \(G=\gcd_i k_i\) then
the arguments are integer multiples of \(\pi/G\).
Consequently
\[
   \begin{array}{ll}
    B3:\quad G=\gcd(2n_1,2n_2,n_3)\ge4,\\
    C3:\quad G=\gcd(n_2,n_3,n_4)\ge3 .
   \end{array}
\]
Every retained label must be positive. Thus among proper supports
only \(123\) for B3 and \(234\) for C3 remain. Both have
\(b_0=1\), and with \(e_i=d_i/g\) the lower bounds are respectively
\[
     9e_1+17e_2+12e_3,\qquad 18e_2+13e_3+7e_4 .
\]
Both are at least 38, excluding independent derivatives by §3.

In the proportional case \(n=1\) since the omitted label vanishes.
Neither simultaneous sine nor simultaneous cosine zeros can
occur at two distinct arguments in the given intervals.
Thus only the linear change of (17) is needed. If the degree
exceeds 56 the result follows immediately. Otherwise its
displayed expression implies all retained \(e_i\) lie in
\(\{1,2,3\}\). Also \(G\) is coprime to \(g\) since it
divides \(n_3=g e_3+1\).

* In C3 the integer \(G\) divides each retained difference
  \(e_i-e_j\), so all three labels are equal.
* In B3 it divides each \(2(e_i-e_j)\), giving equality unless
  \(G=4\). At \(G=4\) the two arguments must be \(\pi/4,\pi/2\).
  Proportional derivative signs require all \(k_i/4\) to have
  the same parity, necessarily odd. Hence their consecutive
  differences show \(4\mid n_1,n_2\), and already \(4\mid n_3\).
  Now \(4\) divides every \(e_i-e_j\), again forcing equality.

Equal retained labels already imply \(s=0\) by the last check
of §8. The upper bound 8 for the linear change at \(s=0\)
finishes the proof.

This result concerns the partial-zero charts only. Its
length argument alone does not extend to \(m(e)=0\). In that range
the projection of the available normals can lose a dimension
and the fixed radial coefficient in (14) is unavailable by the
argument used here. The local cubic test still applies when its
hypotheses can be verified separately.

## Audit of §§1–9

Run `python tools/audit_f4_partial_bases.py` with SymPy.
The [independent checks](tools/audit_f4_partial_bases.py) generate
the 1152 Weyl elements from the Euclidean frame and test all
single and paired frequency congruences as row-lattice conditions.
The script also verifies the degree coefficients, identities of
the leading forms, the convexity calculation and the equal-label
trigonometric test. The projective and analytic arguments above
are mathematical steps.

As a check on (17), take \(w=(1,2,3)\) and the homogeneous
polars \(\partial_w f_*\) of (6), allowing a constant multiple.
Perturb by \(z^t\) or by \(z^t(x-2y)\), respectively. The
script computes the **affine** length of the critical equations
of these models independently by Gröbner bases over
\(\mathbb F_{1009}\). For \(s=2\) it finds \(48,52,56\)
in the first series at \(t=1,2,3\), and \(40,46,52\)
in the second at \(t=0,1,2\), precisely the two formulas.
These finite-field checks test the count only. The proof uses
the full analytic deformation with its units in characteristic
zero and places no upper bound on the representation labels.

## 10. Orthogonal targets and two arithmetic tests

Now suppose \(m(e)=0\). Write \(a_*\) for the height on the
radial vector \(e\), \(A\) for the height on the active
indicator, and \(\delta=1/p_0<a_*/A\) as in §5.
Use \(W=e^\perp\cap\ker m\), so the leading angular normal
is general in the plane \(W\). We invoke the
[orthogonal support theorem](F4_ORTHOGONAL_SUPPORT.md),
including its shrinking-neighborhood comparison. The estimates
needed here are as follows, with \(d_i\) ordinary positive
labels on the indicated support.

| Facet | Support | \(a_*\) | Lower bound on \(A/a_*\) | Lower bound on \(D_e\) |
|---|---|---|---:|---:|
| B3 | 13 | \(2d_1+3d_3\) | \(8/3\) | \(a_3-1\ge9\) |
| B3 | 23 | \(4d_2+3d_3\) | \(10/3\) | \(2a_*-1\) |
| B3 | 123 | \(2d_1+4d_2+3d_3\) | \(4\) | \(2a_*-1\) |
| C3 | 234 | \(3d_2+2d_3+d_4\) | \(6\) | \(2a_*-1\) |

This list is exhaustive. On B3 a single zero row in the
interval of §9 forces \(\gcd_i k_i\ge2\), hence \(d_3>0\).
Orthogonality to the short root of the facet normal requires
a missing short node, necessarily 4. On C3 a single zero
requires \(d_2,d_3,d_4>0\), hence node 1 is missing by
orthogonality. The omitted shifted label is therefore one
in every case. Moreover **all three angular coordinates of
\(m\) are nonzero**. Otherwise a second independent root
of the same length as the facet normal would also be
perpendicular to \(m\), using the angular axes of B3 or
the long axial roots of C3. The perpendicular roots at the
dominant representative form the inactive subsystem, which
in each listed case has just one such root up to sign.
In particular \(w_x,w_y\) can be chosen freely.

We give two elementary arithmetic observations to handle the
smallest possible angular orders.

### A signed version of the three-frequency lemma

For distinct positive integral \(p_i\), the equations
\[
         z^{p_i}=\varepsilon_i\frac{R+p_i}{R-p_i},
           \quad\varepsilon_i=\pm1,\quad z\ne0,\quad
             0\ne R\in\mathbb C,\quad R\ne\pm p_i                \tag{18}
\]
have no solution. We detail the changes to the
[three-frequency proof](THREE_SINE_RIGIDITY.md).
Divide the exponents and \(R\) by the common gcd, replacing
\(z\) by its corresponding power. Denote the resulting exponents
by \(m_1<n_1<l_1\). The fields of \(z,z^{p_i},R\) agree and
the archimedean argument of that proof is unchanged by the
signs, so every conjugate has absolute value one. For integral
\(z\) it follows that \(z\) is a root of unity, of order \(D_0\).
The orders of \(\varepsilon_i z^{p_i}\) divide \(D_0\) for
even \(D_0\) and \(2D_0\) for odd \(D_0\). In both cases
their cyclotomic degrees equal the degree of that common
multiple. Thus at most two orders occur, and equal orders
contradict the different factors \(p_i\) by the common maximum
over conjugates as in the cited proof.

For nonintegral \(z\), take a valuation at a prime \(p\)
with \(v_p(z)=-c<0\). As before all three exponents are
\(p\)-units and
\(v_p(p_j-p_i)=v_p(2)+p_i c\) for \(p_i<p_j\).
Write \(m_1=g M,\ n_1=g B\) with \(\gcd(M,B)=1\).
Then \(gc\ge1\) is integral. Eliminating \(R\) at these two
exponents gives a polynomial for \(z^g\) of degree at most
\(M+B\), with leading coefficient a sign times \(B-M\).
It is nonzero and \(\mathbb Q(z^g)=\mathbb Q(z)\).
At \(p=2\) we have \(B-M\ge4\), so the degree is at most
\(2B-4\), the same bound as in the cited height proof. At
odd \(p\), \(B-M\ge3,\ B\ge4\), the degree is at most
\(2B-3\), and \(t=l_1-m_1>3^B\ge2^{B+2}\).
The two-entry height estimate there is unchanged because
inserting signs does not affect the bound \(2l_1\) on
absolute row sums of the integral matrix. It gives
\[
              t\le(2B-3)\log_2(2Bt)
\]
in the odd case, impossible since
\((2B-3)(B+3+\log_2 B)<2^{B+2}\) for \(B\ge4\)
by induction, and \(t/\log_2(2Bt)\) increases above that
threshold. This proves (18).

### A projected base point on support 13

If the two smallest distinct positive integral frequencies
\(m_1<n_1<l_1\) are consecutive, the three values
\(\sin(k t)/k\) cannot be equal and nonzero at a complex \(t\).
Write \(z=\exp(\mathrm i t)\), so \(z^k-z^{-k}=kR\)
with common \(R\ne0\). These polynomial relations show
\(z\) algebraic. At a nonunit finite place of \(z\), the
valuations of the three integers \(k\) would decrease strictly
with \(k\), forcing the first two consecutive integers to
have a common prime factor. Thus \(z\) is an algebraic unit.

Every complex conjugate has absolute value one. Otherwise
write \(u=\log|z|\ne0\) at that embedding, and
\(R/2=b+\mathrm i c\) with \(b,c\) real. Taking real and
imaginary parts and squaring gives
\[
       b^2+c^2\tanh^2(ku)=(\sinh(ku)/k)^2 .
\]
The right side is strictly convex as a function of
\(x=\tanh^2(ku)\in(0,1)\). Indeed
\((\sinh v/v)^2\) has positive power coefficients in \(v^2\),
and \(v^2=(\operatorname{arctanh}\sqrt x)^2\) has positive
power coefficients in \(x\). Three distinct intersections
are impossible. Thus \(z\) is a root of unity by the bounded
conjugate argument. But \(0\le v_p(1-\zeta)\le1/(p-1)\)
for every root of unity \(\zeta\ne1\). A larger valuation
would increase by exactly one under each \(p\)-th power by
binomial expansion and stay fixed under prime-to-\(p\) powers,
contradicting torsion. Applied to the ratios of \(z^k-z^{-k}\),
this forces the three rational frequency ratios to have zero
valuation at odd primes and absolute valuation at most one
at 2. Three distinct positive integers cannot satisfy this.

For support 13 a zero row forces \(n_3\) even. Dividing the
B3 frequencies by two gives consecutive smallest entries
\(n_3/2,\ n_3/2+1\), so the observation rules out the
projected base \(R(t)=\beta A\ne0\) of §1 after the common
angle rescaling.

## 11. Orthogonal targets at isolated angular polar points

We use the following weighted variant of §2 of the
[orthogonal support theorem](F4_ORTHOGONAL_SUPPORT.md).
Assign positive integral weights \(\omega_j\) to \(x,y,z\).
Let the first angular polynomial have weight \(h\) and let
\(Q\) be its derivative in the maximal-weight components
of a general \(w\in W\). Write \(D=h-\max\omega_j\).
Suppose \(Q\) has an isolated gradient zero at zero, all
\(D-\omega_j>0\), and
\[
                p_0>(D-\min\omega_j)/\min\omega_j .
\]
Then a competitor requires
\[
                     D_e\le\frac{\prod_j(D-\omega_j)}
                                       {\prod_j\omega_j}.       \tag{19}
\]
Indeed put \(r=\min_j(\operatorname{ord}_u Z_j/\omega_j)\)
for the displacements. If \(r<1/(D-\min\omega_j)\), the
\(j\)-th angular Hessian row paired with the moving conormal
at order \((D-\omega_j)r<1\) would require the
\(j\)-th partial of \(Q\) to vanish on the leading tuple.
More explicitly, scale each row separately by
\(u^{-(D-\omega_j)r}\). Each omitted term of order at least
one vanishes after scaling, as do the higher weighted terms
and the radial mixed entries. The resulting equations are
precisely \(\nabla Q=0\) at a nonzero tuple, impossible.
Thus all angular orders exceed \(\delta\), and the full
normalized angular gradient has order at least one, since
\(D r>1\). The same lower bounds apply to roots under
interpolation of a gradient error of order at least one.
This is exactly the estimate needed for the coefficient
comparison there, with the length in (19) by §1.

One further detail is needed for polar smoothness when only
a plane of normals is available. For each of the two nodal
quartics of §2 and each polynomial of (6), a general
\(\partial_w Q_0\) with \(w\in W\) is smooth projectively
away from the projective triple or higher points of \(Q_0\).
To see this, put \(l=m\cdot(x,y,z)\). Wherever the two polar
generators vanish, \(\nabla Q_0\) is proportional to \(m\).
Their common locus has no curve. First, \(l\) does not divide
\(Q_0\) since all its coefficients are nonzero. For (3)
in particular one can substitute \(x=\alpha y+\beta z\)
into the cubic bracket. The pure coefficients would give
\(\alpha^2=\beta^2=1\), and vanishing of both mixed
coefficients is then impossible. A base curve on \(l=0\)
would require that factor by Euler. Else on such a curve
\(Q_0/l^{\deg Q_0}\) is constant by the gradient equation and
Euler. Subtracting the corresponding constant times
\(l^{\deg Q_0}\) leaves a polynomial with that curve as a
repeated component. At an intersection with \(l=0\) the
original gradient would vanish and the Hessian would have
rank at most one. But any singular point there is an ordinary
node, since the only possible higher point in (6) is
\([0:0:1]\), off \(l=0\). This is impossible. At the remaining
finite base points failure of a general polar to be smooth
requires the Hessian to kill \(W\), hence to be a multiple
of \(m m^t\). Harmonicity and the real nonzero \(m\) force
that multiple zero. By homogeneity this means a point of
multiplicity at least three. Bertini away from the base
locus proves the assertion.

We now apply the weighted comparison.

* The ordinary cubic and quartic cases of §2 have the same
  lengths as before. For the cubics \(x(a x^2+Q_2(y,z))\)
  with \(Q_2\) nondegenerate, the Hessian determinant vanishes
  on \(w_x=0\) or \(3a w_x^2=Q_2(w_y,w_z)\). The latter
  quadratic has rank three for \(a\ne0\). When \(a=0\)
  its factors involve only \(w_y,w_z\). Neither possibility
  contains \(W\). For \(xyz\) or a binary cubic in \(x,y\)
  the needed projections are also general by §10. For the
  quartics use the preceding paragraph. The bound 8 is less
  than every \(D_e\) in the table.
* For the contacts \(2,3\) in (2) use weights \(3,3,2\).
  The first form is \(x(a x^2+b_0 y^2+c z^3)\) with
  \(a b_0 c\ne0\). Its maximal-weight polar
  is a nondegenerate binary quadratic plus a nonzero pure
  cube. Formula (19) gives 2 and requires only \(p_0>2\).
* In (4) the contact \(m=3\) cannot occur. Indeed at
  \(R=R(c)\) all its entries are distinct, since it is a
  nonconstant affine function of the distinct entries of
  \(B'\). Write \(R'(c)=s\mathbf1+tR,\ DR=u_1\mathbf1+vR\).
  The three sine-square identities give
  \(s^2=1,\ u_1=-2st,\ v=-t^2\). Thus \(t\ne0\) and
  \[
          R_j=-2st/(k_j^2+t^2),\qquad
          \exp(\mathrm i k_j c)=s(k_j-\mathrm i t)/(k_j+\mathrm i t).
  \]
  This contradicts (18) with \(R\) there equal to
  \(-\mathrm i t\) and common sign \(-s\). At contact two
  take weights \(2,2,1\). Formula (19) gives 3 as in (4)
  and needs \(p_0>3\). The only support where this bound
  needs attention is 13, already excluded from this projected
  base case in §10.
* With two independent derivative rows at zeros use §3.
  Only \(123,234\) can have two such rows by §9. The weights
  \(3,3,2\) there give \(D=9\) and (19) gives 14 as soon
  as \(p_0>7/2\). This holds on both supports. On B3 we
  have \(n_3\ge4\), so \(a_*\ge15\). On C3 all retained
  \(n_j\ge3\), so \(a_*\ge12\). In both cases \(2a_*-1>14\).

Thus only two zero rows with proportional derivative rows
remain, on support \(123\) or \(234\).

## 12. Orthogonal targets along the critical line

Use (5)–(7). Only the linear change can occur by §9, now with
\(n=1\). The orders \(q,r\) refer again to the transverse
pair \(x,y\) and remaining coordinate \(z\), respectively.
Here \(\delta<1/4\). We first prove
\[
                   q,r>\delta,\qquad
       d=a_*-A\delta\ge 1+1/(s+2).                            \tag{20}
\]
The angular target has order \(d\) and leading direction \(m\),
with all three coefficients nonzero. Its pairing with \(v\),
including the radial component, has order \(d+\delta\).
The normalized character itself need no longer have order \(d\).

Estimate (9) still holds. In its proof \(w_x,w_y\) range freely
and the polar of (6) has no projective singularity away from
the axis by §11. Thus \(q\ge1/(s+2)>\delta\). The \(z\)
derivative of the unperturbed face has order at least
\(4q+(s-1)_+\min(q,r)\ge1+q\), using (9). The first changed
term has \(z\)-derivative of order at least \(1+q\) by the
linear form in §4. Later terms have order at least two.
This proves the lower bound on \(d\) in (20) using \(m_z\ne0\).
The polar must therefore have zero order-one coefficient,
so \(T(0)=0\) by the argument of §5. The center is fixed.

We need a sharpening when \(s>0\): then \(t=\operatorname{ord}_0
T\le2\). To prove it, a triple zero would give
\[
 S_+(c)_i=B(p_i-P_0),\qquad
       p_i\cos(k_i a)\cos(p_i c)=C p_i+D_0,
           \qquad P_0=\sum p_i,
\]
as in §8 using \(T=T'=T''=0\). If \(B=0\) then the signed
cosines \(C+D_0/p_i\) have square one at the three arguments
and hence are constant. The original signed sines \(S_a(c)\)
are then constant as well, contradicting \(s>0\).
For nonzero \(B\), the three \(p_i\) are roots of
\[
               B^2 X^2(X-P_0)^2+(CX+D_0)^2-X^2 .
\]
The sum of roots gives fourth root \(P_0\), so
\(C+D_0/P_0=\sigma=\pm1\). The signed cosines are thus
\(\sigma-\alpha S_+(c)_i/p_i\) with
\(\alpha=D_0/(P_0 B)\ne0\), since a constant cosine of square
one would give zero sines. From the sine-square identity
\[
          \exp(\mathrm i p_i c)
                  =\cos(k_i a)\,\sigma\,
                       \frac{p_i+\mathrm i\alpha}{p_i-\mathrm i\alpha}.
\]
This contradicts (18). Finally, when \(s>0,t=2\), the quadratic
coefficient \(V(0)\) of §4 is nonzero. Otherwise the signed
shifted sines belong to both
\(\langle\mathbf1,p\rangle\) and \(\langle\mathbf1,p^2\rangle\),
so are constant. The signed cosines \(C+D_0/p_i\) then have
constant square and are constant too. This again contradicts
\(s>0\). Expanding the two rows in the linear-change case to
order two, the pure quadratic part is indeed a nonzero scalar
times \(V(z)(x^2-y^2)\): both sines of \(a,b\) are nonzero
and the mixed coefficient uses two proportional rows.

### Excluding a slowly approaching third angle

Suppose \(0<r\le\delta\), so \(r<q\). In the \(z\)-row of
the Hessian applied to the moving normal the first changed
term gives a nonzero leading contribution of order
\(1+(t-1)r\) from \(\ell(w) T'(z)\). Derivatives of its
quadratic and higher transverse terms contribute at order at
least \(1+q\). The \(zz\) derivative of its linear term and
the mixed radial entry are strictly later because \(q>r\).
The old contribution has order at least
\(3q+(s-1)_+r\). When \(s=0\) we have \(q\ge1/2\) and
\(t\le3\), so the new contribution would stand alone.
For \(s>0,t=1\), (9) gives the same contradiction.

The only possibility is \(s>0,t=2\). The unchanged transverse
Hessian has order at least \(2q+sr\ge1\).
The first change has a nonzero transverse quadratic coefficient
at order one. Its transverse Hessian is invertible.
The mixed contributions from \(z\) are later in these two rows.
Hence \(2q+sr=1\). At this order the two transverse Hessians
must add to zero as matrices. Indeed each is diagonal in the
same split coordinates \(x\pm\mathrm i y\) by the identities
of (11), and the projected normal has two nonzero components
there. Denote the two scaled transverse forms at the leading
tuple \(X,Y,Z\) by
\[
          H_4=\alpha Z^s P(X,Y),\qquad
          H_2=\beta (X^2-Y^2),\qquad \alpha\beta\ne0 .
\]
Here \(Z\ne0\), and the subscript denotes transverse degree.
Vanishing of the mixed \(XY\) derivative gives \(X^2=Y^2\),
so \(X=\pm Y\ne0\). Thus \(B_4=\nabla_{X,Y}H_4\ne0\)
and \(w\cdot B_4\ne0\) by generality. Also
\(\nabla_{X,Y}H_2=-3B_4\) by the Hessian relation and Euler.

The old contribution to the \(z\)-row of the polar now has
exact order \(1+q-r\) with coefficient \(s\,w\cdot B_4/Z\).
The changed linear term has order \(1+r\), as above. Thus
\(q=2r\) is necessary. At that scale the leading transverse
terms of the **character gradient** have order \(1+q\),
whereas its \(z\) component has strictly larger order since
\(q>r\). Terms of radial order at least two are later as well.
The leading transverse terms must cancel, since \(m_z\ne0\).
In particular for the scaled linear term
\(H_1=\gamma_1\ell(X,Y)Z^2\) we have
\(\nabla_{X,Y}H_1=2B_4\). But the \(z\)-row of the polar
now has leading coefficient
\[
                      (s+4)\,w\cdot B_4/Z\ne0 .
\]
This is impossible. All these leading comparisons are unchanged
by multiplication by the unit in (7) because the unit's first
and second derivatives are bounded and a derivative landing
on a unit loses a positive order gain. This proves (20).

## 13. A shrinking cylinder for the orthogonal comparison

After (20) we can use §4 of the
[orthogonal support theorem](F4_ORTHOGONAL_SUPPORT.md).
Its angular polar now has the form
\[
      L=(w+u^\delta\tau\nu)\cdot\partial_Z\phi ,
\]
with fixed parameters \(w,\tau\), where \(\nu\) is angular
and \(m(\nu)=1\). We must interpolate a gradient error of
order only \(d\), using
\(d_Z L=\xi T_*(u),\ 0\le\xi\le1,\ T_*=O(u^d)\).
In a fixed small cylinder the proof of §7 for the linear
change is unchanged: the extra directional term tends to zero,
the unperturbed polar still vanishes to transverse order three,
and the error is \(o(u)\). The binary tests on \(z=0\) use
only general \(w_x,w_y\) and nonzero \(w_z\). The homogeneous
projective test uses §11. Thus the total count is at most
\[
                 M=((s+2)^2-4)(s+2)+4(t-1).                \tag{21}
\]

To control the effect of a larger gradient error on the critical
value, choose a rational \(\kappa\) with
\[
      \delta<\kappa<\min\{r,1/(2+s),1/4\},\qquad
                        \kappa\ne 1/(4+s).
\]
Use all angular radii \(u^\kappa\) for small positive \(u\).
The competitor lies inside. We claim there are no solutions
on this shrinking boundary, even with any fixed positive
radius multipliers.

For a transverse displacement comparable to \(u^\kappa\)
and \(z=O(u^\kappa)\), the gradient of the homogeneous polar of
(6) has nonzero leading vector at order \((2+s)\kappa<1\)
by §11. All radial changes, and the interpolated error of order
\(d>1\), are later. Otherwise take \(|z|\) comparable to
\(u^\kappa\) and both transverse displacements \(o(u^\kappa)\).
The transverse estimate of (9) gives
\[
             x,y=O(u^{q_0}),\qquad q_0=(1-s\kappa)/2>\kappa.
\]
Indeed if this bound failed, division by the larger transverse
scale squared times \(z^s\) gives a nonzero pair killing the
binary polar gradient, impossible. For \(s=0\) or \(t=1\)
the \(z\)-row comparison in §12 still gives a sole leading
term at order \(1+(t-1)\kappa\), strictly less than \(d\)
by (20).

If \(s>0,t=2\), the nonzero quadratic change forces the
actual transverse scale to be comparable to \(u^{q_0}\).
On this scale the two transverse Hessians again add to zero,
so the two possible contributions to the \(z\)-row have
nonzero coefficients and orders \(1+q_0-\kappa,\ 1+\kappa\).
These are unequal by the choice of \(\kappa\), with minimum
less than \(d\). This contradiction proves the claim. These
scale arguments are uniform for the interpolation: on any
putative sequence of boundary solutions one can pass to
convergent leading tuples after each stated rescaling, since
\(\xi\) is bounded and the error is \(O(u^d)\). In particular
all Puiseux solutions in the shrinking cylinder have orders
strictly above \(\kappa\). Thus (21) and the shrinking
comparison give \(D_e\le M\).

By §12, (21) bounds \(M\) for \(s=0,1,2\) by \(8,19,52\),
respectively. We show \(2a_*-1>M\). For B3 the frequency
gcd \(G\) is at least four. If \(G=4\), the parallel-derivative
test of §9 implies \(4\mid n_1,n_2,n_3\), so \(a_*\ge27\).
At \(G=5\) all three are multiples of five. At \(G\ge6\),
\(n_1,n_2\ge3,\ n_3\ge6\), again \(a_*\ge27\).

For C3 the three retained \(n_j\) are multiples of \(G\ge3\)
and \(a_*=3n_2+2n_3+n_4-6\). This already gives
\(2a_*-1>19\). It remains to consider \(s=2\) with
\(a_*\le26\). If \(G=3\), the two zero arguments are
\(\pi/3,2\pi/3\), so all three \(k_i/G\) are odd by the
parallel sign test. Hence \(n_3,n_4\) are both multiples of
six. For \(G\ge4\) no extra restrictions are needed.
The inequality \(3n_2+2n_3+n_4\le32\) now gives the following
complete list. Set \(h=G(c+a)\), \(v=\cos h\) and remove a
nonzero constant and \(\sin h\) from \(R_0(0)\) in (5).

| \(K/G\) | Remaining polynomial in \(v\) |
|---|---|
| \(5,3,1\) | \((v-1)^2(v+1)^2\) |
| \(3,2,1\) | \((v-1)^2\) |
| \(4,2,1\) | \((v-1)^2(v+2)\) |
| \(5,2,1\) | \((v-1)^2(4v^2+8v+9)\) |
| \(4,3,1\) | \((v-1)^2(4v+3)\) |

These identities are immediate by the sine recurrence. A
multiple zero can occur only at \(\sin h=0\), which would
make the remaining row zero. Thus \(s=2\) is impossible at
these heights. This completes the proof of partial-zero
exclusion also for the orthogonal targets.

**Scope.** We have treated exactly one or two vanishing sine
rows at a connected signed facet with nonvanishing angular
Weyl denominator, for all eleven supports with at least two
positive labels. The orthogonal part depends on the separate
support-degree theorem cited in §10. No conclusion about
the other angular strata follows from this result alone.

## Audit of §§10–13

Run `python tools/audit_f4_partial_bases_orthogonal.py`
with SymPy. The [arithmetic and polynomial checks](tools/audit_f4_partial_bases_orthogonal.py)
verify the signed pair elimination, the numerical height
inequalities, the active-height ratios and all weighted
lengths. They enumerate the only bounded cases in §13
directly from the inequalities on the three retained shifted
labels, checking the actual angular intervals and pair signs.
The two-scale calculation is checked separately by solving
the transverse Hessian cancellation on the two candidate
lines and substituting into the leading gradient equations.
These computations do not certify the analytic comparison
by themselves.

## Cross-checks on the adjacent angular charts

These are independent checks of arguments in the other notes,
not further hypotheses on the partial-zero theorem.

* In [the first-shift argument](F4_CLASSIFICATION_AUDIT.md),
  §18, at the proposed order one the identities
  \(f_0=\delta c z,\ df_0=c\,dz\) give
  \(d\log c=(1-\delta)d\log f_0\) on the nonzero branch.
  Since \((A-1)(1-\delta)=A-a\), this gives exactly the
  exponent \(A-a\) in that test. Restriction to the simple
  reflection branch is legitimate after eliminating the
  radial coefficient. The controlled fold there has a
  rank-one Hessian on the two remaining normal coordinates,
  precluding a linear support.
* In §19 of the same note the transverse length at a single
  removed line is \((j+1)^2\), with one simple axial
  contribution. The bounds \(7,25\) follow by adding at most
  one to \(((j+1)^2-1)(j+1)\). The separate enumeration in
  the [orthogonal checker](tools/audit_f4_partial_bases_orthogonal.py)
  finds 5 and 31 low-height triples for B3 and C3. Respectively
  4 and 8 survive the frequency gcd test. Factoring the
  determinant \([K,K^3,S]\) after dividing by that gcd
  gives no repeated roots off the two endpoints.
* For [the orthogonal polar tests](F4_POLAR_REVIEW.md), §§24–25,
  at a nonzero product of real lines the imaginary-part
  calculation forces every evaluated line real after
  normalizing the logarithmic gradient to \(m\). Hence the
  complex kernel of the log Hessian is the complexification
  of the common real kernel. Before the stationary tie the
  comparison of old and changed transverse gradient orders
  \((M-3)q+2r\) and \(1+(l-1)q\) gives
  \((M-l-2)q+2r>1\). This is \(q+2r>1\) for a cubic
  change and \(2r>1\) for a quartic change, giving the
  required \(r>\delta\). At the late tie the checker
  recovers the Jacobian determinant \(\pm3P_6\) and, when
  \(c_1=c_2=a\), the complementary Hessian minor
  \((a^2-c_3^2)V^2\) for \(V=X-Y\). It also verifies the
  two polynomial identities used at the earlier quartic tie
  in §15.
