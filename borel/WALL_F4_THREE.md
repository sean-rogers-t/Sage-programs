# Full symmetric monodromy in F4 outside a finite set

**Subsequent result, 11 December 2026.** The
[complete proof and audits](F4_CLASSIFICATION_SESSION.md)
give full symmetric inverse groups on all 15 supports in F4,
without exceptions, and their independent joint actions.
The historical bounds below are superseded.

## Statement and reduction

For the original Springer–Cayley maps attached to the nonzero
irreducible highest weights of complex \(F_4\), **only finitely
many weights can fail to have the full symmetric group on their
actual generic inverse points**. This holds over the ordered Cartan,
the simultaneous Weyl quotient and the Lie algebra. There is no
condition on support or relative label growth. The theorem leaves
an unspecified finite set. We have no example of a failure. The
[strict](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) and
[fundamental ray](WALL_FOLD_F4_INNER_SYMMETRIC.md) results already
have no such restriction.

This is a project deduction, using the [published construction](https://arxiv.org/abs/math/0109066),
[explicit torus formula](https://arxiv.org/abs/1701.01538),
classical Weyl theory, and the [two-label proof](WALL_F4_PHASE.md).
Here we establish the three unrestricted polynomial requirements
of Section 2 there for a direction on **three** nodes, for every
dominant background. This suffices. On each wall the two-label
proof reduced any infinite failure set to proportional growth of
three labels on one of finitely many rational affine lines. Along
such a line use the three-node direction, keeping a fixed background.
Apply Section 1 there (equivalently the general specialization and
logarithmic tangent argument with one phase). In particular we retain
the removal of the uniformly [bounded binomial part](WALL_F4_BINOMIAL.md)
and of the vertical content, the comparison against arbitrary
competing ramification for the *same* representation, and
[adjunction](WALL_ADJUNCTION.md). This argument by itself claims
no independence across different weights.

## 1. A common setup

Let \(\sigma\) be a dominant direction positive at exactly three
nodes. Write \(\beta\) for the remaining simple root. The background
\(\lambda\) may have any nonnegative labels. Use the variables
\(x,V\), the coefficients \(f_v(x)\) and the potential
\(\sum_{v\in W\sigma} f_v(x)V^v\) of the two-label proof. Thus
the common denominator of the signed coefficients is the Weyl
alternant of \(\rho\) and the numerator at \(v=w\sigma\) is
\[
          \det(w)\, x^{w(\lambda+\rho)}
                            (1-x^{-d\,w\beta}),\qquad
          d=\langle\lambda+\rho,\beta^\vee\rangle.
\]
Differentiate logarithmically in \(x\), holding \(V\) fixed.
Here we prove irreducibility of the Hessian determinant in the phases
over the coefficient function field, and the nonzero kernel cubic
and gradient pairings there. The Newton polytope is again four times
the orbit hull, by the identity expansion in that proof. Once
irreducibility holds, the gradient pairing follows exactly as there.
For each of the four supports the [checker](tools/check_wall_f4_three.py)
tests that the differences of inverse-Hessian correction terms
modulo the common leading line detect every nonzero correction in
the three-coordinate space. This uses all three active reflections.

Choose nodes as follows, in Bourbaki numbering. Write \(k\) for
the third active node, outside the chosen pair \(i,j\).

| Inactive \(\beta\) | \(i\) | \(j\) | \(k\) |
|---|---:|---:|---:|
| 4 | 3 | 2 | 1 |
| 1 | 2 | 3 | 4 |
| 3 | 2 | 1 | 4 |
| 2 | 3 | 4 | 1 |

Always \(i\) neighbors \(\beta\), while \(j\) is perpendicular
to \(\beta\). Denote the two positive direction labels on \(i,j\)
by \(a,s\). Put \(c=-C_{ji}\), \(l=s+ca>s\), where \(C\) is
the Cartan matrix with coroot rows. Write \(I,J\) for the simple
root forms at \(i,j\) restricted to the mirror of \(\beta\).

We first tie both simple edges at \(i,j\) to the same determinant
factor, once. Use the two initial polygons of Section 4 of
[the two-label proof](WALL_F4_PHASE.md) on this pair. The coefficient
at a vertex has a pole on the \(\beta\)-mirror precisely when
\(w\beta\ne\pm\beta\), which on this face means positive \(i\)-deficit.
As there the regular terms are the identity and \(s_j\), and the
closest pole terms are \(s_i,s_j s_i\). The planar geometry and
the two successive minimizations are unchanged. For a double bond
either orientation works by drawing its first reflection as the
swap of two coordinates and the second as a sign change. This is
a similarity on the real reflection plane. The root steps still
use their own lengths, giving the indicated \(l\).

It suffices to show irreducibility of the **second** initial over
the function field of the mirror, retaining its full long edge.
Recall its matrix. Set \(h=\log x^\beta\), scale the normal row and
column by \(h\), and set \(V^{-\alpha_i}=h^{1/a}/u\). After removal
of common terms, the limit has the form
\[
  \begin{pmatrix}
    2P&-(D P)^t\\ -D P&D^2P+u^a D^2S
  \end{pmatrix},                                                    \tag{1}
\]
where \(D\) now denotes the three tangential log derivatives.
\(P\) is the sum of the first pole residue and \(z^l\) times the
second, \(S\) the first regular coefficient plus \(z^s\) times the
second, \(z=V^{-\alpha_j}\). The first regular coefficient is denoted
by \(R_*\). The two sums have particularly simple exact ratios
\[
 \begin{split}
 S/R_* &=1-z^s e^{-B J},\\
 P/R_* &=-\big[f(I)-z^l e^{-B J} f(I+cJ)\big]/d,\\
 f(I)&=e^{-a_0 I}(1-e^{-b_0 I}),\\
 a_0&=\langle\lambda+\rho,\alpha_i^\vee\rangle,\quad
 b_0=-C_{i\beta}d,\quad B=\langle\lambda+\rho,\alpha_j^\vee\rangle .
 \end{split}                                                       \tag{2}
\]
Here the linear forms are evaluated on logarithmic mirror coordinates.
These identities follow by applying the indicated simple reflections
to the two-term numerators and taking the value or residue. All three
constants \(a_0,b_0,B\) are strictly positive.

## 2. The limiting determinant, its content and the cubic test

On the mirror let \(x=\exp(\epsilon y)\), \(y\) tangential. Absorb
the resulting powers of \(\epsilon\) by scaling the tangential
rows and columns by \(\epsilon\), and \(u\) by \(\epsilon^{1/a}\)
as in the preceding proof. Up to constants the leading forms of
\(P,S\) are
\[
        R L,\quad R(1-z^s),\qquad
        L=I-U(I+cJ),\quad U=z^l,\qquad
        R=\prod_{\gamma>0,\ \gamma\ne\beta}\gamma(y)^{-1}.
\]
Here \(L\) denotes either the linear form or its value at \(y\).
Nonzero constants are absorbed in \(u^a=t\). Write
\[
     g=\nabla R/R,\quad H=\nabla^2 R/R,\quad
     m=g-L/L(y),\quad v=H^{-1}m,\quad \nu=m^t v/2 .
\]
In \(L/L(y)\) the numerator means the covector. These are ordinary
derivatives in \(y\). At real generic \(y\), \(H\) is positive
definite. On eliminating the normal pivot, dividing by the leading
\(P\), the limiting tangential matrix becomes
\[
             T H-mm^t/2,\qquad T=1+t(1-z^s)/L .
\]
Indeed differentiating \(RL\) contributes
\(g(L/L(y))^t+(L/L(y))g^t\), and the outer square subtracted at
the pivot uses \(g+L/L(y)\). Thus up to a nonzero factor independent
of \(z,t\) the limiting determinant is
\[
     L^4 T^2(T-\nu).
                                                                    \tag{3}
\]
**This limiting polynomial is reducible.** Treat the next correction
before drawing any irreducibility conclusion.

Here are the finite identities needed from the checker. Put
\[
   Q(U)=2L(y)^2-(L(y)g-L)^t H^{-1}(L(y)g-L),
\]
where the unsubstituted \(L\) is the covector. Over the \(y\)-field this is
quadratic with distinct nonzero roots, does not vanish at the root
of \(L\), and has no constant root over algebraically closed
constants. For the last claim take the gcd of its evaluations at
several \(y\)'s. Also \(Q(L=0)\ne0\) means the indicated nonvanishing
after setting \(U=I(y)/(I+cJ)(y)\).

It follows that (3) is primitive in \(t\) over the Laurent ring in
\(z\). Indeed a common root must kill the highest coefficient,
so either \(1-z^s=0\) or \(L=0\). At a root of unity neither
\(L\) nor \(Q\) vanishes identically in \(y\). At \(L=0\) inspect
\[
           (L+t(1-z^s))^2(Q/2+tL(1-z^s)).
\]
Neither factor is identically zero in \(t\). The same primitivity
holds before the identity reduction, since this reduction keeps the
full \(z\)-width \(4l\) from the constant coefficient. That coefficient
also has simple nonzero roots coming from \(Q\), which persist.
Thus, after we prove irreducibility in the **unpowered** cubic
variable, substituting \(t=u^a\) will retain irreducibility.
Indeed a simple nonzero root of the constant coefficient gives a
smooth point on the curve with \(t\) a parameter, over a separable
extension if necessary, and valuation one forces the full degree.

For the kernel cubic, at a zero from \(Q\) the tangential kernel
is \(v\), with normal coordinate zero. To see this, normalized
polar matrices share the vector \((1,-y/N)\) as in Section 5 of
the preceding proof, here \(N=23\). It pairs nontrivially with
itself there, so the kernel is tangential. The checker finds a simple
root with the third directional derivative of \(RL\) along \(v\)
nonzero, by differentiating the reciprocal product. This check
lifts to characteristic zero by simplicity. As in that proof,
lift on the long edge, then on the face and full determinant to
obtain the required cubic condition once irreducibility holds.

## 3. First correction of the cubic

Return to (1), after scaling at the identity but **before** reducing
in \(\epsilon\). Use ordinary derivatives in \(y\), and remove
uniform powers of \(\epsilon\) and scalar constants from \(P,S\)
as above. Take \(T=1+t S/P\) using these actual functions. Over
the function field this is an invertible affine parameter change.
The normalized matrix after the normal pivot is exactly
\[
     T H_S + H_P-H_S-\tfrac12 g_P g_P^t,
     \qquad g_F=\nabla F/F,\quad H_F=\nabla^2F/F .
\]
At \(T=0\) the constant matrix in \(\epsilon\) is \(-mm^t/2\).
On its kernel plane the coefficient at order one is the restriction
of \(2M/L(y)\), where the binary quadratic form in \(I,J\) is
\[
 \begin{split}
  M={}&-A I^2+U(I+cJ)\big[A(I+cJ)+BJ\big]\\
      &-\frac{B z^s}{1-z^s}\big[I-U(I+cJ)\big]J,
             \qquad A=a_0+b_0/2.
 \end{split}                                                       \tag{4}
\]
Here is a derivation. Cancel the common tangential Hessian of the
regular term \(R_*\). Write \(p=\nabla(P/R_*)/(P/R_*)\) and
\(q=\nabla(S/R_*)/(S/R_*)\) after scaling. The terms involving
\(p\) and the first gradient of the common term combine with
the subtracted square to give
\(-\tfrac12(g_{R_*}-p)(g_{R_*}-p)^t\). Its first variation vanishes
on the kernel plane. The Hessian of the pole numerator ratio at
order one gives the first two terms of (4) times \(2/L(y)\)
by expanding (2). The regular numerator has no Hessian through
order one and \(q=\epsilon B z^s J/(1-z^s)+O(\epsilon^2)\).
In the remaining mixed regular correction use \(g=L/L(y)\)
on the plane. This gives exactly the last term.

In the alphabet \(I,I+cJ\) the determinant of the binary matrix is
\[
     -A(A+B/c)U-\frac{(B/c)^2(U-z^s)^2}{4(1-z^s)^2}.             \tag{5}
\]
Thus it cannot vanish identically in \(z\), as is also clear at
\(0<z<1\). The sign matters when \(l=2s\).

We exclude a rational root of this cubic, which suffices. Divide by
the leading coefficient (a unit near the generic identity limit)
to use monic equations. A root in the mirror function field with
\(z\) adjoined expands integrally at \(\epsilon=0\), with coefficients
in \(k(y,z)\). The expansion uses independent generic slopes, so is
injective by independence of exponentials. It reduces either to the
simple root \(\nu\) or to the double root zero. We treat these
possibilities separately.

### A pole on the simple branch

At \(z=0\), so \(L=I\), there exists a point of \(y\)-space with
\(\nu=0\), with \(H\) invertible and all arrangement forms nonzero,
and with \(I(v)\ne0\). One \(y\)-derivative of \(\nu\) there is
nonzero. These assertions are checked modulo 257 and lift at a
smooth point. Suppose a rational root reduces to \(\nu\). At general
\(y,z\) its first-order coefficient is given by implicit differentiation
of the simple eigenvalue, dividing minus the contraction of the
first-order matrix on \(v\) by \(v^t H v=2\nu\). At the indicated
point \(v\) belongs to the plane \(m^\perp\). The numerator there,
up to sign, is \(-2 A I(v)^2/I(y)\), nonzero by (4).
Thus the coefficient has a genuine pole, impossible. More explicitly
the monic cubic coefficients belong to the regular local power series
ring at \((\epsilon,z,y)=(0,0,y_0)\). The rational root must belong
to that ring by normality. Its reduction and linear coefficient agree
with the generic formulas by expansion first in \(\epsilon\), since
the \(y\) perturbations are independent. This gives the contradiction.

### The double branch splits only after a field extension

For a rational root reducing to zero, its order-one coefficient must
solve the quadratic pencil on \(m^\perp\) given by the restriction
of \(H\) and (4) times \(2/L(y)\). This follows by taking the leading
two-by-two determinant after pivoting in the one nonzero direction.
We show this quadratic is irreducible over \(k(y,z)\).

Use the second test at \(z=0\). There is a regular point with
\(H\) invertible, \(\nu\ne0\), \(I,J\) independent on \(m^\perp\),
and a simple zero in the \(y\) variables of
\[
           2\nu\, I^t H^{-1} I-I(v)^2 .
\]
Here again all denominators are nonzero and the checker supplies
a smooth lift. Since \(\nu\ne0\), \(H\) restricts nonsingularly to
the plane. The displayed condition says the restricted trace of
\(I^2\) against \(H\) vanishes simply, by subtracting the
\(H\)-orthogonal projection onto \(v\). Thus the trace \(b\) of
the restricted normalized correction \(2M/L(y)\) against \(H\)
is a local coordinate at this point (use (4) at zero).
Its determinant is \(z^e\) times a unit there, for some finite
\(e>0\), by independence on the plane and (5). Consequently its
discriminant has the form
\[
                      b^2-z^e\,\text{unit}.
\]
This is not a square even in the fraction field of the local power
series ring. After replacing \(z\) by \(w^2\), the two branches
in \(b\) have distinct nonzero leading coefficients at order \(e\)
in \(w\). Indeed put \(b=w^e u\) and lift both simple roots.
Each branch has multiplicity one by differentiation. A square
would have even orders. This excludes the last rational root and
finishes the two-edge assignment.

## 4. Attaching the third edge when the inactive node is internal

Now \(i,k\) both touch \(\beta\) and commute. Expose their rectangular
face. Any factor contributing on its \(k\)-edge without contributing
on its \(i\)-edge would give a nonconstant factor depending only
on the second letter, up to units. Indeed a summand of a rectangle
is axis parallel and opposite edge lengths agree, also for a segment.

Take the full identity limit in rank four as in (1) of
[the preceding proof](WALL_F4_PHASE.md), preserving all four
vertex coefficients. Put \(R_4(y)=\prod_{\gamma>0}\gamma(y)^{-1}\).
The resulting face matrix is the ordinary Hessian of \(R_4 P\),
where in the two powered phase letters \(X,Z\),
\[
 P=(1-X)(1-Z)\beta-X(1-Z)c_i\alpha_i
                           -Z(1-X)c_k\alpha_k .
\]
This follows from the two-term numerator or the signs of the
transformed inactive root. Here \(c_l=-C_{l\beta}>0\).
We view \(P\) as a linear form, with value \(p=P(y)\).
Writing \(g,H\) for the normalized gradient and Hessian of \(R_4\),
the determinant after removing units is
\[
 p^2 \left[(p+g^tH^{-1}P)^2
              -(g^tH^{-1}g)(P^tH^{-1}P)\right].                    \tag{6}
\]
Use the two-column determinant lemma. The ternary quadratic in
brackets is nonsingular on the span of the three root forms and
nonzero on \(\alpha_k\), verified by specialization. For fixed
nonzero \(Z\ne1\) the two coefficients of \(P\) in \(X\) span
a plane over the algebraic closure of the \(y\)-field (compare
\(\alpha_i\) and the constant term). A nonsingular ternary quadratic
cannot vanish identically there. At \(Z=1\) use the test on
\(\alpha_k\). And the scalar \(p\) is never identically zero in
\(X\) for any such fixed \(Z\), by the \(\alpha_i\) coefficient
after separating the common \(1-X\) term. Thus (6) has no factor
in \(Z\) alone, including after either power substitution. All
the \(k\)-edge belongs to the same factor as the \(i\)-edge.

## 5. Attaching the third edge when the inactive node is terminal

Here \(i,j,k\) form a chain with \(j,k\) joined by a single bond.
Expose the face for these **three** nodes. Repeat the same mirror
transition as in (1), keeping the third phase letter free. All
vertices of \(i\)-deficit zero are regular and the others have
a pole, since the pairing with \(\beta^\vee\) detects precisely
that deficit. Those of least positive \(i\)-deficit \(a\) are
exactly the orbit of \(s_i\sigma\) under \(W_{j,k}\), while the
regular ones form the orbit of \(\sigma\) under that same group.
Indeed apply reflections in time order along a reduced word.
Simple deficits increase at each occurrence. At first use of
\(i\) the cost is at least \(a\), with strict increase if \(j\)
has already occurred. A preceding \(k\) commutes past \(i\).
This proves the assertion, including its converse by invariance
of \(i\)-deficit under \(W_{j,k}\).

Thus the new determinant has degree at most \(3a\) in \(u\) after
monomial removal. Its minimum is zero. Its face at zero \(k\)-deficit
is precisely the irreducible second polynomial (1) proved above,
of that same full degree. Therefore only one factor can have
positive \(u\)-width, since widths add and cannot increase on
taking a face. Call this the chosen factor. It has the full
\(j\)-edge at \(s_i\sigma\) on the polar side. This is also a
full original edge. In fact the two endpoints are poles in the
first polygon and survive into the transition at the least positive
deficit. For each endpoint the pure determinant coefficient of
its polar matrix is nonzero. By the shared minimizing terms argument
of the preceding proof, the entire exposed edge is retained factor
by factor. In more detail, normalize each factor by its minimum
\(h\)-order after the common row and column scaling (distribute
the overall scalar arbitrarily). The product has minimum order
zero. At every pole vertex this minimum is attained, so every
summand vertex in its decomposition attains the corresponding
factor minimum. On adding deficit divided by \(a\) the new
minimum of the product is attained at each closest pole vertex,
so this is again true factor by factor. In particular every edge
between two closest pole vertices is retained in the \(u=0\)
face after stripping common monomials. This applies to the
\(k\)-edge at \(s_i\sigma\) as well.

We show that no other factor can take any of this \(k\)-edge.
Otherwise it is independent of \(u\), up to a unit, and would
remain nonconstant at the **homogeneous** mirror limit in Section 2,
because both its polar endpoints again survive there. Also the
chosen factor retains the whole \(j\)-edge there.

In that limit the pole sum is \(R P\), with \(P\) a linear form
on the three-dimensional mirror, and the regular sum is \(R S_0\),
where \(S_0\) is independent of \(y\). Ignore units monomial
in the phases. These statements follow by the same two-term
numerator as in (2). For the regular orbit the leading forms
are the same reciprocal product up to sign. For the pole orbit
multiply this by the corresponding translate under \(W_{j,k}\)
of \(I\). The leading coefficients differ only by the Weyl signs
and a common nonzero scalar. In the notation \(K=\alpha_k\) on
the mirror the three possible forms are
\[
                    I,\quad I+cJ,\quad I+cJ+cK.
\]
They are independent and each occurs twice. Its coefficient in
\(P\) is a signed monomial times a binomial in the two free phase
letters. The three binomial directions are distinct. Indeed the
stabilizer of \(I\) in the A2 action is generated by \(s_k\)
and the three pairs are its translated edges of a regular hexagonal
orbit (regular here means positive labels). Thus these coefficients
have no common nonunit divisor, even including their phase powers.
It follows by Gauss that the scalar \(P(y)\) is irreducible in
the joint polynomial and Laurent ring, and also over \(k(y)\) in
the phases by localization. Its Newton polygon contains the whole
hexagon of the six pole terms.

The highest \(u\)-coefficient of (1) in this limit is, up to
nonzero factors from the mirror field, \(P(y) S_0^3\). An extra
factor independent of \(u\) cannot contain \(P(y)\), as it would
receive positive length on the \(j\)-edge already assigned. Nor
can a factor of \(S_0\) divide the constant term. Here is a
direct verification of the latter point.

Reduce on any prime of \(S_0\) over the algebraically closed
constant field, keeping \(y\) free. Such primes remain irreducible
over the purely transcendental extension. The three binomial
coefficients cannot all vanish, so \(P\) is still a nonzero
linear form over this residue field. The constant term of (1)
is the ordinary four-variable Hessian determinant of
\(h^{-1}R(y)P(y)\) at \(h=1\). It is nonzero for **any** nonzero
linear form here. Indeed take three independent projected root
forms as linear coordinates \(y_1,y_2,y_3\), ordered so that \(P\)
has nonzero last coefficient. Take successive lowest terms at
\(y_1=0\), then \(y_2=0\). The initial of the rational function
is a Laurent monomial in \(h,y_1,y_2,y_3\) with **all four**
exponents strictly negative. For \(y_3\) this follows because
there are at least two denominator forms nonzero on that last
axis. For example take the three remaining simple forms. Besides
the last simple root, its sum with a neighbor is another such
root, even when this neighbor is \(\beta\). The Hessian scaled
on both sides by the coordinates and divided by the function has
initial \(dd^t-\operatorname{diag}(d)\) for that exponent vector
\(d\), by logarithmic differentiation. This is positive definite.
The scaling in \(h\) is homogeneous, so evaluation at one does
not change nonvanishing. This excludes the last possible extra
factor on the \(k\)-edge.

Consequently at \(s_i\sigma\) the translated \(k\)-edge belongs to
the owner of the chosen \(j\)-edge. The edge joining \(\sigma\)
to \(s_i\sigma\) and this \(j\)-edge already agree in ownership,
by applying the rank-two result at \(s_i\sigma\). Since \(i,k\)
commute, opposite edge lengths in their rectangle agree in every
summand, tying the original \(k\)-edge too.

## 6. Conclusion and independent checks

We have tied all three simple edges at every vertex in each choice
of chamber. The remaining inactive reflection always fixes at
least one, so this ties all incident edges. Connectivity of the
polytope now gives a single irreducible phase determinant with
multiplicity one. Together with the two kernel tests this completes
the proof.

The [exact checks](tools/check_wall_f4_three.py) over the prime
257 include the rank tests, both smooth crossings and a nonzero
cubic on the long edge. The two crossings use respectively
\(2\nu\) and \(2\nu I^tH^{-1}I-I(v)^2\), differentiating through
the inverse matrix. They use simple-root coordinates with the
inactive coordinate deleted on the mirror. A nonzero derivative
gives a smooth lift in characteristic zero with the same
nonvanishings. A [second implementation](tools/check_wall_f4_three_review.py)
uses characteristic 269 and full matrices. The proof for unrestricted
labels uses (5), the local eigenvalue argument and propagation.
The prime calculations alone give no group classification.
