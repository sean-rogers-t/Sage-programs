# A four-coordinate test for pure odd E8 quartics

## Result

This note is an independent calculation for the
[D6 quartic step](E8_ALL_QUARTIC.md). Use its notation
\(N(Y)=\sum Y_i^2,\ M(Y)=\sum Y_i^4\) in any rank. For a
polynomial \(L\) on the Cartan write \(N_L=N(\nabla L)\),
\(M_L=M(\nabla L)\). Use the [restricted spaces](E8_ALL_COMPETITOR_JETS.md)
\(V_l\). In particular the six invariant variables are
\(a,b,c,d,e,h\), with \(a,\ldots,e\) the first five
elementary symmetric functions of the squares and \(h=\prod Z_i\).

**Proposition.** Let \(H\ne0\) be in the odd part \(h\mathbb C[a,b,c,d,e,h^2]\)
of \(V_l\) for \(10\le l\le38\). For any \(r\in\mathbb C\)
the invariant polynomial
\[
                    F=M_H+r N_H^2
\]
is nonzero. It has no repeated irreducible divisor in the
six-generator invariant ring unless \(r=-1\), when the only
such divisor is \(h\), with multiplicity two. Also \(N_H\ne0\).
This concerns all complex coefficients of \(H\). There is no
real sign assumption in the test. No claim about divisors
outside the invariant ring is needed.

For these degrees \(V_{4l-4}=0\). Thus when the coefficient
of \(M_H\) is nonzero the only surviving case for a repeated
initial divisor is the [axial contact](E8_ALL_AXIS_CONTACT.md).
The radial case \(N_H^2\) requires the separate sign argument.

## 1. Two restrictions and the algebraic checks

Set \(Z=(s,w)\), where \(w\) has five coordinates. Put
\(P=\prod w_i,\ e=P^2\) on \(s=0\). Define polynomials there by
\[
 H=s f(w)+O(s^3),\qquad f=P J,\qquad
 J=(H/h)|_{s=0},\qquad \psi=N_f.
\]
They have \(J,\psi\in\mathbb C[a,b,c,d,e]\) using the five
elementary symmetric functions of the remaining squares. Set
\(w=(t,u)\) with \(u\) of length four, and use \(a,b,c,d\)
for the elementary symmetric functions of the squares of \(u\)
when \(t=0\). Write
\[
                    q=J|_{t=0}\in\mathbb C[a,b,c,d].
\]
The [checker](tools/check_e8_all_odd_quartic.py) establishes
the following facts, with the elimination justified in §4.

1. The restriction of \(q\) to \(d=0\) is nonzero.
2. For every \(z\in\mathbb C\), \(\gcd(q,M_q+zN_q^2)=1\).
3. Also \(\gcd(q,N_q)=1\), with one exception allowed.
   In degree 16 write the odd basis in checker order as \(H_0,H_1\).
   The exception is proportional to \(13 H_0+471 H_1\).
   There the checker verifies directly on **five** coordinates that
   \(\gcd(J,N_J)=1\) and \(\psi\) is squarefree.

All gcds refer to the polynomial ring on the elementary
symmetric functions in the indicated rank. Norms and fourth
powers are always of the gradients in the original Cartan
coordinates. The finite-ratio test in item 2 includes the
exceptional parameter of item 3.

## 2. Lifting the checks back to five coordinates

The restriction \(t=0\) sets \(e=0\). It commutes with taking
\(N_J,M_J\), as the derivative in \(t\) then vanishes by
evenness. Any irreducible divisor of \(J\) is homogeneous in
the weighted variables. It stays nonzero of positive weight
on restriction since \(q\ne0\). We deduce
\[
 \gcd(J,N_J)=1,\qquad
               \gcd(J,M_J+zN_J^2)=1\quad(z\in\mathbb C).
 \tag{1}
\]
For the first assertion in the exceptional case use the direct
check. These identities imply squarefreeness of \(J\), since
a repeated factor would divide its ordinary gradient. The same
argument gives squarefreeness of \(q\), using the second check
even in the exceptional case. In detail, if \(G^2\mid q\) in
the invariant ring, then \(G\) divides every ordinary derivative
in Cartan coordinates. The invariant \(M_q/G^4\) would still
be a polynomial in the invariant ring.

We claim \(\psi\) is nonzero and squarefree. Indeed
\[
                         \psi|_{t=0}=d q^2
\]
since \(f=t(\prod u_i) q+O(t^3)\). In the exception this and
the direct gcd check suffice. Otherwise, if \(C^2\mid\psi\)
with \(C\) homogeneous of positive weight, then \(C|_{t=0}\)
is nonzero and divides \(q\), as \(d\) is prime and coprime
to \(q\). Choose an irreducible factor \(B\) of this restriction.
At the generic point \(B=0,t=0\), the binary initial form of
\(\psi\) in the parameters \(q,t\) is
\[
                            d(q^2+t^2 N_q).
\]
Here and below coefficients are read in the residue field of
the generic point. For this calculation pull back to
\(\mathbb C[a,b,c,d,t]\), inserting \(t^2\) as a fifth
square. The variables \(a,b,c,d\) now refer to the four squares.
Differentiating the expansion of \(f\) gives the displayed
form directly. Equivalently the error is in \((q,t)^3\)
by the polynomial identities for the invariant gradient norms.
The local ring at \((B,t)\) is regular with parameters \(q,t\),
since \(q\) is squarefree there. Both \(d\) and \(N_q\)
are units by items 1 and 3. The binary form has two distinct
roots over the algebraic closure, contradicting divisibility
by the square of the nonunit \(C\). This proves the claim.

These local calculations do not require regular Weyl orbits.
One can perform them directly in the elementary symmetric
variables after adjoining the additional coordinate. Whenever
a product of the remaining coordinates is used, its square
is the last elementary symmetric function. If that function
is a unit we may take an étale square root. In particular
no inversion of a root discriminant occurs.

## 3. The normal quartic

At \(s=0\), \(N_H=f^2\ne0\). When \(r\ne-1\),
\(F|_{s=0}=(1+r)e^2J^4\). When \(r=-1\), each pair of
distinct squared gradient entries is divisible by \(h^2\)
in the Cartan polynomial ring by the odd parity of \(H\).
Their sum is invariant, so \(F/h^2\) belongs to the invariant
ring. Since \(\nabla H=(f+O(s^2),s\nabla f+O(s^3))\),
\[
                       (F/h^2)|_{s=0}=-2 J^2\psi\ne0.
\]
Thus \(F\) is always nonzero and \(h\) has multiplicity exactly
two for \(r=-1\).

Suppose some invariant irreducible \(D\ne h\) up to associates
satisfies \(D^2\mid F\). Its restriction at \(h=0\) is nonzero
of positive weight. If \(r=-1\) then \(D^2\mid F/h^2\)
and every irreducible factor of this restriction divides \(J\)
by squarefreeness of \(\psi\). For \(r\ne-1\) the restriction
can have factors from \(J\) or \(e\).

First take a factor of \(J\), at whose generic point \(e\)
is a unit since \(q\ne0\). Pull back to the five symmetric
variables and \(s\), adjoining \(P\) with \(P^2=e\) if needed.
Use the two regular local parameters \(J,s\) as in §2. With
\(U=N_J,\ V=M_J\), the initial form of \(F\), up to the
unit \(P^4\), is
\[
           (1+r)J^4+2rU J^2 s^2+(V+rU^2)s^4.                \tag{2}
\]
Indeed \(\nabla f=P\nabla J+J\nabla P\), so the second term
of this last expression contributes only at higher order.
In the symmetric variables one may also substitute
\(P_{w_i}=P/w_i\) and sum. The coefficients of that substitution
are regular after inverting \(e\), and reduction modulo \(J\)
gives the same gradient norms.

For \(r\ne-1\), (1) ensures that the first and last coefficients
of (2) are nonzero. The discriminant as a quadratic in \(J^2\)
with \(s=1\) is
\[
                       -4\big((1+r)V+rU^2\big)\ne0
\]
by (1). Thus no binary square divides (2). For \(r=-1\)
divide by \(h^2\), removing \(s^2\) times a unit. The remaining
binary form is proportional to
\(-2U J^2+(V-U^2)s^2\), also squarefree by (1). Both alternatives
contradict the required square of the initial form of \(D\).

It remains to treat the factor \(e\) when \(r\ne-1\).
Put \(Z=(s,t,u)\) with \(u\) generic of length four. Then
\(H=st(\prod u_i) q+\) terms of higher order in \(s,t\).
The initial form of \(F\), up to a unit, is
\[
                 (1+r)(s^4+t^4)+2r s^2t^2 .
\]
It is squarefree except at \(r=-1/2\), when it is proportional
to \((s^2-t^2)^2\). The invariant \(D\) vanishes at
\(s=t=0\) and is unchanged by exchange of \(s,t\) and by
simultaneous negation. Its initial form thus has even positive
degree. Its square could divide the last quartic only if that
initial form were proportional to \(s^2-t^2\), excluded by
exchange symmetry. This proves the proposition.

## 4. Exact verification and reduction argument

Run from this directory.

~~~sh
sage -python tools/check_e8_all_odd_quartic.py
~~~

We use the integral bases of the restricted-space calculation
and the trace routine of the [independent low-degree review](E8_ALL_QUARTIC_REVIEW.md).
The check uses \(\mathbb Q\) in degree 16, and \(\mathbb F_{32003}\)
otherwise. It gives the following counts. Each resultant
exclusion treats an actual possible degree after linear weight
constraints. Several charts and degrees are already impossible
by those constraints.

| \(l\) | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 | 34 | 38 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Odd dimension | 1 | 1 | 1 | 2 | 2 | 1 | 3 | 1 | 2 | 2 | 1 | 1 | 1 | 1 |
| Resultant exclusions | 1 | 0 | 2 | 7 | 5 | 2 | 15 | 2 | 4 | 6 | 2 | 2 | 2 | 2 |

For the reduction justification include all pairs
\([s_0:r_0]\) in the test for a common positive-weight divisor
of \(q\) and \(s_0M_q+r_0N_q^2\). Over either field first
check that the basis restrictions to \(d=0\) have full rank.
Any solution with complex coefficients gives one over a number
field by the polynomial incidence equations, including a divisor
and the two quotients. There are only finitely many possible
weights of the divisor. At a place above the indicated prime
normalize each of the coefficient vector of \(H\), the pair
and the divisor to have at least one unit entry. The reduction
of \(q\) is still nonzero by the rank check. The polynomial
products have multiplicative coefficient norm by reduction
in a polynomial domain, so the quotient coefficients are
integral. A zero reduction of the second polynomial would
still satisfy the common-divisor test. The reduced divisor
has positive weight, as all its monomials have that same weight.
If \(s_0=0\) in the residue field a common irreducible factor
must divide \(N_q\). Otherwise we may normalize the second
polynomial to \(M_q+zN_q^2\). Both cases are excluded over
the **algebraic closure** by the following tests. This is why
the infinite ratio is checked even in the modular computation.
No such reduction is used for degree 16.

Normalize the first nonzero basis coefficient of \(H\) to one.
Write \(G\) for either \(N_q\) or \(M_q+z N_q^2\).
If \(q,G\) have a common factor with last variable \(v\)
in \(a,b,c,d\), assign weights \(1,2,3,4\). Every monomial
of either polynomial has weight at least \(\mathrm{wt}(v)\)
in the variables through \(v\), by divisibility and homogeneity.
First impose the resulting coefficient equations. For each
possible degree \(k\ge1\) of \(q\) in \(v\), set its higher
coefficients equal to zero. The resultant of \(q,G\) in
\(v\) must vanish identically. Its specialization at any
choice of the other three variables is therefore zero.
The checker uses
\[
       (1,0,0),\ (0,1,0),\ (0,0,1),\
       (1,1,0),\ (0,1,1),\ (1,0,1).
\]
For \(G\) of ambient degree \(m\), a specialization lowering
its polynomial degree to \(m'\) requires the usual padding
factor \(\mathrm{lc}(q)^{m-m'}\) up to sign. This is the
degree-\((k,m)\) resultant even if the specialized leading
coefficient of \(q\) subsequently vanishes at a parameter.
Zero tests can be omitted and nonzero equations replaced by
products of their distinct irreducible factors. In each chart
and degree the ideal is the unit ideal or contains twelfth
powers of all degree-\(k\) coefficients of \(q\), which would
lower the degree. The descent to the next degree retains
only the linear equations and the vanishing of the higher
coefficients.

There is one exception for \(l=16,\ G=N_q,\ v=a\). The
weight equations force the parameter \(H=H_0+(471/13)H_1\).
Indeed \(q\) is divisible by \(a\) there, so \(N_q\) is as well.
On five coordinates use
\[
 \psi=eN_J+dJ^2+4eJ\sum_{i=1}^5(6-i)e_{i-1}J_{e_i},
 \qquad (e_0,\ldots,e_5)=(1,a,b,c,d,e),
\]
obtained by differentiating \(P J\). Over \(\mathbb Q\)
the gcd of \(J,N_J\) and also that of \(\psi\) with its five
partial derivatives are units, as checked directly. This handles
the sole exception in the four-coordinate test. The result uses
the restricted-space input and the usual polynomial resultant
and gcd identities. The case distinction, local lifting and
exclusions here are project deductions.
