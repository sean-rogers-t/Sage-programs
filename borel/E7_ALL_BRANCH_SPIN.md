# The D5 angular pencil on the outer edge of support 67 in E7

This is an internal deduction using the Weyl character formula.
It excludes **all** nonreal upper-string roots at the pointed edge
\(i=7\) of this support, uniformly in both positive labels. A
quadratic variation of the Hessian at the identity replaces the
cubic-moment test of the [E6 outer pencils](E6_ALL_OUTER.md).
The third moments in D5 vanish identically.

## 1. Angular statement and weights

Delete 7 and 6 from E7. Order the remaining D5 nodes as
\(1,3,4,2,5\), with last two simple roots \(e_4-e_5,e_4+e_5\).
The attachment of 6 gives the half-spin weight
\(\omega=(1,1,1,1,1)/2\) in orthonormal coordinates. Write
\[
 P=\chi_\omega,\qquad
 Q_{\rm red}=\chi_{n\omega},\qquad
 Q_{\rm blue}=\chi_{(n+1)\omega-e_4-e_5}.
\]
Here \(n=d_6+1\), and the choice of chirality is immaterial by
a coordinate inversion. Use logarithmic derivatives.

**Proposition.** For either red \(n\ge2\) or blue \(n\ge3\),
\[
                           \det(zD^2P-D^2 Q)
\]
has no factor of positive \(z\)-degree monic over the Laurent
ring of any connected finite torus cover, even after inverting
\(P\). Nonzero constant multipliers of the matrices do not
change the conclusion.

## 2. The weighted initial forces the whole pencil

Use logarithms \(x_i\) with \(t^{e_i}=\exp(2x_i)\).
Use doubled weights \(w\) of \(Q\), counting multiplicities,
and set
\[
 d=Q(1),\quad a=\sum w_1^2,\quad b=\sum w_1^4,\quad
 e=\sum w_1^2w_2^2,\quad
 \alpha=b-3e+2a,\quad \beta=e-a.
\]
For \(P\) the three moments are all 16. Even sign changes and
permutations imply vanishing of odd moments through degree
three, and degree-four moments vanish unless all exponents are
even. Let \(\delta=z-a/16\), with weight two compared with
weight one for each \(x_i\). Twice the initial matrix is
\[
       u I-\alpha\,\operatorname{diag}(y_i)-2\beta\,xx^t,\qquad
       y_i=x_i^2,\qquad u=32\delta-\beta\sum y_i .
\]
Indeed its diagonal before collecting terms is
\(32\delta-(b-a)x_i^2-(e-a)\sum_{j\ne i}x_j^2\), and its
off-diagonal entries are \(-2(e-a)x_ix_j\). Its determinant is
nonzero as a polynomial since it is monic of degree five in \(u\).

The moment calculation in §4 gives
\[
\begin{array}{c|cc}
 &\alpha/d&\beta/d\\\hline
 {\rm red}& -2n(n-1)(n+8)(n+9)/231 & n(n-1)(n+8)(n+9)/77\\
 {\rm blue}& -2(n+1)(n-2)(5n^2+89n+368)/1155 &
       (n+1)(n+9)(15n^2+102n-40)/1155 .
\end{array}
\]
Thus \(\alpha<0,\beta>0,\alpha+10\beta>0\) throughout the
required ranges. In blue the last combination divided by
\(d\) is \(28(n+1)(5n^3+79n^2+300n-76)/1155\).

The initial determinant up to a unit is
\[
 f(u,y)=\prod_i(u-\alpha y_i)
          -2\beta\sum_i y_i\prod_{j\ne i}(u-\alpha y_j).
\]
First regard the \(y_i\)'s as independent letters. A polynomial
factorization would partition the letters between factors by
multiaffinity. No nonconstant factor can use only \(u\), since
the coefficient of \(\prod y_i\) is a nonzero constant by
\(\alpha(\alpha+10\beta)\ne0\). If letters \(i,j\) were separated,
the coefficients at \(1,y_i,y_j,y_i y_j\) with the other letters
zero would have rank one as a two-by-two array. This requires
\[
                    (\alpha+2\beta)^2=\alpha(\alpha+4\beta),
\]
contradicting \(\beta\ne0\). Thus \(f\) is irreducible.
It remains irreducible in \(u\) over the field after adjoining
all \(x_i=\sqrt{y_i}\). The extension degree is a power of two
and the degree of any root over the original field is five, so
the degree after extension is still divisible by five. Since
\(f\) is monic, substituting the squares and then the translated
\(u\) gives an irreducible polynomial in \(\delta,x\).

Any monic positive-degree divisor specializes at the identity
to a positive power of \(\delta\). Its weighted initial is
therefore nonconstant and must contain the entire determinant
initial. Its \(z\)-degree is then five. In particular all roots
of the pencil would be integral over the indicated ring. This
argument is local in analytic logarithms at the torus identity.
It persists under an isogeny since its differential is invertible.
The multiaffine proof and the passage through the square roots
work in any **odd** dimension \(r\) with
\(\alpha\beta(\alpha+2r\beta)\ne0\), for the same matrix form.

## 3. A radial pole

Use \(v=(1,1,0,0,0)\), \(t^{e_1}=t^{e_2}=s\), remaining vector
letters one, on the cocharacter through the identity. The
permutations of the first two coordinates and even sign changes
on the other three have common fixed line \(\mathbb C v\).
This group fixes the cocharacter pointwise, so both Hessians
split off the line. A root of the pencil over this line is
\[
                       z_\parallel=\frac{D_v^2 Q}{D_v^2 P},
                 \qquad D_v=s\,\frac{d}{ds}.
\]
Here \(P=8+4(s+s^{-1})\) and \(D_v^2P=4(s+s^{-1})\). At
\(s=\sqrt{-1}\) the denominator vanishes and \(P\ne0\).
The numerator at that point, multiplied by 48, is as follows.

| \(n\bmod4\) | Red | Blue |
|---|---|---|
| 0 | \(-24n(n+4)^2(n+8)\) | \(-2n(n+4)^2(n+8)(n+83)\) |
| 1 | \(-(n-1)(n+3)^2(n+7)(n+20)\) | \(-6(n+3)^2(n+7)(n^2+18n-16)\) |
| 2 | \(-120(n+2)(n+6)\) | \(2(n+2)(n+6)(n^3+7n^2-64n-628)\) |
| 3 | \((n-12)(n+1)(n+5)^2(n+9)\) | \(6(n+1)(n+5)(n^3-3n^2-186n-704)\) |

Every entry is nonzero in its range. The two blue cubics each
have one positive real root by signs. The first is between 8 and
9, the second between 16 and 17. In red the exceptional root 12
in the last polynomial has the wrong residue class. Hence
\(z_\parallel\) has a genuine pole on this torus line. A finite
cover only requires a power substitution for \(s\), preserving
this pole. A monic equation regular there cannot hold for a
rational function with a pole. This proves the proposition.

## 4. A certificate for all exponents

The [checker](tools/check_e7_all_branch_spin.py) uses the D5
positive roots \(e_i\pm e_j\), \(i<j\), and
\(\rho=(4,3,2,1,0)\). For \(v=e_1\) or \(e_1+e_2\), let
\(R_v\) consist of the positive roots perpendicular to \(v\).
Use one signed permutation \(w\) with an even number of sign
changes for each distinct \(w^{-1}v\). For a highest weight
\(\mu\) form
\[
 A_\mu(X)=\sum_w\det(w)\,
   \prod_{\gamma\in R_v}\langle\gamma,2w(\mu+\rho)\rangle
   X^{\langle v,2w(\mu+\rho)\rangle}.
\]
The line character is \(A_\mu/A_0\) with \(s=X^2\). This follows
by grouping the Weyl formula by the stabilizer of \(v\) and
taking the first nonzero transverse alternant coefficient.
Indeed the least possible alternating polynomial in the
transverse log direction has degree \(|R_v|\), the product of
the positive linear factors. Its coefficient in the alternant
is proportional to that same product evaluated on the shifted
weight, by alternation in both arguments and differentiation
by the product of the root derivatives. The common factor cancels.

The exponents and each of the \(|R_v|\) factors in a summand
are affine in \(n\). At \(X=1\) the denominator has order
\(20-|R_v|\) by the Weyl denominator formula. Consequently the
moment of order \(k\) in doubled exponents is polynomial in \(n\)
of degree at most \(20+k\), by expanding in \(\log X\) and
dividing by the fixed denominator. The axis gives \(a,b\).
The second line gives \(2b+6e\) at order four. After clearing
the dimension factor \(d\), all proposed identities in §2
are of degree at most 24. The 25 consecutive tests for each
color therefore suffice.

On \(v=e_1+e_2\) the \(s\)-exponents are integral, affine in
\(n\) with integer slopes, and \(|R_v|=7\). Since all nonzero
root pairings with \(v\) have absolute value one or two, the
specialized denominator is nonzero at \(s=\sqrt{-1}\).
The second log derivative there is polynomial of degree at
most nine on each residue class modulo four, from seven root
factors and at most two differentiations. Ten consecutive
tests per residue certify §3. These are identities in the
unbounded parameter.

```sh
python -B tools/check_e7_all_branch_spin.py
```

## 5. Return to the active edge

Let \(d=d_7\), \(n=d_6+1\), \(x=t^{-\alpha_7}\) and \(y\)
the centered letter at 6, projecting off **only** the inactive
D5 space. Put \(S_k=1+x+\cdots+x^k\). Use a finite monomial
cover to separate the D5 angular letters. The highest weight
has no D5 projection. Apply the [outer edge expansion](E6_ALL_EDGES_REVIEW.md),
§5, with angular dimension five. For clarity, group the shifted
Weyl numerator by the Levi deleting node 6. A nonidentity
minimal left coset word begins with \(s_6\). Its first cost in
the 6-letter is \(n\), since every prefix inversion root lies
outside the Levi. The only next step of cost one is \(s_5\)
because \(d+1\ge3\) at any nonreal root of \(S_d\). Its
deficit gives precisely the shifted blue term. After dividing
by the Levi denominator the first terms are
\[
 S_d-y^n S_{d+n} Q_{\rm red}
          + y^{n+1} S_{d+n+1}Q_{\rm blue} + O(y^{n+2}).
\]
The remaining reciprocal denominator starts
\(1+y(1+x)P+O(y^2)\) by the orbit of \(-\alpha_6\) on the
Levi. At a nonreal root \(\zeta\) of \(S_d\) the first surviving
term is \(\gamma y^h Q\) with
\[
 (h,\gamma,Q)=
 \begin{cases}
 (n,-(1-\zeta^n)/(1-\zeta),Q_{\rm red})&\zeta^n\ne1,\\
 (n+1,1,Q_{\rm blue})&\zeta^n=1 .
 \end{cases}
\]
In blue necessarily \(n\ge3\), exactly the range allowing
\(\alpha\ne0\) in §2.

Set \(x=\zeta\exp(y^{h-1}w)\) and
\(\beta_0=x S_d'(x)|_{x=\zeta}\ne0\). Differentiate the
character **before** substitution. Divide its Hessian by the
highest monomial. The two active pivot directions have limiting
mixed entry \(-[\alpha_6]\lambda\,\beta_0\ne0\), and the
\(yy\) log entry has order at least \(h-1\). The two angular
couplings have orders at least one and \(h\) respectively.
Since the first diagonal of the inverse pivot has order at
least \(h-1\), the Schur correction starts in order \(h+1\).
The direct angular term at order \(h\) is
\[
                \beta_0(1+\zeta) w D^2 P + \gamma D^2 Q .
\]
This has determinant of degree five in \(w\).

Before moving \(x\), the full stripped determinant has order
five in \(y\), with coefficient proportional to
\((S_d D^2 S_d-(D S_d)^2)S_d^5(1+x)^5\det D^2P\).
This coefficient has order five in \(x-\zeta\).
The moved order \(5h\) is thus the largest possible, and the
same is true separately in each Laurent factor. Indeed for
initial order \(b\) and vanishing order \(l\) in \(x-\zeta\),
the term in \(w^l\) forces moved order at most \(b+(h-1)l\).
The bounds add, so equality holds throughout.

In particular, any complementary factor with constant term
one in the lowering letters, and no inactive widths, has
initial \(y\)-coefficient on this edge depending on \(x\)
alone. If \(\zeta\) were a root, its moved coefficient would
have positive \(w\)-degree and constant nonzero leading
coefficient. It would give a monic Laurent factor of the
angular determinant after rescaling, contrary to §§2–3.
The same holds if the leading coefficient becomes a unit on
inverting \(P\). The no-inactive-width input for this application
is supplied separately by the vertex calculation. The angular
pencil itself requires no global factorization hypothesis.
