# Private angular directions at free E7 edges

We work on a finite monomial cover of the complex root torus.
These are project deductions for the **angular pencils** in
the [free edge method](E6_ALL_FREE.md), §§3–4. The character
layers, costs, amplitudes of other positions and available
localizations in the full determinant must be justified
separately. Here we prove the following tests.

* With a mass variable retained, a generic eigenvector cannot
  have zero mass coordinate in the private angular spaces
  below. This remains valid on specializing the other specified
  angular components to the identity. In particular the generic
  unrestricted spectrum on mass plus these spaces is simple.
* On \(T_2T_3\) or \(T_2T_4\) the pure angular pencil admits no
  monic factor of positive degree in its spectral parameter,
  even after inverting \(T_2\). For \(T_3\) alone this holds
  after inverting \(T_3\). For the exterior square in
  dimension five the analogous assertion holds even after
  inverting that exterior-square character.

All statements are unchanged by nonzero constant rescalings of
the two forms. The first test applies on the indicated slice,
so also for general angles in the full problem with vanishing
coordinates required in the frozen directions. The second test
uses exactly the localizations stated.

## 1. The blocks

Write \(T_d\) for the sum of \(d\) letters of product one,
\(h_n^{(d)}\) for their complete homogeneous character,
and \(L_n^{(d)}=T_d h_n^{(d)}-h_{n+1}^{(d)}\) for the Schur
character of shape \((n,1)\). Use \(T_1=h_n^{(1)}=1\),
\(L_n^{(1)}=0\). For a character \(P=T_dT_s\) consider
\[
\begin{aligned}
 Q_{\rm red}&=h_n^{(d)}h_n^{(s)},\qquad N=n,\quad n\ge2,\\
 Q_{\rm blue}&=L_n^{(d)}h_{n+1}^{(s)}
               +h_{n+1}^{(d)}L_n^{(s)},\qquad
                  N=n+1,\quad n\ge3 .
\end{aligned}
\]
These are the characters of the highest weight multiplied by
\(n\), or by \(n+1\) with one subtraction of an attaching simple
root, summed over the choices of attachment. In particular
\(L_n^{(2)}=h_{n-1}^{(2)}\). Inversions of entire alphabets
are allowed to orient an end as the defining weight. The blue
case in the edge proof requires a nonreal root of unity of
order dividing \(n\), so \(n=2\) is excluded.

Retaining a mass \(y\), compare the logarithmic Hessians
\[
                      D^2(yP),\qquad D^2(y^N Q)               \tag{1}
\]
at \(y=1\), including the log \(y\) direction. The allowed
spaces are as follows.

* Keep only the first alphabet with the second frozen at its
  identity for \((d,s)=(2,1),(2,2),(2,3),(2,4),(3,1),
  (3,2),(3,3),(4,2)\).
* Keep both alphabets of \(T_2T_3\) or \(T_2T_4\).
* Use the exterior square on five letters, with the red and
  blue characters of [the E6 outer lemma](E6_ALL_OUTER.md),
  in either orientation.

For precision, number E7 by \(13,34,45,56,67,24\). An active
node \(i\) is free when all its neighbors are active. At another
active node \(j\), call an inactive component private to \(j\)
when no other active vertex attaches to it. The
[checker](tools/check_e7_all_angles.py) reconstructs the 103
mixed supports by the simple-vertex criterion. Here are all
free pointed supports with at least three active nodes and
a neighbor \(j\) of \(i\) with a private component. Write
\(S@i>j\) for the three pieces of data. In this table the
entries give alphabet sizes, except for \(\wedge^2\).

| Private | Shared | Pointed supports |
|---|---|---|
| 4 | 2 | 124@2>4 |
| 2,4 | none | 134@3>4 |
| 3 | 2 | 246@2>4, 2467@2>4 |
| 3 | 3 | 247@2>4 |
| 2,3 | none | 456@5>4, 4567@5>4 |
| 2 | none | 456@5>6, 1456@5>6, 12456@5>6, 13457@3>4, 23457@4>3 |
| \(\wedge^2\mathbb C^5\) | none | 567@6>5 |
| 2 | 2 | 1346@3>4, 1456@5>4, 13467@3>4, 14567@5>4 |
| 2 | 3 | 1347@3>4 |
| 3 | none | 2457@2>4 |

At non-neighbors the list of **private** shapes alone is
\(T_2,T_3,T_2 T_3,T_2 T_4,\wedge^2\mathbb C^5\).
For these later positions the tests apply to the red form on
the private space when previous directions have been eliminated
and their coefficient is a nonzero scalar. They also apply if
an alphabet in a listed tensor is prescribed to stay frozen.
This diagram test by itself asserts no factorization of a
later coefficient. The separate pointed pairs with just two
active nodes are \(13@1>3,\ 24@2>4,\ 67@7>6\), the last using
[the D5 pencil](E7_ALL_BRANCH_SPIN.md).

## 2. Angular moment comparisons

Use the direction \(v_d=(d-1,-1,\ldots,-1)\), writing
\(M_l(f)=D_{v_d}^l f(1)\). The other alphabet stays at its
identity. Put
\[
 \rho_{d,s}=\frac{M_2(Q)}{s d(d-1)},\qquad
 \Delta_{d,s}=M_3(Q)-(d-2)M_2(Q).
\]
Here \(\rho_{d,s}\) is the eigenvalue of the second form in
(1) relative to the first on this component at the identity.
It is positive by nontriviality of the representations.
The base ratio \(M_3(P)/M_2(P)\) is \(d-2\).

For \(d\ge3\) in the list, \(\Delta_{d,s}\ne0\). In red it is
\[
                    \binom{n+s-1}{s-1}
          \frac{(n-1)n(n+1)\cdots(n+d)}{c_d},
                         \qquad c_3=10,\quad c_4=15.
\]
In blue divide by \(f=n(n+1)(n+2)(n+3)\).

| \(d,s\) | \(\Delta_{d,s}/f\) |
|---|---|
| \(3,1\) | \((2n-7)/10\) |
| \(3,2\) | \((n-2)(3n+7)/10\) |
| \(3,3\) | \((n+2)(4n^2+7n-21)/20\) |
| \(4,2\) | \(2(n+4)(2n^2+n-9)/15\) |

In particular the single blue \(T_3\) comparison is nonzero
even at \(n=3\), where its sign is negative. For the two fully
private products the two angular eigenvalues are distinct.
Dividing \(\rho_{2,d}-\rho_{d,2}\) by \(g=n(n-1)(n+1)(n+2)\)
gives

| \(d\) | Red | Blue |
|---|---|---|
| 3 | \((n+1)/144\) | \((n+4)/48\) |
| 4 | \((n+1)(n+3)/360\) | \((n+3)(n+4)/90\) |

For the exterior square on five letters, \(M_3(P)/M_2(P)=1\).
The [E6 moment formulas](E6_ALL_OUTER.md), §1, give the
\(Q\) ratios \((2n+5)/7\) in red and
\(6(n+1)(n+6)/(7(3n+13))\) in blue. Both exceed one in the
specified ranges. The attachment for 567 is the third node
of the chain \(1,3,4,2\) when counted from 1, giving the dual
of the exterior square. Inversion transports both forms
simultaneously. The same chain occurs on 56 and 57, so the
test applies to this factor there whenever this angular space
is reached separately.

## 3. No eigenvector of zero mass

The assertion about (1) can be checked over real positive
angular arguments. Both full forms are positive definite near
the identity since the supports span, and the mass row has
no mixed term at identity by Weyl symmetry. A putative
eigenvector of zero mass must first be an eigenvector of
the **pure angular** pencil and then satisfy the omitted mass
row. Thus no separation of mass and angular eigenvalues at
identity is needed.

Perturb all retained angular logarithms by \(\epsilon\xi\)
with distinct real entries and trace zero in each alphabet.
A limiting unit angular eigenvector is in a single component
by the comparisons of §2. For component dimension at least
two, the first variation on that eigenspace is a nonzero
multiple of
\[
           \operatorname{diag}(\xi_j)\big|_{\sum u_j=0}
\]
as a compressed form. Indeed the invariant cubic on the
trace-zero space is proportional to the sum of cubes, and §2
shows that the two normalized cubics differ. There are no
mixed cubic terms between components by absence of invariant
linear forms. Hence the limiting vector \(v\) is an eigenvector
of this compression, by projecting the first-order equation
to the original eigenspace. Eigenvalue shifts are \(O(\epsilon)\)
by the Rayleigh quotient, so one may take convergent
subsequences of the scaled shifts. Necessarily
\(\xi^t v\ne0\), since otherwise \(v\) would be an ordinary
coordinate eigenvector of a diagonal with distinct entries,
contradicting trace zero. This pairing is also nonzero on a
one-dimensional component.

Let \(\rho\) be the limiting angular ratio. The omitted mass
row of \(D^2(y^N Q)-zD^2(yP)\) divided by \(\epsilon\) on the
candidate vector tends to
\[
                    (N-1)\rho\, (D^2P)(\xi,v)\ne0.
\]
The mixed row was zero at the identity, so no derivative of
the vector or eigenvalue enters. This contradiction proves
the required assertion for general arguments. More explicitly,
the existence of such a projective eigenvector is closed on
the open of invertibility of the first form. A real symmetric
pencil with positive first form is diagonalizable, so failure
of simple spectrum there would also give a zero-mass
eigenvector. Equivalently the mass functional is cyclic for
the relative endomorphism at generic arguments. When testing
a larger space with required zero coordinates on every shared
direction, restricting to the mass and private rows first and
specializing shared angles to identity is therefore sufficient.

On retaining one component the angular minor itself has simple
spectrum, by the same compressed diagonal perturbation. Indeed
a repeated compressed eigenvalue would allow an eigenvector
orthogonal to \(\xi\). It has no eigenvalue in common with
the full mass-plus-component pencil. At a simple angular zero
the bordered determinant is a nonzero scalar times the square
of the mass-row pairing with its kernel. Vanishing would give
a zero-mass eigenvector. This verifies the coprimeness input
to [the multiple-position argument](E7_ALL_PENCILS.md), §4.

## 4. No terminal angular factor for the two tensors

Take \(P=T_2T_d\), \(d=3,4\). Suppose a monic positive-degree
factor of
\[
                       \det(zD^2P-D^2Q)
\]
exists in the angular variables alone, allowing inversion of
\(T_2\). The Hessians here omit the mass direction. The identity
is in the open and the leading coefficient is a unit there.
At the identity a factor selects the simple \(T_2\) eigenvalue
or some of the \(T_d\) eigenvalues.

If it selects the simple eigenvalue, hold the first alphabet
at identity and vary the second. By symmetry the root is
the ratio of the first-alphabet second moments, a rational
function whose denominator is \(2T_d\). In red the numerator
is a positive multiple of \(h_n^{(d)}\). In blue its residue
modulo \(T_d\) is a nonzero multiple of \(h_{n+1}^{(d)}\),
because the two coefficients from \(h_{n-1}^{(2)}\) and
\(h_{n+1}^{(2)}\) have distinct second moments
\(k(k+1)(k+2)/3\). No \(h_j^{(d)}\) for \(j\ge2\) vanishes
identically at \(T_d=0\). Indeed use the coefficient of \(u^j\)
in \(1/(1+e_2u^2-e_3u^3+e_4u^4)\), omitting \(e_4\) in
dimension three and setting the last elementary function
to one. For even \(j\) take the largest possible power of
\(e_2\), and for odd \(j\) use one \(e_3\) and otherwise
\(e_2\). The free elementary coordinates can take any values
by taking the roots of the corresponding monic polynomial.
The rational root therefore has a pole on this slice. Since
the selected root is simple at identity, the monic equation
holds on this rational root by continuation, a contradiction.

If the factor selects any of the \(T_d\) eigenvalues there,
it selects them all. Indeed the tangent determinant at that
eigenvalue is, up to units, the determinant of the compression
of \(\operatorname{diag}(\delta+\gamma\xi_j)\) to the trace-zero
space, with \(\delta\) the spectral displacement. The cubic
test of §2 gives \(\gamma\ne0\). The independent coordinates
\(u_j=\delta+\gamma\xi_j\) give the irreducible elementary
function \(e_{d-1}(u)\), linear in the last letter with
coprime coefficients. This precludes a split between factors
both vanishing there.

Hold \(T_2\) at identity and put the other letters on
\((b^{d-1},b^{-1},\ldots,b^{-1})\), \(y=b^d\). The radial
line splits off by symmetry. Its root is a ratio of radial
second derivatives, selected by the same argument, now
because the complementary factor is a unit at the limiting
eigenvalue. The denominator equals
\(2b^{-1}(d-1)((d-1)y+1)\). At \(y=-1/(d-1)\) the numerator
times \(b^N\) has the form \(c(F+y^n G)\) in the following table.

| \(d\), color | \(c\) | \(F\) | \(G\) |
|---|---|---|---|
| 3 red | \(2(n+1)^2(n+3)/9\) | \(3n-2\) | \(2\) |
| 3 blue | \((n+1)(n+2)/9\) | \(9n^2+45n-10\) | \(6n+10\) |
| 4 red | \(3(n+1)(n+2)(n+4)/64\) | \(8n^2-4n-3\) | \(3\) |
| 4 blue | \(1/32\) | \(32n^5+312n^4+896n^3+753n^2-136n-165\) | \(3(4n^3+29n^2+68n+55)\) |

In each row \(c>0,\ F>G>0\), as seen by expansion in \(n-2\).
This is another pole where \(T_2\) is a unit. The argument
also works on a finite angular torus cover. Near identity the
log coordinate map is invertible, and the restricted rational
branches pull back on the connected preimage through the
identity, which still surjects onto the indicated subtorus.
Each pole persists on that cover.

For a lone \(T_3\) the same tangent and radial argument applies
with \(s=1\). The denominator is \(2b^{-1}(2y+1)\), and
\(T_3=b^{-1}(2+y)\) is a unit at \(y=-1/2\).
The numerator times \(b^N\) at that point equals
\[
 \begin{cases}
  2(n+1)(n+3)(3n-2+2y^n)/9 &\text{red},\\
  (3n^3+28n^2+27n-10+2(2n+1)(2n+5)y^n)/9 &\text{blue}.
 \end{cases}
\]
The first is nonzero for \(n\ge2\), the second for \(n\ge3\),
by the same constant-versus-oscillating term comparison. The
nonzero cubic difference at \(n=3\) in blue is important here.

For \(P=\wedge^2\mathbb C^5\) the no-monic-factor assertion
is exactly [the E6 angular proposition](E6_ALL_OUTER.md),
including after inverting \(P\). It is independent of the
ambient edge once the two character layers in §1 are identified.

## 5. Verification for unbounded labels

Set \(H_{s,j}=\binom{j+s-1}{s-1}\) and
\(h_j=h_j(y,1^{d-1})\). On the radial line used in §4,
\(b^N Q\) with the second alphabet at identity is
\[
 \begin{cases}
 H_{s,n} h_n &\text{red},\\
 H_{s,n+1}(d-1+y)h_n+
       (s H_{s,n}-2H_{s,n+1}) h_{n+1} &\text{blue}.
 \end{cases}
\]
Apply \((dy\,\partial_y-N)^l\) for moment \(l\).
At one, \(h_j^{(k)}(1)=k!\binom{j+d-1}{d-1+k}\), so the
moments in §2 are polynomials of degree at most
\(s+d-2+l\le7\) in each of the cases tabulated. For §4 with
\(s=1,2\) use partial fractions of
\(((1-yu)(1-u)^{d-1})^{-1}\) at \(y\ne0,1\). This writes
\(h_j\) as a polynomial in \(j\) of degree \(d-2\) plus a
rational function of \(y\) times \(y^j\). Two derivatives and
the linear coefficients in \(n\) give
\(F_0(n)+y^n G_0(n)\) with degrees at most five. Consequently
\((E-1)^6(E-y)^6\) in the forward shift kills the difference
from each proposed pole formula. The first twelve values prove
every row. The checker uses the direct monomial expansion of
the complete symmetric functions.

```sh
python -B tools/check_e7_all_angles.py
```

For the exterior square, the [existing independent checks](tools/check_e6_all_outer.py)
use both Jacobi–Trudi and branching. The argument here does
not exclude a terminal factor of a lone \(T_2\) or claim
a pole test after inverting all angular functions.
