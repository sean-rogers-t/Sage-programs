# E7 normalized dual – forest certificates and a second proof at \(13\)

This audit of [the normalized dual theorem](E7_ALL_DUAL.md)
uses a separate search among rooted forests. The last two
supports are handled by explicit limiting stationary equations.
In particular the proof at \(13\) below uses the two pairs of
tied letters of \(e_2\) in place of the analysis at uniform
angular letters.

The statement is that for every mixed support there is **no
affine line through a general point** of the normalized dual
hypersurface. We use the unique leading prime carrying nonconical
folds from [the vertex argument](E7_ALL_VERTEX.md). The other
steps below are project deductions. The finite identities can be
reproduced with [the checker](tools/check_e7_all_dual_review.py).

## 1. Critical inverses and line germs in a limit

Put \(U=\sum_{\gamma\in\Gamma}x^\gamma\) for the first layer,
\(M=D^2 U\) in log coordinates, \(v=M^{-1}\lambda\) at regular
\(M\), and impose \(\lambda(v)=0\). On the chosen radial level
the normalization \(v\cdot DU=\ell(\lambda)\) follows by applying
the active height \(\ell\) to \(Mv=\lambda\).

Take a root basis \(\gamma_i\) from \(\Gamma\), put
\(\gamma=\sum m_i\gamma_i\), \(\lambda=\sum A_i\gamma_i\),
and let \(b_i\) be costs. Substitute
\(x^{\gamma_i}=\epsilon^{b_i}X_i,\ \gamma_i(v)=\epsilon^{-b_i}L_i\).
Then the equations \(Mv=\lambda\) are the log derivatives in
\(X\) of the following function, set to zero,
\[
     \sum_{\gamma\in\Gamma} X^m\sum_{i:m_i\ne0}
            m_i\epsilon^{m\cdot b-b_i} L_i-\sum_i A_i\log X_i.
\]
All exponents of \(\epsilon\) will be nonnegative. At the limit
put \(T=\{i:b_i=\max b\}\), so the hyperplane condition is
\(\sum_T A_i L_i=0\). All labels and coefficients \(A_i\)
refer to the original fixed weight.

We check the geometric specialization explicitly. Suppose that
near a general limiting \(L\) on this hyperplane the stationary
equations can be solved simply in both directions, for \(X\)
given \(L\) and for \(L\) given \(X\). Then the same holds at
small nonzero \(\epsilon\). One can correct one \(L_i\) for
\(i\in T\) to impose \(\lambda(v)=0\) exactly. The resulting
map between unrestricted \(X,L\) is a local analytic isomorphism.
At a simple fold this puts an open of the hyperplane on the
selected critical prime. In our tests the simple-fold check is
\[
           \epsilon^{2\max b}
             \sum_{\gamma\in\Gamma}x^\gamma\gamma(v)^3
                 \ \longrightarrow\ \sum_{i\in T} A_iL_i^2
                    \ne0 .
\]
Indeed the sum is the negative derivative of
\(\lambda^t M^{-1}\lambda\) along \(v\). For the strict costs
of §2 only basis terms contribute. In §§3–4 all surviving
nonbasis terms at the top cost use a single top \(L_j\)
with coefficient one. They group with \(X_jL_j\) to give
mass \(A_j\) by the stationary equations there. The displayed
quadratic is generically nonzero on the top hyperplane for
three or more nonzero coefficients by rank. For a pair this
uses \(A_i+A_j\ne0\). The fold is nonconical by the nonzero
normalization, so the prime identification applies.

If a family of lines covers one selected dual component at a
fixed radial level, scaling the active letters transports it
to general points of the unrestricted prime. This uses the
positive scaling exponent of the radial monomial and the
homogeneity of the prime, as in §1 of the normalized dual theorem.
At a general point the inverse in the preceding paragraph
parametrizes a neighborhood on the radial slice. Its image in
the \(L\)-hyperplane is smooth of dimension five. It coincides
as a germ with the corresponding normalized dual at a smooth
general image point, since both have that dimension. Thus a
line through this point lifts near its origin on **this**
implicit inverse. A choice of a different distant sheet is
irrelevant. We do not assume a global lift.

Take general starting points converging to the chosen scaled
limit, which is possible by the local isomorphism just checked.
Normalize a direction vector of each line to norm one in the
\(L\)-coordinates and pass to a convergent subsequence. The
implicit inverse is holomorphic on a common smaller polydisc,
also in \(\epsilon\). Consequently the constancy of
\(\prod X_i^{A_i}\) passes to the limiting **nonconstant**
affine \(L(t)\) as a germ. One may use logarithms near the
starting point or clear denominators. The level may change
between lines. Only its constancy on each line is used.

## 2. The 101 strict certificates

Let \(S\) be the support. Give each inactive node a parent
toward an active node. In a tree it suffices to avoid mutual
parent choices. The path from node \(j\) to its active root,
including both ends, gives the basis element \(\gamma_j\) by
summing the simple roots on that path. These seven roots are
unimodular by a triangular ordering. Equivalently, if
\(\lambda=\sum a_i\alpha_i\), then
\(A_j=a_j-\sum_{k:\,\text{parent}(k)=j}a_k\).
We check the root condition and the coefficient rows directly
with the Cartan matrix.

The search uses only costs \(0,1,2\) on these **path basis**
elements. For every nonbasis term require
\(m\cdot b>b_i\) whenever \(m_i\ne0\). Then \(X_i=A_i/L_i\)
at the limit, with all \(A_i\ne0\). This gives both derivative
tests in §1. For each subset compute the sum of the \(2A_i\)
as a linear form in the positive Dynkin labels. Retain as a
possible zero exactly the zero forms and the forms having
coefficients of both signs. Require that every nonempty
possible zero meets \(T\) in a nonempty proper subset, and
that no two possible zeros are disjoint. There must be at
least two indices in \(T\).

Indeed along the limiting line the product
\(\prod L_i^{A_i}\) is locally constant. Taking a log derivative,
each group of equal nonzero logarithmic slopes has zero total
coefficient by residues. There can therefore be only one
such group. Differentiating the top hyperplane equation then
forces a proper nonempty subsum of \(\sum_T A_i L_i\) to
vanish at the general starting point. The top hyperplane
alone would not suffice if two disjoint groups were possible.

Generating the roots by simple reflections and checking all
nonbasis terms gives 101 strict certificates. The checker
finds 69 with maximum cost one and 32 more with maximum cost
two. Its selected tie sizes \(2,3,4,5,6\) occur respectively
25, 34, 24, 13 and 5 times. The two cases below allow equalities
in the nonbasis cost test. We number their displayed basis
elements from zero through six.

## 3. Support \(16\)

Use the simple-coordinate strings
\[
  (0000010,0000011,0000110,0001110,0101110,0011110,1000000)
\]
with costs \((0,0,2,3,4,4,4)\). Write \(a=a_1,\ b=a_6\),
so \(a<b<2a\). The coefficients are
\[
 (A_0,\ldots,A_6)=
 (-(a+b)/2,\ b/2,\ -a/2,\ -a/2,\ (a+b)/2,\ a+b/2,\ a).
\]
Exactly four extra terms survive, \((X_1/X_0)X_jL_j\) for
\(2\le j\le5\). In particular the tied low costs do not
introduce a second occurrence of \(L_0\) or \(L_1\).

Put \(\theta=X_1/X_0,\ k=L_1/L_0,\ \rho=A_0+A_1=-a/2\),
\(B=A_1=b/2,\ D=\sum_{2\le j\le5}A_j=a/2+b\).
Stationarity in the coordinates \(X_0,\theta,X_2,\ldots,X_6\)
gives
\[
 X_0 L_0(1+k\theta)=\rho,\quad
 (1+\theta)X_jL_j=A_j\ (2\le j\le5),\quad X_6L_6=A_6,
 \qquad
 \rho\frac{k\theta}{1+k\theta}
             +D\frac{\theta}{1+\theta}=B .
\]
These determine \(L\) simply at general \(X\). Conversely,
\[
             k=\frac{B+(B-D)\theta}
                     {\theta(\rho-B+(\rho-B+D)\theta)}
\]
has degree two since \(\rho-B+D=b/2\) and the resultant is
\(B\rho D\ne0\). Thus a general \(k\) has simple preimages and
the inverse is also simple. The top hyperplane involves only
\(L_4,L_5,L_6\), leaving \(k\) general.

On the line take the logarithmic derivative of the radial
product. Terms in \(d\theta\) cancel by stationarity, leaving
\[
  0=\rho\,d\log L_0+\sum_{j=2}^6 A_j\,d\log L_j
                  +\rho\frac{k\theta}{1+k\theta}\,d\log k .
\]
A nonconstant \(k\) would be fractional linear, and the identity
would give \(\theta\) rational in \(k\). This contradicts the
degree of \(k(\theta)\) by multiplication of degrees. Thus
\(L_0,L_1\) have the same slope. In the resulting list
\((\rho,A_2,\ldots,A_6)\) the only possible zero subsets
consist of \(A_6\) with two of the three negative entries.
Indeed \(A_4\) is strictly between \(a\) and \(3a/2\), while
\(A_5>3a/2\). Each such subset meets the top in index 6 alone
and they cannot be disjoint, finishing this case by §2.

## 4. Support \(13\) by two pairs of tied letters

Use \(a=a_1,\ c=a_3/3,\ \mu=a/c\), so \(3/2<\mu<2\).
The private A5 contributes \(e_2\) on six letters. Give them
costs \((0,0,1,1,2,2)\) and the isolated parent cost two.
In the order \(12,13,23,14,15,16\) for the first six terms,
followed by the isolated parent, the simple-coordinate basis is
\[
       (0010000,0011000,0111000,0011100,0011110,0011111,1000000).
\]
It has coefficients \((-c,-c,2c,c,c,c,a)\) and costs
\((0,1,1,1,2,2,2)\). Write the scaled \(L\) entries as
\[
                    (R,A,A+D,B,E,F,G).
\]
Thus \(E+F+\mu G=0\) at the limit, with \(A,B,D\) unrestricted.
For clarity write \(X_{ij}\) for the six corresponding pair
monomials and \(X_*\) for the last one. With
\(\theta=X_{23}/X_{13}\), the extra terms in the limiting
stationary function are precisely
\[
                 \theta X_{14}(B+D)+\theta X_{15}E+\theta X_{16}F.
\]
These are the terms from \(24,25,26\). Put
\(r=\theta/(1+\theta)\), \(T_j=(1+\theta)X_{1j}\) for
\(3\le j\le6\). The polynomial part of the limiting stationary
function is
\[
       R X_{12}+(A+rD)T_3+(B+rD)T_4+ET_5+FT_6+G X_*,
\]
and the radial product is
\[
               X_{12}^{-c}\,[r(1-r)]^{2c}
                          (T_3T_4T_5T_6)^c X_*^a .
\]
Hence \(R X_{12}=-c,\ GX_*=a\), and each \(T_j\) times its
coefficient is \(c\). The remaining equation and the constant
level on a line take the form
\[
 Q(r)=\frac{(A+rD)(B+rD)}{r^2(1-r)^2},
 \qquad \partial_r Q=0,\qquad
 Q(r)=\mathrm{const}\cdot\frac{R}{EFG^\mu}.                  \tag{1}
\]
Here \(\partial_r\) holds the other variables fixed.

At a good stationary root the inverse is simple. Indeed the
cleared stationary polynomial is
\[
  2D^2r^3+3D(A+B)r^2+(4AB-D(A+B))r-2AB.
\]
For \((A,B,D)=(1,2,1)\) its three simple roots lie in
\((-3.671,-3.670),(-1.262,-1.261),(0.431,0.432)\).
The checker verifies disjoint positive intervals for the
**absolute values** of \(Q\) on those three intervals by
rational endpoint bounds. In particular at a general starting
point, for any fixed positive integer \(m\), the three values
of \(Q^m\) are nonzero and pairwise distinct. For the opposite
derivative test, the equation
\(D(T_3+T_4)=2c(1/r-1/(1-r))\) determines \(D\) at fixed
\(X\), and all the other \(L\) entries follow linearly.
Here \(T_3+T_4\ne0\) generically since the displayed example
avoids \(r=1/2\) and \(D=0\).

Now suppose \(R,A,B,D,E,F,G\) are affine functions of a line
parameter \(t\), through a general starting point. The root
\(r(t)\) is rational. In fact take \(m\) clearing \(\mu\).
By (1), \(Q^m\) is rational, so every conjugate of \(r\) over
\(\mathbb C(t)\) would have the same \(Q^m\). The distinctness
at the starting point excludes any other conjugate. Thus
\(G^\mu\) is rational too. Since \(\mu\) is nonintegral,
\(G\) must be constant by the order at a simple zero. The
top equation now gives \(E'+F'=0\).

At a finite pole of \(r\) the left side of (1) would have
a zero of order at least two, whereas \(R/(EF)\) has zero
order at most one. Thus \(r\) is polynomial. Suppose it is
nonconstant. If \(D\) were nonconstant, the cubic term would
strictly dominate the other terms of the stationary polynomial
at infinity. With \(D\) a nonzero constant the same comparison
forces \(\deg r=1\). In (1) each numerator factor of \(Q\)
is now affine. The right side at infinity has order at most
two, so **both** factors have degree one. The stationary
polynomial at \(r=0,1\) requires one factor to vanish at each.
Up to interchange the factors are \(M r\) and \(N(1-r)\).
The partial derivative equation becomes
\[
                   \frac{D}{Mr}+\frac{D}{N(1-r)}
                         =\frac2r-\frac2{1-r}.
\]
It forces \(M=D/2,\ N=-D/2\), so \(A-B=\pm D/2\)
identically, impossible at a general starting point.

Finally suppose \(r\) is constant. The left side of (1) is
polynomial in \(t\). Since \(E,F\) are both constant or both
nonconstant, the right side requires both constant. At least
one of \(P=A+rD,\ S=B+rD\) is constant by degree. Now
\[
              D(P+S)=\left(2/r-2/(1-r)\right)PS .
\]
The factor in parentheses is a nonzero constant. If just one
of \(P,S\) varied, evaluating at \(P+S=0\) would be impossible.
So both are constant, and then \(D,A,B,R\) are also constant.
This contradicts the nonzero limiting direction in §1.

## Scope and reproduction

~~~sh
python -B tools/check_e7_all_dual_review.py
~~~

The argument covers all 103 mixed supports, with arbitrary
positive labels on each. It rules out covering affine lines
in the specified normalized dual, leaving special lines and
the full local branch problem separate.
