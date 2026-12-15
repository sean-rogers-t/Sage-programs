# A flat logarithmic jet at a positive displacement scale

This is a project deduction using the algebra of
[the weighted sign identity](A_WALL_JET.md), especially
§§3 and 8 there. We use an ordinary Schur polynomial
\(f=s_\mu\) in \(l\) letters, allowing a common monomial
power and any nonzero constant scalar. This includes a
type A irreducible divided by its trace scalar. We work
on diagonal letters before passing to the trace-zero
space. On a real effective torus it suffices to have real
letter ratios after common scaling. In computations we
absorb an integral power of the product into all parts
of \(\mu\), so negative parts are allowed. A common
power depending only on the product can instead be
removed on the sum-zero subspace.

## 1. Statement

Let the coefficient field be real closed, and work over
real Puiseux series in \(\epsilon\) with order \(\nu\).
For nonzero letters \(t_i\) in this field, rational \(b>0\)
and rational \(q\), suppose the formal series
\[
            g(X)=\epsilon^{-q} f(t_i\exp(\epsilon^b X_i))
\]
is coefficientwise integral, with reduction \(P(X)\).
No condition is imposed on the relative orders of the
letters. The reduction is a polynomial because the
support is finite and every derivative introduces a
factor \(\epsilon^b\). Throughout this note derivatives
in \(X\) are **ordinary additive derivatives**.

**Proposition.** If
\[
 P(0)\ne0,\qquad
 \partial^2\log P(0)=\partial^3\log P(0)=0,                     \tag{1}
\]
then \(\nabla P(0)=0\). Equivalently a nonzero value
with nonzero gradient cannot locally agree through degree
three with a scalar times the exponential of a linear
form. It suffices to impose (1) for the derivative tensors
on the sum-zero subspace, since diagonal translation
acts trivially on \(P\) by homogeneity and \(b>0\).
One can also translate to any fixed real point of \(P\)
by changing the \(t_i\) by factors \(\exp(\epsilon^b X_i^*)\).

This excludes a particular positive-scale initial form
when a comparison forces both the full logarithmic
flatness and the nonzero first derivative. For example,
if a scalar \(a\ne0\) and covector \(\lambda\ne0\)
give \(P(0)=a,\ \nabla P(0)=\lambda\), then one cannot
have simultaneously
\[
            \partial^2P(0)=\lambda^{\otimes2}/a,\qquad
            \partial^3P(0)=\lambda^{\otimes3}/a^2 .
\]
This proposition alone gives no conclusion at \(P(0)=0\),
or about terms of degree four and higher at a stationary
point. Section 6 gives a separate inequality valid even
at zero value. We do not assert that angular comparison
alone implies (1). A prefactor depending on \(X\) with
nonzero first
log derivative in the reduction would change the tested
gradient. Common powers with fixed exponent have zero
such derivative here.

## 2. Two successive specializations

Partition the indices by
\(i\sim j\) if \(t_i/t_j=1+O(\epsilon^b)\).
In each class choose a representative \(*\) and set
\[
        x_i=\operatorname{res}_\epsilon
                 \epsilon^{-b}\log(t_i/t_*).
\]
We group equal \(x_i\) within the same class into
one node. Write \(u_i=(\partial_i\log P)(0)\) on
individual indices. Equal nodes have equal \(u_i\).
In fact interchanging their letters acts on the arguments
\(X\) by interchanging the two slots and translating
them by opposite quantities of positive \(\epsilon\)-order,
since \(\epsilon^{-b}\log(t_i/t_j)\) has positive order.
The reduced polynomial is invariant under this swap.
Integrality and increasing orders in high degree justify
substitution into the power series.

Introduce a second parameter \(\eta\) and pairwise
distinct real constants \(c_i\). Evaluate at
\(X_i=\eta c_i\), so that \(s_i=t_i\exp(\epsilon^b\eta c_i)\)
are distinct. Take \(\epsilon\)-residues first, with
coefficient field extended by Laurent series in \(\eta\).
Use bars for this residue. Only then take orders or
values at \(\eta=0\). Write \(p_a=\mu_{l+1-a}+a-1\),
\(M_{ai}=s_i^{p_a}\), and use superscript \(0\) for
\(p_a^0=a-1\). Put
\[
  B=\epsilon^b M^{-1}\operatorname{diag}(p_a) M,\quad
  b_i=B_{ii},\quad W_{ij}=B_{ij}B_{ji}\quad(i\ne j).
\]
All matrix expressions are defined since \(g(\eta c)\)
is a unit. The notation \(b_i\) is distinct from the
displacement exponent \(b\). Although entries of \(B\)
need not be integral, the following formulas control
all products used below.

For \(i\ne j\) put
\(r_{ij}^\epsilon=\epsilon^b(s_i+s_j)/(s_i-s_j)\).
The Vandermonde formulas give
\[
 \begin{aligned}
 b_i^0&=\tfrac12\big((l-1)\epsilon^b+\sum_{j\ne i}r_{ij}^\epsilon\big),\\
 W_{ij}^0&=-\epsilon^{2b}s_i s_j/(s_i-s_j)^2
          =\tfrac14\big(\epsilon^{2b}-(r_{ij}^\epsilon)^2\big),\\
 \frac{B^0_{jk}B^0_{ki}}{B^0_{ji}}
       &=\tfrac12(r_{ik}^\epsilon-r_{jk}^\epsilon)
                               \qquad(i,j,k\text{ distinct}).
 \end{aligned}
\]
Thus \(b_i^0,W_{ij}^0,r_{ij}^\epsilon\) are integral
in \(\epsilon\), and
\[
      \bar r_{ij}=
      \begin{cases}
        2/(x_i-x_j+\eta(c_i-c_j))& i\sim j,\\
        0& i\not\sim j .
      \end{cases}                                               \tag{2}
\]
Here \(\bar r_{ij}\) denotes the residue of \(r_{ij}^\epsilon\).
For \(i\sim j\) expand the ratio of letters near one.
Otherwise the pole order of the unscaled ratio
\((s_i+s_j)/(s_i-s_j)\) is strictly less than \(b\).

From logarithmic derivatives of the alternant quotient,
\[
 b_i-b_i^0=\partial_i\log g,\qquad
 W_{ij}-W_{ij}^0=-\partial_i\partial_j\log g.
\]
Using (1) therefore gives
\[
 \bar b_i-\bar b_i^0=u_i+O(\eta^3),\qquad
 \bar W_{ij}-\bar W_{ij}^0=O(\eta^2),\qquad
 \overline{\partial_k(W_{ij}-W_{ij}^0)}=O(\eta)                 \tag{3}
\]
for all \(k\), including \(i,j\). Derivatives are taken
before evaluation at \(X=\eta c\).

## 3. The mixed terms

For distinct indices use the two triangle products
\[
 Z=B_{ij}B_{jk}B_{ki},\qquad Z'=B_{ji}B_{ik}B_{kj}.
\]
The scaled derivative formula
\(\partial_i B=B^2 E_{ii}-B E_{ii}B\), with \(E_{ii}\)
the coordinate projector, yields
\[
          Z+Z'=-\partial_k W_{ij},\qquad
          ZZ'=W_{ij}W_{jk}W_{ki}.
\]
The reference sum is identically zero. Thus both
products \(Z,Z'\) are integral in \(\epsilon\) by the
monic quadratic with this sum and product, and
\(\bar Z+\bar Z'=O(\eta)\).

**Different classes.** If the three indices do not
all lie in a common class, at least two of the three
\(\bar W\)'s are \(O(\eta^2)\) by (2)–(3). Even if
the remaining pair is in a common class and at the
same node, its pole is at worst order two in \(\eta\).
Hence \(\bar Z\bar Z'=O(\eta^2)\) and
\[
                         \bar Z,\bar Z'=O(\eta).
\]
Indeed dividing the two roots by \(\eta\) leaves both
sum and product integral in \(\eta\). This handles the
case of one same-class pair without estimating any
individual off-diagonal matrix entry.

**Common class, three distinct nodes.** Now
\(\bar W_{ij}^0,\bar W_{jk}^0,\bar W_{ki}^0\)
are units at \(\eta=0\), hence so are the two reference
triangle products. By (3) and the sum and product
identities, at \(\eta=0\) the actual triangle products
are the two reference values in either order. Thus
\[
   \bar Z(0)=\sigma_{ijk}\bar Z^0(0),\qquad
   \bar Z'(0)=\sigma_{ijk}\overline{(Z')^0}(0),\qquad
                        \sigma_{ijk}\in\{1,-1\}.
\]
The sign is independent of the ordering of the three
individual indices. We need no compatibility among
different choices of copies of the same nodes.

**Common class, exactly two nodes.** The two reference
triangle products have simple poles in \(\eta\), since
precisely one reference pair product has a double pole.
The two ratios of actual to reference triangle products
have product \(1+O(\eta^2)\) by (3), and difference
\(O(\eta^2)\) by the triangle sums and the simple poles.
In this case both ratios have initial \(+1\).
To justify the sign use Cramer's rule before taking
residues. The off-diagonal ratio \(B_{ij}/B^0_{ij}\)
is \(f(s_1,\ldots,s_{i-1},s_j,s_{i+1},\ldots,s_l)/f(s)\)
by the column replacement calculation in §1 of the
weighted sign note. For slots in the
same class the numerator after scaling is the evaluation
of \(g\) with
\[
                    X_i=\eta c_j+\epsilon^{-b}\log(t_j/t_i)
\]
and all other \(X_h=\eta c_h\). This substitution is
integral for the same reason as in §2.
Consequently the residue of the ratio at \(\eta=0\)
depends only on the nodes of \(i,j\) by permutation
symmetry of \(P\) within nodes. It equals one when
the two coincide, and is reciprocal on exchanging them
by (3) when they differ. The ratios on the oriented
triangles therefore have initial \(+1\). Their product
and difference estimates imply each is \(1+O(\eta^2)\).
In particular
\[
                         \bar Z-\bar Z^0=O(\eta).
\]
Triples within a single node will not enter the argument.

## 4. The rational sign equations and trace

Fix two different nodes in the same class and take one
copy \(i,j\) of each. Write
\(r_{ij}=2/(x_i-x_j)\) on such pairs. The derivative
formula gives
\[
  \frac{\partial_i W_{ij}}{W_{ij}}
       =b_j-b_i+\sum_{k\ne i,j}
                       \frac{B_{ij}B_{jk}B_{ki}}{W_{ij}} .
\]
Subtract the reference identity, take \(\epsilon\)-residues
and then set \(\eta=0\). The difference on the left
vanishes by (3) and boundedness of the reference
derivative, which also follows directly from
\(\partial_i W_{ij}^0=-r_{ij}^\epsilon W_{ij}^0\).
In the sum, different classes contribute zero by §3.
Two-node triangles contribute zero as well, since the
pair denominator is a unit and its actual and reference
values differ by \(O(\eta^2)\), whereas the triangle
has at worst a simple pole. Three-node triangles give
the signed reference ratios using §2. Thus
\[
       u_j-u_i=
       \sum_{\substack{k\sim i,\ x_k\ne x_i,x_j\\
                         \sigma_{ijk}=-1}}(r_{ik}-r_{jk}).      \tag{4}
\]
The sum is over individual copies.

The trace of \(B^2-(B^0)^2\) is
\(\epsilon^{2b}\sum_a(p_a^2-(a-1)^2)\), with zero
residue. Expand it in diagonal squares and pair products.
The latter cancel in the limit by (3). Using (2) and (3)
on the diagonal terms, we obtain
\[
          0=\sum_i u_i^2+
             \sum_{\substack{i<j,\ i\sim j\\x_i\ne x_j}}
                              (u_i-u_j)r_{ij} .                \tag{5}
\]
The simple poles for coinciding nodes vanish on
pairing with the difference of log gradients because
their \(u_i\)'s coincide. Distinct classes contribute
no mixed term by (2).

Insert (4) into the second sum of (5). Each negative
triple contributes
\(2(r_{ij}r_{jk}+r_{jk}r_{ki}+r_{ki}r_{ij})=0\),
the cyclic identity for \(r_{ij}=2/(x_i-x_j)\).
Consequently \(\sum_i u_i^2=0\), proving the assertion
over a real closed field. The vanishing of this cyclic
factor is the difference from the unscaled Schur
calculation, where it equals \(-1\) before the factor
of two.

## 5. Short proof by differentiating the trace

There is a second proof that avoids triangle products
entirely. Retain only §§1–2, and set
\(U_i(\eta)=(\partial_i\log P)(\eta c)\).
Expand \(\operatorname{tr}(B^2-(B^0)^2)\) and take just
the \(\epsilon\)-residue, keeping \(\eta\). From (2)–(3)
we get
\[
    0=\sum_i U_i(\eta)^2
        +\sum_{i<j,\ i\sim j}
                 (U_i(\eta)-U_j(\eta))\bar r_{ij}
        +O(\eta^2) .
\]
Indeed the off-diagonal pair products contribute
\(O(\eta^2)\), while twice the reference diagonal is
the row sum of (2) in the residue. Because
\(U_i(\eta)=u_i+O(\eta^3)\), the pairs with \(x_i=x_j\)
in a common class also contribute only \(O(\eta^2)\).
The linear coefficient now gives
\[
           0=\sum_{\substack{i<j,\ i\sim j\\x_i\ne x_j}}
                  \frac{(u_i-u_j)(c_i-c_j)}{(x_i-x_j)^2} .
\]
This holds for arbitrary pairwise distinct \(c_i\), so
the linear identity holds also for \(c_i=u_i\).
Each term then is nonnegative, forcing \(u_i=u_j\)
throughout each class. The constant coefficient reduces
to \(\sum u_i^2=0\), proving the proposition.

This shortcut uses the positive square denominators at
positive scale. In the unscaled Schur setting the
corresponding weights have a factor \(t_i t_j\), which
can be negative for real letters of opposite signs.

## 6. Proportional tensors with arbitrary value

The same trace method also gives an inequality without
assuming \(P(0)\ne0\). Retain the integrality and scale
hypotheses of §1. Put \(w=\nabla P(0)\ne0\), and assume
\[
       \partial^2 P(0)=\alpha w^{\otimes2},\qquad
       \partial^3 P(0)=\beta w^{\otimes3}.
\]
Let \(I\) be the set of individual pairs \(i<j\)
in a common class but at distinct nodes. If \(I\)
is empty, then \(\alpha=\beta=0\). Otherwise
\[
                 \beta\ \ge\
                \left(1+\frac1{2|I|}\right)\alpha^2 .           \tag{6}
\]

To prove this, take \(c_i\) general so \(P(\eta c)\)
is nonzero over the Laurent series field. The matrices
of §2 remain available since \(g(\eta c)\) is still
an \(\epsilon\)-unit. Without any vanishing hypotheses,
the trace expansion in that field gives
\[
  0=\sum_i\partial_i^2P(\eta c)+
      \sum_{i<j,\ i\sim j}
       \frac{2(\partial_iP-\partial_jP)(\eta c)}
                       {x_i-x_j+\eta(c_i-c_j)} .               \tag{7}
\]
Indeed before multiplying by \(P(\eta c)\), the
diagonal expansion contributes squared first logarithmic
derivatives and the reference row sums. The off-diagonal
terms are minus the mixed second logarithmic derivatives,
summed over ordered pairs, equal to the sum of the pure
second log derivatives by diagonal translation invariance.

Coincident nodes have \(w_i=w_j\), so their summands
in (7) are \(O(\eta^2)\) by the proportional tensors.
The constant coefficient of (7) yields
\[
       \alpha\|w\|^2=-2\sum_{ij\in I}\frac{w_i-w_j}{x_i-x_j}.
\]
In the linear coefficient the derivative of the numerator
in each surviving summand is \(\alpha(w\cdot c)\) times
its constant term. Using the preceding equation gives
\[
    (\beta-\alpha^2)\|w\|^2(w\cdot c)
       =2\sum_{ij\in I}\frac{(w_i-w_j)(c_i-c_j)}{(x_i-x_j)^2}.
\]
This linear identity extends to \(c=w\), proving (6)
by Cauchy–Schwarz and the assertion for empty \(I\)
directly. When \(P(0)\ne0\), the tensors from (1) have
\(\alpha=1/P(0),\ \beta=\alpha^2\), so this again
excludes the nonzero-gradient case of (1).

There is a directional consequence when \(\beta>\alpha^2\),
in particular when \(\alpha\ne0\). Taking \(c\) to be
the indicator of any class in the linear identity gives
zero sum of \(w_i\) on that class. In fact the full
identity makes \(w\) an eigenvector with positive eigenvalue
\(\tfrac12(\beta-\alpha^2)\|w\|^2\) of the graph
Laplacian with weights \(1/(x_i-x_j)^2\) on \(I\)
and zero weight elsewhere. In particular a class
consisting of one node, even a repeated node, has
\(w_i=0\) on every copy.

Taking \(c_i=x_i\) with the offsets of §2 also gives
\[
                  (\beta-\alpha^2)(w\cdot x)=-\alpha .
\]
As a separate application, the proportional tensors
are impossible if \(P(X)=F(z+X)\) for any vector \(z\)
and any homogeneous polynomial \(F\) of degree \(d\ge2\).
Indeed Euler contraction gives
\(\alpha(w\cdot z)=d-1\) and
\(\beta(w\cdot z)^2=(d-1)(d-2)\) since \(w\ne0\).
This would force \(\beta<\alpha^2\).
