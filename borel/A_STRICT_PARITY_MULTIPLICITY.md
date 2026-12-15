# A real multiplicity bound from pairs of alternant columns

This note concerns the [fast cycle test](A_STRICT_CYCLES.md) in
type A. It gives a restriction using the **actual alternant**
rather than the formal spectrum. It is a research deduction in
characteristic zero. The proof uses the classical Weyl character
formula, the Descartes root bound and
[Edmonds's matroid intersection polytope theorem, Chapter 14](https://courses.grainger.illinois.edu/CS586/sp2022/main.pdf#page=175).
The dissertation [Singular loci of Schur hypersurfaces](https://math.berkeley.edu/publications/singular-loci-schur-hypersurfaces)
is related background on the singularity question. We do not
take the estimate from it or claim priority.

## Multiplicity theorem

Let \(M_1,\ldots,M_l\) be distinct integral exponents. Evaluate the
alternant quotient
\[
              \frac{\det(x_j^{M_i})}{\prod_{j<k}(x_k-x_j)}
\]
at nonzero real letters, in the regular extension across equal
letters. Allow a common shift of the exponents and nonvanishing
monomial factors, since they do not affect local multiplicity.
Let \(m_c\) count the occurrences of the distinct actual values
\(c\), distinguishing \(c\) and \(-c\).

**Theorem.** The order of vanishing in the independent letter
variables is at most
\[
                         \left\lfloor\frac12\sum_c m_c^2\right\rfloor .
 \tag{1}
\]
In particular the bound is \(\lfloor l/2\rfloor\) for distinct
letters. The general estimate can be sharp. For the staircase
character with quotient \(\prod_{i<j}(x_i+x_j)\) and \(m\) letters
each at \(1,-1\), the multiplicity is \(m^2\).

For each cluster \(c\) use the vectors \(V_{c,h}\) of
coefficients of \(t^h\) in \(((ce^t)^{M_i})_i\).
Create \(m_c\) pairs of **candidate columns**, indexed by
\(j=0,\ldots,m_c-1\). The first in pair \(j\) is a generic
combination of jets \(0\) through \(j\), the second of jets
\(0\) through \(j+m_c\). Use independent coefficients. Assign
costs \(j,j+m_c\) respectively.

For a set of \(s\le l\) candidates whose base letters are of
one sign, the columns are independent. At each selected
cluster, if \(t\) candidates have been chosen, one can
specialize them to the first \(t\) jets. Indeed their distinct
upper bounds in increasing order start at least at
\(0,1,\ldots,t-1\). Those jets, taken over the chosen clusters,
are independent by the confluent generalized Vandermonde
property. To see it, take any \(s\) exponents. No nonzero
combination of those monomials has \(s\) positive zeros
with multiplicity, by Descartes after a monomial shift.
For negative letters replace the variable by its negative.
The exponential local parameter preserves orders. Independence
at some specialization proves generic independence, and there
are only finitely many choices to enforce simultaneously.

Every subset \(R\) of the \(2l\) candidates now has rank at
least \(|R|/2\). Indeed one of the signs accounts for at least
that many, and the required rank never exceeds \(l\). Thus the
point with every coordinate \(1/2\) belongs to the linear
matroid's independent-set polytope. It also satisfies the
partition matroid constraints of at most one per pair. By
matroid intersection it is a convex combination of common
independent sets. They have size at most \(l\) and average
size \(l\), so each picks exactly one candidate per pair.
Some such basis costs at most the fractional cost
\[
          \sum_c\left(\frac{m_c(m_c-1)}2+\frac{m_c^2}2\right).
\]

Expand its determinant multilinearly. A nonzero term picks
one actual jet at each letter with sum of indices at most this
cost. That determinant is a Taylor coefficient of the numerator:
the independent log displacements distinguish the individual
letters even inside a repeated cluster. The ordinary denominator
has order \(\sum_c m_c(m_c-1)/2\). Subtraction gives (1).
By homogeneity the same bound holds in ratios, since common
scaling is a unit factor. Positive magnitudes and signs can
equally be taken in a real closed coefficient field.

## Application at a primary contact

Use a real split Puiseux lift as in
[the parity argument](A_STRICT_PARITY.md). In particular the
letters can be represented by real ratios, and common scaling
does not affect the discussion. Suppose that the primary
pole order of the competing vertex monomial is \(A+\sigma\)
with \(\sigma>0\), while the gradient has pole order \(A\).
Let \(g(X)=\epsilon^A c'\chi_\mu(s\exp X)\) as usual.
Here the second parameter, if present, lies in the primary
coefficient field. Suppose the full nonlinear part of
\(g(\epsilon^b X)\) has order at least \(1+b\), \(b>0\),
with a nonzero polynomial residue \(H\) after that division.
This is the setting of the [fast cycle proof](A_STRICT_CYCLES.md)
with strict primary inequalities.

Partition the letters according to their primary orders. The
leading face after normalizing by \(\epsilon^\sigma\) is a
monomial times the product of the corresponding block alternant
quotients. Within each block use its actual nonzero limiting
letters, after normalizing their common order. Indeed the
Weyl alternant selects consecutive exponents for the successive
blocks by rearrangement, and canceling internal Vandermondes
is legitimate before taking limits. Equivalently one uses the
normalized face of the highest weight character.
Let \(m_*\) be its multiplicity at that angular point. Its
value and first derivatives vanish by the strict height
and bounded gradient, with the value also following by
pairing the leading gradient with the height direction.
Consequently \(m_*\ge2\).

Every Taylor coefficient of \(g\) has order at least
\(-\sigma\) and some coefficient in degree \(m_*\) attains
this order. Therefore, with \(K=\deg H\),
\[
                Kb\ \le\ 1+b+\sigma\ \le\ m_* b .
\]
Combining with (1) gives the sharper bound
\[
                K\ \le\ \sum_{\rm blocks}\left\lfloor
                    \frac12\sum_{c\text{ in block}}m_c^2
                                                    \right\rfloor .
 \tag{2}
\]
At a primary place without root pins this is at most
\(\lfloor n/2\rfloor\). In particular the degree-five
[abstract nine-letter cycle example](A_STRICT_PARITY_CYCLES.md)
cannot be realized in this unpinned fast regime by an actual
real alternant. This argument does not exclude that example
by cycle data alone, nor does it assert an unpinned lift
exists in every parity comparison.

If the [anisotropic Newton profile](A_STRICT_PARITY_NEWTON.md)
arises by an affine change of variables and specialization of
the primary profile, its \(m+\deg\Sigma+1\) is at most the
right side of (2). This uses the normal component of the
gradient, which drops the degree by one.

## A bound sensitive to the actual distances of moving pins

For the rest of the note assume the strict primary fast conditions
of the [cycle note](A_STRICT_CYCLES.md), in particular \(n\ge3\),
\(b>1+2p\) where \(p\) is the largest positive primary pin order
(or zero). Work with real split letters, pairwise distinct as
Puiseux series. Put
\[
     D=\sum_{\substack{i<j\\\text{same primary block}}}
                           \nu(s_i/s_j-1),\qquad d=1+b .
\]
Letters in a common block have ratios of order zero, so these
summands are nonnegative. We will prove
\[
        \sigma\le D+\frac n2\left(b-\frac{d}{n-1}\right),
 \qquad
        K\le \frac n2+\frac{D}{b}
                   +\frac{(n-2)(1+b)}{2(n-1)b}.
 \tag{3}
\]
This test complements (2) rather than uniformly improving it.
It is useful when many letters have the same residue but their
mutual orders are small relative to \(b\).

### Normalization and auxiliary columns

Use the alternating numerator \(E\), after scaling rows and
columns by monomials so that its entries are integral and the
unit entries occupy precisely the diagonal primary blocks.
This is possible as follows. Write the entry valuations
\(M_i z_j\) with \(M_i\) strictly decreasing and \(z_j=\nu s_j\)
weakly increasing. Take the lower envelope of lines of slopes
strictly between \(M_i\) and \(M_{i+1}\) at each block boundary,
or equivalently choose a concave piecewise linear function \(g\)
of the order coordinate with those slopes on the gaps between
successive distinct \(z\)'s. Extend the outer slopes as necessary.
For each \(i\), the line of slope \(M_i\) through
\((z_i,g(z_i))\) lies strictly above the other marked points.
Subtract \(g(z_j)\) from the column valuation and add
\(g(z_i)-M_i z_i\) to the row valuation. A single block requires
only constant-column normalization. The normalized determinant
has order \(\sigma+D\): remove the leading monomial in the Weyl
formula and note that the normalized denominator is a unit
times the product of the internal root differences. Equivalently,
its possible loss at an internal collision is exactly the
ordinary Vandermonde order. This use of \(\sigma\) requires the
scaled **character** at the arc to be a unit, as guaranteed by
\(w\cdot\lambda\ne0\) in the fast application.

For a fixed cost \(L\ge p\), use in slot \(j\) the columns
\[
       E_j,\qquad \epsilon^L(M E_j+
                       u_j\epsilon^{-p_j}E_j)
 \tag{4}
\]
where \(M=\operatorname{diag}(M_i)\), \(p_j\) is the largest
internal pin order involving \(j\) (zero if none), and the \(u_j\)
are generic units. Common shifts of the \(M_i\) cause no problem.
Here \(M E_j\) differentiates the original monomials, with all
normalizing scalars held fixed. We claim there is a basis
choosing one candidate per slot, of determinant order at most
\[
                                nL/2+2D.
 \tag{5}
\]

### A lower-dimensional calculation inside each sign

Give both candidates in each slot \(j\) an additional arbitrary
rational price \(z'_j\), meaning multiplication by
\(\epsilon^{z'_j}\). Fix one primary block \(B\) of size \(l\)
and one sign of its unit letters. For a selection \(S\) of
candidates of that sign write \(k_j=0,1,2\) for how many in
slot \(j\) are selected. Put \(p_{ij}=\nu(s_i/s_j-1)\).
For \(|S|\le l\), any minor on the selected columns with
\(|S|\) rows from the corresponding block has order
\[
 C(S)=\sum_j k_j z'_j
       +\sum_{i<j} k_i k_j p_{ij}
       +L\,\#\{\text{second candidates selected}\}
       -\!\!\sum_{\text{second alone in slot }j}p_j .
 \tag{6}
\]
Indeed with both columns selected the extra multiple of the
first drops out, leaving confluent jets of orders zero and one.
A minor with only first candidates at the singleton slots is
a confluent alternant. Its order after the displayed monomial
charges is the pair sum in (6). Divide by the cross-slot
Vandermondes with multiplicities and use the one-sign
confluent Chebyshev argument at the residue letters, allowing
further collisions in the residue. More explicitly, before
confluence the quotient by all differences is regular on the
unit torus and nonzero at every one-sign point by the same
root count, with the full confluent Vandermonde interpretation.
The log jet factors only add units. For a second-only slot,
a log derivative costs at most \(p_j\) in the opposite
direction: differentiating the product can remove at most
one incident difference, and differentiating the regular unit
does not introduce a pole. This bound adds under successive
derivatives by the product rule. Choosing all the generic
multiples in those slots realizes it, so genericity gives (6).
If any row instead comes from outside this block the order is
strictly larger, since its additional row charge is positive
and uniform within the chosen column block. The same
Vandermonde argument applies to its exponent too.

For a sign with \(h\) slots let \(\alpha_1\le\cdots\le\alpha_{2h}\)
be the elementary-divisor orders of this sign matrix, using
enough rows to give rank \(2h\). If necessary add auxiliary
unit rows with further distinct exponents, or take a
\(2h\)-row one-sign matrix from scratch; (6) applies and
shows the same first \(\min(l,2h)\) orders. This follows
because the minimum order of a \(j\)-minor is the sum of the
first \(j\) orders. In particular these extended orders satisfy
\[
     \sum\alpha_i=2\sum_j z'_j+hL+4\sum_{i<j}p_{ij}
 \tag{7}
\]
on that sign, by taking all its candidates. We use the elementary
divisor theorem over a discrete valuation ring after clearing
the common finitely many denominators. Negative orders are
allowed after a common rescaling.

Let \(\gamma_1,\ldots,\gamma_n\) be the increasing elementary
orders of the whole priced candidate matrix, which has full
rank since \(E\) is invertible. For each real threshold \(c\)
we have
\[
   \#\{\gamma_i\le c\}\ \ge\
            \tfrac12\sum_{\rm blocks,\ signs}\#\{\alpha_i\le c\}.
 \tag{8}
\]
Here is the lifting detail. Inside one block and sign, select columns
forming a basis of the internal column lattice. On those
columns the external rows are obtained from the internal rows
by a matrix of **strictly positive** orders.
If the number of columns is at most \(l\), solve using a
maximal square row submatrix and Cramer's rule; the assertion
follows from the strict external comparison after (6).
If there are more columns, solve on a minimizing set of \(l\)
columns. For the remaining columns the conclusion needed here
is weaker: the combinations used on the minimizing \(l\)
columns alone realize all the first \(l\) elementary orders
inside the block. Indeed those columns span the entire
internal column lattice by Cramer's rule and minimality.
Thus in both cases, **using just the indicated basis columns**,
external entries form a positive-order matrix times the
internal entries. No row identity on unused columns is needed.

For each block choose the sign with more orders at most \(c\),
truncating the count to \(l\). Its number is at least half
the sum of both counts, since the two lists have total length
\(2l\). The internal column lattice then realizes that many
independent residue vectors after allowing multiplication by
\(\epsilon^{-c}\) and taking integral elements. The external
comparison shows these vectors have residue supported on the
chosen block. The vectors from different blocks are independent
and lie in the analogous residue space for the full candidate
matrix. For rational \(c\) the dimension of that space is the
left side of (8) by elementary divisors. This proves (8), and
the general threshold case follows by the finite lists.

In particular \(\sum\gamma_i\) is at most half the sum of
the extended orders, by comparing the ordered lists after
doubling each \(\gamma_i\). By (7) the minimum priced order
of a full minor is at most
\[
                          \sum_j z'_j+nL/2+2D .
 \tag{9}
\]

### From priced minors to an actual transversal

Maximize over the prices the minimum priced full-minor order
minus \(\sum z'_j\). This is a finite rational linear program
after introducing a variable for the minimum and dropping
identically zero minors. It is feasible and bounded above by
(9), hence attains its optimum at rational prices. At such
prices the all-ones vector of slot counts belongs to the convex
hull of the slot counts of the minimizing minors. Otherwise a
strict separating direction gives a small price change improving
every active constraint.

The minimizing minors are precisely the bases of an ordinary
linear matroid. Multiply on the left by the inverse of any
chosen minimizing submatrix. All entries become integral by
minimality and Cramer's rule. After reduction a full minor
is nonzero exactly for the minimizers. The convex combination
just obtained therefore defines an element of its independent-set
polytope with total size \(n\) and one unit of weight per slot.
Intersect with the partition matroid as before. Some minimizing
minor is an actual transversal, and its original order is the
maximum just bounded in (9). This proves (5).

### Applying the fast determinant bounds

Use \(L=b-d/(n-1)\). This is at least \(p\), since
\(b>1+2p\) and \(n\ge3\). In the multilinear expansion of
any transversal (4), the ordinary replacement of columns in
a set \(I\) by \(\epsilon^L M E_i\), divided by \(\det E\),
is the principal minor of the fast matrix \(B\) on \(I\)
times \(\epsilon^{(L-b)|I|}\). Row and column normalizations
do not change these principal minors: row scalings commute
with \(M\) and column scalings give diagonal conjugation.
If \(2\le |I|\le n-1\), its order is nonnegative by
\(d+(L-b)|I|\ge0\). For \(|I|=n\) use the full determinant,
of order at least \(nL\) after rescaling. For singletons use
the diagonal order at least \(b-p\), hence \(L-p\ge0\)
after rescaling. The empty set has order zero. The scalar
multiples in (4) are integral by \(L\ge p_j\). All transversals
therefore have order at least \(\sigma+D\), which by (5)
proves the first inequality of (3). The second follows from
\(Kb\le d+\sigma\).

## The parity refinement

There is a significant improvement at mixed shifted labels.
Let \(T\) be the number of parity changes among the ordered
integral exponents of the block. For the consecutive exponents
in a type A highest-weight face, \(T\) is the number of **even**
Dynkin labels in the block, since the shifted gaps are the labels
plus one. Define
\[
 B_{\rm par}=\left\lfloor
   \frac12\min_{\substack{0\le t_c\le m_c,\ t_c\in\mathbb Z\\
                      \sum_c t_c=T}}
                          \sum_c(m_c-t_c)^2\right\rfloor.
 \tag{8a}
\]
**Theorem.** One may replace (1) by \(B_{\rm par}\), hence
replace each block contribution to (2) by its own \(B_{\rm par}\).
For distinct letters this gives
\[
    \operatorname{mult}\le \left\lfloor\frac{l-T}{2}\right\rfloor
        =\left\lfloor\frac{1+\#\{\text{odd Dynkin labels in the block}\}}2
          \right\rfloor .
\]
This count includes every power of a sign-paired factor, since
the equal-cluster version is taken before quotienting by any
further symmetry.

To improve the rank estimate, take any subset of \(h\) candidates
of positive sign and \(k\) of negative sign. If either number
is at least \(l\) the whole rank is \(l\). Otherwise specialize
the selected candidates at every cluster to consecutive jets,
as above. The two separate column spaces \(U_+,U_-\) have
dimensions \(h,k\). A nonzero vector of \(U_+\) has **upper**
sign variation at most \(h-1\) in exponent order, meaning even
when zeros are assigned signs to maximize changes. The same
holds with \(k-1\) for a vector of \(U_-\) after multiplying
coordinate \(i\) by \((-1)^{M_i}\).

Indeed on the positive side the entries are the evaluations
at the exponents of an exponential polynomial
\(\sum_c p_c(s)\exp(s\log|c|)\), where the allowed degrees
of the polynomials are one less than the selected jet counts.
For these real functions the ordinary sign bound follows from
the \(h-1\) root bound by Rolle induction, dividing out one
exponential and differentiating until its polynomial is removed.
A nonzero vector has fewer than \(h\) zero entries and one can
perturb to assign arbitrary small signed values there by the
same row independence proved above. This gives the upper
variation bound. Equivalently over an arbitrary ordered
coefficient field the needed sign rule follows directly by
taking \(h+1\) rows: all their maximal minors have the same
nonzero sign since they are one-sign confluent alternants with
the same orientation. The alternating-sign dependence of
these rows prevents \(h\) sign changes. The orientation fact
follows by continuity and the nonvanishing already proved,
bringing all letters to a common positive point, where the
confluent determinant is Vandermonde in the selected exponents.
These finite sign assertions over real closed fields also follow
by real closed transfer. Negative letters give the stated twist.

If \(a=\dim(U_+\cap U_-)>0\), pick \(a-1\) positions whose
deletion retains \(\min(T,l-a)\) changes of parity.
This is possible by keeping an alternating subsequence of the
required length and inserting extra positions if needed.
Choose a nonzero vector of the intersection vanishing on the
deleted positions. Assign arbitrary signs to any additional
zeros on the retained positions before twisting. For a gap
containing \(g\) deleted positions between two retained ones,
at least \(g\) changes are possible in each of the two sign
lists. If the two retained endpoint parities differ, one list
allows \(g+1\) changes. The signs on the deleted positions
may be optimized separately in the two lists. Initial or final
deleted runs give one change per position in each list as
well. Thus
\[
           h+k-2\ge 2(a-1)+\min(T,l-a).
\]
In the first alternative the union rank \(h+k-a\) is at least
\((h+k+T)/2\), and in the second it is \(l\).
Accounting also for \(a=0\), the generic candidate rank is at
least
\[
                \min\{h+k,l,\lceil(h+k+T)/2\rceil\}.
 \tag{9}
\]
Only a specialization was used, which is sufficient for a
lower bound on the generic rank.

In the candidate construction one may pair the jet upper
bounds at cluster \(c\) as \(j,2m_c-1-j\) instead. The same
independence proof applies since the set of upper bounds is
unchanged. Start at weight \(1/2\) on each candidate. In any
\(T\) slots change the cheaper candidate to weight one and
the other to zero. Every subset still satisfies the rank
bounds by (9), as its weight increases by at most \(T/2\) and
cannot exceed either its size or \(l\). The partition
constraints also hold. At a cluster given \(t_c\) such changes,
use slots \(j=0,\ldots,t_c-1\). Their savings are
\[
    \frac12\sum_{j=0}^{t_c-1}(2m_c-1-2j)
                 =\frac{m_c^2-(m_c-t_c)^2}{2}.
\]
The same intersection and Taylor argument proves (8a).

## Application to real critical competitors

Use the [marked chart and competitor conventions](A_STRICT_PARITY.md),
in particular (1)–(2) there. Omit any restriction on Puiseux
denominators for this section. All differentials below are in
the \(r-2\) angular parameters \(z\), holding \(\epsilon\)
fixed. Work on a general smooth real angular patch, or with
algebraic functions of generic real parameters and their
derivations. Write
\[
 s=\epsilon^{-w}(u+o(1))
\]
in multiplicative coordinates, with \(w\) constant after
choosing a Weyl frame. The notation \(d\log u\) stands for
\(u^{-1}du\), also on negative coordinates.

Suppose the competitor has height greater than \(A\).
Its initial character \(\psi\) in that direction, **including**
the leading monomial, has \(\psi(u)=D\psi(u)=0\) and
\(H v=0\), for \(H=D^2\psi(u)\). Indeed the first equality
follows by pairing the gradient with the exposing direction,
the second by taking leading terms, and the last by the
common conormal equation. At such a point dropping the
monomial changes \(H\) only by a nonzero scalar.

**Contact restriction.** Then
\[
               \dim(\ker H\cap \lambda^\perp)\ \ge\ r-2.
 \tag{10}
\]
In particular a nonzero \(H\) has rank two and
\(\lambda\in\operatorname{im} H\). Here use that a real
quadratic leading term has rank at least two by the
[weighted Laplace argument](REGULAR_REAL_ODDNESS.md),
including at equal-letter walls.

To prove (10) put \(\mathcal G=\epsilon^A\Phi(s)\) and
\(\dot{}=\epsilon\partial_\epsilon\). The identity
\[
 (\dot{}-A)\mathcal G
   =(\lambda+\epsilon Y+O(\epsilon^2))\cdot(-w+o(1))
\]
shows that \(\mathcal G\) has no negative powers and constant
term \(\lambda(w)/A\), independent of \(z\).
Now
\[
 d\mathcal G=(\lambda+\epsilon Y+O(\epsilon^2))\cdot d\log s .
\]
Its constant term gives \(\lambda\cdot d\log u=0\).
Taking the exterior differential of this last displayed
identity for \(d\mathcal G\), dividing by \(\epsilon\), and
taking the limit gives
\[
                 \sum_j dY_j\wedge d\log u_j=0
\]
in orthonormal coordinates. These operations on the
coefficients require only that finitely many algebraic
functions be followed off their poles and branch loci.

Put \(T=\operatorname{im}d\log u\) and
\(B=\ker H\cap\lambda^\perp\). Differentiating \(D\psi(u)=0\)
shows \(T\subseteq B\). If \(\xi\in\ker d\log u\), then
\(d_\xi H=0\), so differentiating \(Hv=0\) and
\(\lambda(v)=0\) gives \(d_\xi v\in B\). The exterior
identity gives \(d_\xi Y\perp T\). Consequently
\[
       \ker d\log u \longrightarrow B/T,\quad
                  \xi\longmapsto d_\xi v\bmod T
\]
is injective. Indeed, if \(d_\xi v\in T\), then
\(d_\xi Y\cdot d_\xi v=0\), impossible for \(\xi\ne0\).
Modulo \(\lambda\), \(Y\) is a fixed nonzero scalar times the
differential of \(P(v)=\prod|\alpha_i(v)|^{a_i/A}\), whose
Hessian is strictly negative on nonradial directions by the
variance calculation in the marked chart. Comparing dimensions
proves (10). In particular **no finiteness assumption on the
varying kernels was made**.

If two independent face blocks have simple zeros and every other
block is a unit, then \(H\) is proportional to
\(l_1l_2^t+l_2l_1^t\), with nonzero gradients \(l_i\) supported
on disjoint coordinate blocks, each summing to zero there.
Equation (10) forces \(\lambda\in\langle l_1,l_2\rangle\).
The restriction of \(\lambda\) to the first block is nonzero
since \(\lambda\) is regular and this block has at least two
letters. The same holds for the second. Thus \(l_1\) is
proportional to the fixed first block part of \(\lambda\),
a vector independent of \(\lambda\) itself. But \(Hv=0\)
forces \(l_1(v)=0\), excluded for general \(v\) since there
are finitely many frames and blocks. This rules out a product
of two simple zeros even if both gradients vary.

**Consequence.** A real competitor with at most two odd
Dynkin labels cannot have height greater than \(A\).
Indeed a zero block requires at least two distinct real
letters by positivity on a common sign. For zero, one or
two odd labels within a block, (8a) gives respectively
at most zero, one or two as the order of a zero, since
\(l-T=1,2,3\). In the last case a double zero requires
exactly two distinct letters, since three or more would
give order at most one. The only ways to reach a singular
zero are therefore two simple blocks, already excluded,
or one double block with exactly two distinct values.
For the latter, up to a common scale the possible
configurations form a finite list. The ratio of the
two values is a root of the character at
\((1,\ldots,1,t,\ldots,t)\), which is nonzero at \(t=1\).
Other blocks and common scales contribute only units to
the Hessian at the double zero. Every resulting fixed kernel
has codimension at least two and hence misses general \(v\)
in \(\lambda^\perp\), a contradiction.

For a single strictly dominant input of rank at least
three with at most two odd labels this gives **odd
meridian** on the effective packets. The equal-height and
conjugation arguments are as in
[the real vertex proof](REGULAR_REAL_ODDNESS.md).
If the meridian were even, the other critical packets
with odd local sign would have odd count over a general
marked target. One could follow a real competitor in the
varying chart by the [odd-degree field argument](A_STRICT_PARITY.md).
For the higher-height exclusion only the existence of the
real varying family is needed. The same restriction on the
competitor applies if the marking and competing weights are
different. In particular distinct inputs in this family
with coincident nonconical branch would have to agree up to
the existing identifications. Mark at the larger \(A\).
The smaller input has odd branch sign and hence a real
competitor. At height \(A\), the vertex argument forces
all of its simple orders at most one. Therefore both
height sums are equal, all orders are one, and the marked
and competing vertex lines agree. The dominant weights
are proportional or dual up to scale, and equal height
fixes the scale to one. For dual weights the torus maps
are related by inversion and a minus sign, with the same
trace normalization. The implicit vertex solution then
requires an available central minus sign on the effective
torus, giving the true identification.
