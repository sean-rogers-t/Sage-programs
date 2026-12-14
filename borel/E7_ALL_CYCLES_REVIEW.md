# An independent E7 signed-cycle count and a growing range of lengths

Use the split reductions, good open and excluded integer
\(M_D\) of [the reduction theorem](E7_ALL_REDUCTION.md).
Here \(D\ge2\) bounds all the Dynkin labels. Take \(s\)
distinct nonzero weights in this box. Write \(p_i\) for
their packet counts and \(C_{ir}^\pm\) for the packet cycle
counts in [the signed-cycle proof](E7_ALL_CYCLES.md).
We consider the original pairs. The larger isogenies are
outside this calculation.

**Project deduction.** The two bounds in the signed-cycle proof
also follow by twisting coordinates of the actual torus, with
no use of a tuple resolvent after the good reduction theorem.
The resulting factorial moments give a further conclusion.
For fixed \(s\), take any integer \(L\ge1\) such that
\[
             L=o(\min_i p_i),\qquad L\log D=o(\log q)
               \quad\text{as }q\to\infty .                    \tag{1}
\]
Then the joint law of **all** \(C_{ir}^\pm\) with \(r\le L\)
is at distance \(o(1)\) in total variation from independent
Poisson variables of means \(1/(2r)\). Thus the extension-field
formula of the signed-cycle proof gives a simultaneous
approximation at all degrees \(d\le L\) for the same sampled
target, preserving their dependence. This holds on the ordered
Cartan, the simultaneous quotient and the Lie algebra, also
conditionally on any specified Weyl class on the latter two
bases. The restriction on \(L/\min p_i\) is necessary for this
particular independent Poisson approximation. No optimality is
asserted for the field-size restriction. Section 4 gives a
bound that also allows varying \(s\).

## 1. A direct linear embedding of every twist

We assume the characteristic is prime to \(M_D\). The input
from the good reduction theorem is the finite étale inverse
scheme on a Weyl-stable open with geometrically independent
groups \(W(D_{p_i})\) on the pairs, even total flips also
arithmetically and with Weyl marking, and a complement contained
in a hypersurface of degree at most \(D^{O(1)}\).
We may work on the associated principal open, taking all
Weyl translates of that hypersurface. Use a uniform sample
on this common good open throughout.

For entry \(i\) take \(k_i\le p_i\) ordered slots occupied by
actual torus points of its inverse fiber, with no two in the
same packet. Use a single orientation component if \(k_i=p_i\).
Let
\[
        K=\sum_i k_i,\qquad Z=\prod_i(2p_i)^{k_i},\qquad
        D_i=\max_j d_{ij}\ge1 .
\]
The packet condition removes a union of open and closed
subcovers of the product over the good open, since both
equality and equality after taking a mate are such conditions
for finite étale covers. The selected tuple scheme there is
geometrically irreducible. Indeed there is a single geometric
orbit of all these tuples when no full entry occurs, by the
spare position allowing parity adjustment. In a full entry
there are two orbits distinguished by orientation parity
and each is preserved under the arithmetic and Weyl actions.
Take one per full entry. Geometric independence gives one
orbit on the selected product. This argument uses the
monodromy on the actual points, including flips.

Embed the split torus once and for all by the characters
\(t^\mu\) with \(\mu\) ranging over the signed Weyl orbits
of the seven fundamental weights. This is a closed affine
embedding. The seven coordinate letters and their inverses
are among the characters, with products one, and each other
coordinate is a monomial in those letters and inverses of
bounded degree. The Weyl action is a permutation of the
coordinates. The mate, whether central multiplication or
central multiplication after inversion, acts by a signed
permutation and commutes with the Weyl action.

Use this embedding in every slot and keep the ordered
seven-dimensional target as additional coordinates. The seven
equations in one slot identifying its image with the target
have degree \(O(D_i)\), by the Weyl polytope bound in the
fundamental weight basis. There are only a fixed number of
additional equations of fixed degree per slot for the affine
torus itself. The closure of the indicated tuple component
is an irreducible component of these equations. Over the good
open the solution is the product of the finite étale inverse
schemes before imposing the disjoint-packet condition, and
the component selected there is open and closed. Thus the
affine degree \(\Delta\) of this closure satisfies
\[
              \Delta\le\prod_i (c_0 D_i^7)^{k_i}
                       \le\prod_i(c_1p_i)^{k_i}\le Z^{c_2}.    \tag{2}
\]
Here we used the affine Bézout bound by cutting successively
and summing the degrees of components. Even a component
contained in one of the cutting hypersurfaces contributes
at most its old degree times the degree of that hypersurface.
The second inequality uses [the all-type growth comparison](E6_ALL_GROWTH_REVIEW.md),
§1, and preservation of the generic degrees by the reduction
input. The constants are absolute for the type, including the
initial bound for the fixed coordinate embedding.

Any slot permutation with arbitrary flips in a partial entry,
and even flips in a full entry, acts linearly on this ambient
space and preserves the chosen component. The Weyl action
is also linear on the ordered target and all slot coordinates.
The two actions commute. Twist by the desired Weyl return
and by the prescribed signed operation on slots, using the
inverse operation in the twist when counting Frobenius
intertwiners. This is linear descent over finite fields,
since the operations are defined over the finite field and
have finite order. Equivalently the semilinear action on
the affine vector space admits a rational frame, and
conjugation to that frame preserves degrees. Divisibility of
the slot permutation order by the characteristic is harmless.
No averaging of coefficients or bound on the order of the
twist is necessary. The descended closure is geometrically
irreducible of dimension seven and degree \(\Delta\).

For point counting use the general affine estimate of
[Cafure–Matera, Theorem 7.1](https://arxiv.org/abs/math/0405302),
as stated in [Bartoli et al., Theorem 3.2](https://vbn.aau.dk/ws/portalfiles/portal/762617379/s00010-023-00985-8.pdf#page=6).
Its dependence on **dimension and degree**, independent of
ambient dimension, is useful here. In dimension seven and for
\(q>16\Delta^2\), it bounds the absolute error from \(q^7\)
by
\[
           (\Delta-1)(\Delta-2)q^{13/2}
                   +5\Delta^{13/3}q^6 .
\]
The removed boundary cuts a proper closed set of degree
at most \(\Delta D^{O(1)}\) and dimension at most six, since
the closure meets the good open. Its rational point count
is at most this degree times \(q^6\), by the elementary
affine slicing bound. Thus the twisted tuple count on the
good open is
\[
                       q^7+O((DZ)^{c_3}q^{13/2}).              \tag{3}
\]
If \(q\le16\Delta^2\), the trivial bound \(Zq^7\)
for the tuples on that open gives (3) upon increasing the
absolute exponent. We did not need to bound points on a
possibly large boundary in this last range.

The return-conditioned sampling uses the same equal
multiplicities as [the reduction argument](E7_ALL_REDUCTION.md),
§5. In a fixed Weyl frame the twisted base has
\(q^7+O(D^{O(1)}q^6)\) good points. Each quotient target of
the indicated class has the same number of markings with
that return, and the rational Lie orbits over that class
all have equal cardinality by connected torus centralizers
and Lang's theorem. Hence one can normalize (3) on any
of the stated bases and return classes. When the base error
is large, use trivial estimates for the normalized quantities
on a nonempty sampling space, enlarging the exponent.

## 2. Bounded and full sets of slots

Write \(a=(i,r,\epsilon)\) for a signed cycle type of a
single packet cycle, \(X_a=C_{ir}^\epsilon\), and
\(\lambda_a=1/(2r)\). For any nonnegative integer tuple
\(u=(u_a)\) with \(k_i=\sum_{r,\epsilon}r u_{ir\epsilon}<p_i\),
take a signed template having these cycle counts. On a target
fiber the number of intertwining embeddings is
\[
                    \prod_a(2r)^{u_a}(X_a)_{u_a} .
\]
Indeed, match the ordered template cycles to distinct cycles
of the given type, then choose any of the \(2r\) images of
the first oriented letter in each one. Successive images
are forced, and consistency on return is exactly the sign
requirement. By (3), with \(\binom Xu=\prod_a\binom{X_a}{u_a}\),
\[
          \mathbb E\binom Xu
              =\left(1+O\big((DZ)^{c_4}q^{-1/2}\big)\right)
                   \prod_a\lambda_a^{u_a}/u_a!.              \tag{4}
\]
The constant and exponent are independent of \(u,D,s\).
For a fixed multi-index this proves the factorial moment
assertion. For growing indices it is important that the error
multiplies the Poisson binomial moment.

If some \(k_i=p_i\), a template with odd total flip on any
such entry is impossible. Otherwise (4) acquires a factor
two for each full entry when counting all embeddings,
since both orientation components are allowed. This checks
the endpoint limitation on the Poisson comparison.

For the full law take all \(p_i\) slots and fix one parity
component for each entry. This is a regular torsor for
\(\Gamma=\prod_i W(D_{p_i})\). Using all slots ensures that
even a permutation moving the last slot acts by the linear
coordinate rule of §1. The \(p_i-1\) choice has the correct
cardinality by itself, but in those coordinates one would
still have to implement operations moving the missing pair.

Given a union of conjugacy classes \(A\subseteq\Gamma\),
sum (3) over the twists by \(g\in A\). Each passing target
has \(|\Gamma|\) labelings and each labeling has exactly
one return permutation. After division by the group size
and by the good base count the probability differs from
\(|A|/|\Gamma|\) by \(O((DZ)^{c_5}q^{-1/2})\), uniformly
in \(A\). Since \(Z=\prod_i(2p_i)^{p_i}\le|\Gamma|^{O(1)}\)
by the factorial bound, this proves the total variation
estimate of the signed-cycle theorem. It controls the
full conjugacy law for compatible labeling components,
and hence also the coarser cycle statistics. It does not
claim that every signed cycle type determines a conjugacy
class in the even signed group.

### Check of the alternate resolvent proof

In the [resolvent argument](E7_ALL_CYCLES.md), §2, the pair
of invariant coordinates given by the packet value and
the difference of the two separating values distinguishes
generic oriented letters. The difference changes sign and
is nonzero on mates, using characteristic different from two.
Twisting linear combinations in the descended coefficient
frame therefore gives separability of generic tuples including
repetitions, once the field-size grid condition is imposed.
The matrix for the characteristic polynomial acts on the
whole product of one-letter algebras. This matters because
the signed disjoint tuples form a component of the product,
and a separate choice of a small basis for that component
would need a degree argument. Its orbit factor is preserved
under descent precisely with the full-entry parity convention
above. The direct proof in §1 avoids both the separating
grid and the twisted resolvent.

## 3. Positive upper polynomials for many counts

Here is a direct sieve for the growing range, to avoid a
moment limit argument with an increasing number of variables.
Partition the signed count variables with \(r\le L\) into
blocks indexed by an entry \(i\) and an integer \(j\ge0\),
using
\[
                    L/2^{j+1}<r\le L/2^j .
\]
Ignore empty blocks. The sum of the Poisson means in a block
is \(\mu=\sum_r 1/r\le1\). In fact if the lower endpoint
has floor \(m\), there are at most \(m+1\) integers present,
all at least \(m+1\). Write \(Y\) for the independent Poisson
vector with means \(\lambda_a\), so its total mean is
\(\Lambda=s\sum_{r\le L}1/r\).

For a block of counts write \(|x|=\sum x_a\) and interpret
binomials componentwise. Fix an integer \(M\ge4\) and give
block \(j\) cap \(m_j=M+j\). For an atom \(x\) in that block
with \(|x|<m_j\), put \(e=2\lfloor(m_j-|x|)/2\rfloor\)
and use the polynomial
\[
        U_x(z)=
          \sum_{\substack{u\ge x\\ |u|-|x|\le e}}
                (-1)^{|u|-|x|}\binom ux\binom zu .
\]
It vanishes if any coordinate of \(z\) is below that of \(x\).
Otherwise it equals
\[
          \binom zx\sum_{a=0}^e(-1)^a\binom{|z|-|x|}{a}.
\]
Thus it is nonnegative and at least \(\mathbf1_{z=x}\).
The excess is bounded by
\(\binom zx\binom{|z|-|x|}e\) for \(z\ge x\), by the
alternating binomial identity, including \(e=0\). Consequently
in this block
\[
    \sum_{|x|<m_j}\mathbb E U_x(Y)
     \le 1+\frac{(2\mu)^{m_j}}{m_j!}
              +\frac{(2\mu)^{m_j-1}}{(m_j-1)!}.               \tag{5}
\]
For the error bound the expectation of the excess at a fixed
\(x\) is at most
\((\prod_a\lambda_a^{x_a}/x_a!)\mu^e/e!\) by the independent
Poisson factorial moments. Summing over \(|x|=n\) gives
\(\mu^{n+e}/(n!\,e!)\), and \(n+e\) is \(m_j\) or \(m_j-1\).

Take products of these upper polynomials over blocks for
a full atom \(x\) below all caps, denoting the product by \(U_x^*\).
The products still majorize the respective indicators and
are nonnegative on count vectors. Independence of \(Y\)
and (5) give
\[
        \sum_x\big(\mathbb E U_x^*(Y)-\Pr(Y=x)\big)
                   \le \exp(C s\,2^M/(M-1)!)-1
                            +C s/M!.                         \tag{6}
\]
The sum uses just these capped atoms. The extra term bounds
the omitted Poisson tail by
\(\sum_{i,j}\mathbb E\binom{|Y_{ij}|}{m_j}
\le\sum_{i,j}1/m_j!\), with \(Y_{ij}\) denoting a block.
The terms from (5) sum to at most \(C s\,2^M/(M-1)!\)
since the caps increase with \(j\).

Every binomial moment in \(U_x^*\) uses at most
\[
           \sum_{j\ge0}(M+j)L/2^j=2L(M+1)                    \tag{7}
\]
slots in any one entry. Suppose \(2L(M+1)<\min_i p_i\).
Then (4) applies uniformly, with relative errors at most
\(\varepsilon=C D^{c sL(M+1)}q^{-1/2}\), since \(p_i=O(D^7)\).
The total absolute error on passing from \(Y\) to \(X\)
in the expectations of all these upper polynomials is at most
\[
      \sum_x|\mathbb E U_x^*(X)-\mathbb E U_x^*(Y)|
                     \le\varepsilon \exp(2\Lambda).          \tag{8}
\]
Indeed for each multi-index \(u\), the sum of absolute
coefficients of \(\binom zu\) over the atoms is at most
\(\sum_{x\le u}\binom ux=2^{|u|}\). Sum the corresponding
multiples of the Poisson binomial moments. This argument uses
no independence between blocks of \(X\).

## 4. Total variation and the length scale

By (4) the probability for \(X\) to exceed any cap, meaning
\(|X_{ij}|\ge m_j\) in at least one block, is at most
\(C(1+\varepsilon)s/M!\), using the same binomial tail as in
(6) and the slot bound (7). Sum the positive mass differences
\((\Pr(X=x)-\Pr(Y=x))_+\) over capped atoms and add this
outside probability. Majorization, (6) and (8) yield, for
absolute constants,
\[
 \begin{split}
    d_{\rm TV}(\mathcal L(X),\mathcal L(Y))
       &\le \exp(C s\,2^M/(M-1)!)-1
                         +C D^{c s L(M+1)} q^{-1/2},\\
    &\hspace{23mm} M\ge4,\quad 2L(M+1)<\min_i p_i .
                                                               \tag{9}
 \end{split}
\]
Here \(e^{2\Lambda}\le\exp(2s(1+\log L))\) and
terms \(1+\varepsilon\) have been absorbed by increasing
the constants. If \(s\) is fixed and (1) holds, choose \(M\)
increasing sufficiently slowly. This proves the stated
convergence, including conditional Weyl types. It transfers
to the unrestricted sample by charging the probability of
the excluded locus, bounded by \(D^{O(1)}/q\). This last
transfer concerns events, regardless of how counts are
assigned on the excluded locus.

For varying \(s\) a sufficient condition is to have
\[
       L\,a(s)=o(\min_i p_i),\qquad
       sL\,a(s)\log D=o(\log q),\qquad
       a(s)=1+\frac{\log(s+1)}{\log\log(s+e^e)} .
\]
Choose \(M/a(s)\to\infty\) sufficiently slowly and use the
factorial bound in (9). This is a sufficient range only.

For necessity of the first condition in (1), suppose along a
subsequence \(L\ge c\min_i p_i\) for some \(c>0\) and
\(\min_i p_i\to\infty\). In a smallest entry the independent
Poisson model has mean tending to \(\log 2\) for the total
number of cycles with lengths in \((L/2,L]\), counting both
signs. More than \(2/c\) such cycles have probability bounded
below, but require more packets than that entry possesses.
If the minimum stays bounded by \(p_0\) on a subsequence,
the same obstruction uses more than \(p_0\) cycles of length
one, with a fixed positive probability in the Poisson model.
This shows that \(L=o(\min p_i)\) cannot be dropped, even
if the field-size condition is made arbitrarily strong.

## 5. A consequence for the total number of cycles

As one application consider a single entry with \(p\to\infty\)
and
\[
                   p\log D=o(\sqrt{\log p}\,\log q).
\]
Let \(A_+,A_-\) count **all** positive and negative packet
cycles. Then
\[
       \left(\frac{A_+-\tfrac12\log p}{\sqrt{\tfrac12\log p}},
             \frac{A_--\tfrac12\log p}{\sqrt{\tfrac12\log p}}\right)
                \ \Longrightarrow\ \mathcal N(0,I_2).
\]
Indeed take \(L=\lfloor p/b\rfloor\) where
\(1+p\log D/\log q=o(b)\) and \(b=o(\sqrt{\log p})\).
Such \(b\) exists by the displayed hypothesis. The short
counts are approximated in total variation by two independent
Poisson variables of mean \(\tfrac12\sum_{r\le L}1/r\)
after summing within each sign, by (1). This differs from
\(\tfrac12\log p\) by \(o(\sqrt{\log p})\). The usual
Poisson normal limit follows, for instance by expanding the
characteristic functions. There are deterministically at most
\(p/L=o(\sqrt{\log p})\) longer cycles. Thus the same weak
limit holds for the total counts.

In particular the number \(2A_++A_-\) of Frobenius cycles
on actual inverse points has a standard normal limit after
subtracting \(\tfrac32\log p\) and dividing by
\(\sqrt{\tfrac52\log p}\). We claim weak convergence after
normalization. In the exact signed law \(A_-\) is even,
so a total variation approximation to independent unrestricted
Poisson variables for the **full** counts would fail.

## 6. A necessary field-size bound from the number of targets

There is another limitation even if the packet budget never
binds. Work on the common good open and suppose the relevant
sampling set is nonempty. In all three problems there are at
most \(c_0 q^7\) distinct possible joint cycle outcomes, with
\(c_0\) depending only on the type. This is immediate on the
ordered base. On the quotient sum the marking counts over
the fixed finite Weyl group. Each twisted Cartan has \(q^7\)
points. On the Lie target all rational elements in a given
regular semisimple orbit are conjugate over the field by the
connected-centralizer argument of §1, so the same bound
applies. The bound also applies conditionally on any Weyl type.

Fix any \(\eta>0\). In the following two regimes the total
variation distance to the proposed comparison law tends to
**one**, even along good reductions.

* For independent signed Poisson counts at all lengths up to
  \(L\to\infty\), if
  \(s(\log L)^2\ge(14+\eta)\log q\).
* For the full signed cycle law of the uniform element of
  \(\Gamma\), if \(\min_i p_i\to\infty\) and
  \(\sum_i(\log p_i)^2\ge(14+\eta)\log q\).

For the proof put \(a=s(\log L)^2\) and \(R_i=\lfloor L/2\rfloor\)
in the first model, \(a=\sum_i(\log p_i)^2\) and
\(R_i=\lfloor p_i/3\rfloor\) in the second.
In the comparison model, let
\[
                S=\sum_{i,\ r\le R_i,\ \epsilon}
                              X_{ir}^\epsilon\log(2r).
\]
Then \(\mathbb E S=a/2+o(a)\), and
\(\operatorname{Var} S=O(\sum_i(\log R_i)^3)=o(a^2)\).
Indeed each expectation uses
\(\sum_{r\le R_i}\log(2r)/r\), and each variance uses the
sum with squared logarithms. In the even signed permutation
model these formulas hold exactly up to the displayed cutoffs
before taking the asymptotics. Its first and second factorial
moments agree with the independent Poisson ones since two
selected cycles of those lengths still use fewer than
\(p_i\) slots. This follows by the same intertwiner count
as in §2, with mean one by transitivity of the uniform
group on partial oriented tuples.

The probability of any one specified Poisson configuration
through the cutoffs is at most \(e^{-S}\), by the Poisson
mass functions. For the uniform group, any full configuration
has probability at most \(2^s e^{-S}\). In one entry its
probability is zero for odd total flip, and otherwise
\[
          2\prod_{r,\epsilon}
                 (2r)^{-X_{ir}^\epsilon}/X_{ir}^\epsilon!
\]
when its packet lengths sum to \(p_i\). This follows by
counting packet permutations and the cycle signs of a
uniform flip vector conditioned to be even. In both regimes
\(s=o(a)\). Thus the probability of any set of at most
\(c_0 q^7\) outcomes in the comparison model is bounded by
\[
      \Pr\{S<(1/2-\gamma)a\}
             +c_0 q^7\exp\big(-(1/2-\gamma)a+o(a)\big)=o(1)
\]
for any sufficiently small fixed \(\gamma>0\), since
\(7/(14+\eta)<1/2\). Apply this to the entire support
of the actual finite-field law.

In fact both obstructions survive when observing only the
cycle counts \(Y_{im}\) on actual inverse points, through
\(m\le L\) in the first model or at all lengths in the second.
Indeed
\[
        Y_{im}=2X_{im}^+
                  +\mathbf1_{2\mid m} X_{i,m/2}^- .
\]
Given the \(Y\)'s, there are at most \(2^{\sum Y_{im}}\)
choices of the signed counts used in the first argument,
or of the full configuration in the second argument.
Choose the positive counts at each observed length and
then recover all the required negative counts by subtraction.
The expected sum of the observed \(Y\)'s is \(o(a)\), since
it is at most twice the expected packet cycle count in
the indicated ranges, bounded by the corresponding harmonic
sums. Thus outside a set of probability \(o(1)\) this extra
multiplicity contributes only \(\exp(o(a))\) by Markov's
inequality. The same support argument applies. In the first
model this is equivalently a statement about observing all
inverse counts over \(\mathbb F_{q^d}\), \(1\le d\le L\),
since these are \(\sum_{m\mid d}m Y_{im}\) and triangular
inversion recovers the \(Y\)'s.

This field-size obstruction and the sufficient ranges have
different scales. Determining the transition in between is open
in this argument.
