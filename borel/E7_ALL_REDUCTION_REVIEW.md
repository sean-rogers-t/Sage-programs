# Audit of reduction and a joint counting estimate for growing lists

The [uniform reduction theorem](E7_ALL_REDUCTION.md) starts
from the [characteristic-zero classification](E7_ALL_CLASSIFICATION.md)
on the original simply connected group. I checked the passage
to finite characteristic under that input. Below is a second
group argument, followed by a quantitative strengthening of the
fixed-list limit. The strengthening is a deduction here. It uses
the same integer excluding bad primes. In particular it concerns
reductions of trace maps with their characteristic-zero formal
characters.

## 1. Specialization checks

**The field and the scheme.** In the notation of the reduction
theorem, \(w\) distinguishes all \(N=2p\) inverse points. Distinct
points cannot be Weyl conjugate because an element carrying one
to the other fixes the target, whose Weyl stabilizer is trivial.
The auxiliary adjoint trace \(u\) is fixed by either pairing.
For an independent check that it separates the generic packets
see [the height audit](E7_ALL_HEIGHT_REVIEW.md), §2. The
distinction between these two primitive elements matters when
retaining packet parity.

In the linear substitution test for the primitive relations,
all minors strictly larger than the chosen maximal nonzero
one vanish as identities. Thus after inverting that minor and
the denominators the nullity still equals one, even over the
algebraic closure. A relation of smaller degree and its product
by an indeterminate would contradict this. Leading coefficients
are preserved separately. When the auxiliary variable \(s\)
is introduced for a Laurent generator \(a=t_j^{\pm1}\), the
primitive relation for \(w+sa\) has nonzero specialization
at \(s=0\), since otherwise \(s\) divides it. The specialization
is divisible by \(P_w\) over the generic base field, and has
degree at most \(N\) in the root coordinate, so it differs by
a nonzero scalar over that field. Consequently the denominator
in the implicit derivative formula is a unit on inverting
its resultant with the monic \(P_w\).

This proves more than generic recovery. Over the localization,
the free monic algebra injects into the Laurent algebra by
minimality at the generic point. Both \(t_j\) and \(t_j^{-1}\)
are in its image for all \(j\). Hence no other part of the inverse
scheme on that base is omitted. After the \(u\)-cover is made
finite étale as well, the degree over each packet and the free
involution can be checked on one geometric generic fiber by
étale local constancy. For the Lie base an inverse centralizes
its target by equivariance, including over test rings. Over the
regular semisimple open the centralizer is the diagonalizing
torus after base change. This gives the same scheme there.

**Absolute irreducibility and parity.** In the closed-form test
for \(R\), at the generic point write the simple-pole expression
in coordinates \(R,y_j\). Its double-pole differential forces
the coefficients of the \(dy_j\) numerators to vanish along
\(R\). Once these summands are regular, closedness forces the
residue of the \(dR/R\) summand to have zero differential in
the residue field. Characteristic zero is essential at this
step. In the reduction only the converse implication is needed.
Each distinct factor \(f\) supplies the solution \(df/f\)
with denominator enlarged to \(R\). Its residue at \(f\) is
one and at other factors zero. The degree and discriminant
checks against a single repeated factor are necessary in addition
to the nullity bound.

For the packet discriminants one need only keep the product of
their **distinct** nonconstant primitive factors squarefree.
Making its top coefficient in one direction a nonzero constant
ensures that every nonconstant factor has positive degree
in that variable, also after reduction if the top coefficient
survives. The univariate discriminant then prevents both splitting
with multiplicity and collisions across different factors.
A factor witnessing each old odd valuation may split into
several components, each still witnessing that parity. This
handles arbitrarily many simultaneous sign tests with a single
polynomial. On actual points work with the *monic* discriminant
for Weyl invariance. Its square root survives because the
corresponding nonmonic polynomial square root in the rational
function field lies in \(\mathbb Z[h]\) by integral closure.
The cleared Weyl identities persist after reduction. Thus the
upper bound by even total flips persists under Frobenius and
under any Weyl return.

All these operations preserve the polynomial bit bounds of the
reduction theorem. In particular, clearing denominators before
a determinant of polynomial order costs polynomial bit size.
The factor argument by substitution uses boundedly many variables
at each stage of specialization. The polynomials used for counting
long tuples below come **after** specialization, so they do not
enter the excluded integer. If desired, one may replace \(M_D\)
by \(\prod_{b=2}^D M_b\) to have nested excluded-prime sets
without changing the polynomial bound on its logarithm.

## 2. Four positions suffice for the specialized group

The six-position proof works. Here is a shorter certificate
using four. The characteristic-zero orbit on oriented choices
from four distinct packets has size \(N(N-2)(N-4)(N-6)>N^3\)
since \(N\ge7272\). In the four-fold resolvent any tuple repeating
a packet has orbit size at most \(N^3\), since specifying three
positions determines the fourth when the repeated positions
and relation (equal or mate) are fixed. Thus after specialization
one geometrically irreducible factor retaining the displayed
degree ensures transitivity on all the required tuples.
The classification summarized by
[André, Araújo and Cameron, p. 7](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/10228/Sn_pairs9Jan2016.pdf?isAllowed=y&sequence=1)
implies alternating containment for a four-transitive group
of degree \(p>24\). The discriminant gives the full \(S_p\).

For a direct check of the lift, let \(G'\) be the geometric
group and \(J\) its kernel on packets. If \(J\) consists only
of constant flips, then \(|J|\le2\). The subgroup fixing four
given packets individually maps onto \(S_{p-4}\) with kernel
\(J\). Its action on the four orientations is by translations
in \(\mathbb F_2^4\). Modulo the image of \(J\) this map factors
through the abelianization of \(S_{p-4}\), so the image before
quotienting has size at most four. Transitivity on oriented
tuples requires size sixteen. This contradiction also works
with six positions. A nonconstant vector of \(J\) plus its
translate by a transposition yields a pair difference, whose
orbit generates the whole even kernel. Thus \(G'=H_p\).
Every nontrivial simple quotient of \(H_p\) is packet sign,
so independence of signs implies independence of the factors
by Goursat's lemma, as in the characteristic-zero proof.
The upper bounds in §1 prevent any extra arithmetic action.

## 3. A uniform bound in total variation

Choose \(s\ge1\) distinct nonzero highest weights with all labels
at most \(D\), where \(D\ge2\) and \(s\) may vary. Assume
\(\operatorname{char}\mathbb F_q\nmid M_D\). Let \(Y_i\)
be the number of rational inverses of the same uniform target
under entry \(i\). Use any of the three bases in the reduction
theorem, including conditioning on any one Weyl type on the
regular semisimple locus of the quotient or Lie base.

For each \(i\) independently choose a uniform element of
\(H_{p_i}=V_{p_i}\rtimes S_{p_i}\), where \(2p_i\) is the
actual generic degree. Let \(Z_i\) count the packets fixed
**pointwise** by that element. There are absolute constants
\(c,C>0\) for which, with
\[
                 K=\left\lfloor c\,\frac{\log q}{\log D}
                                      \right\rfloor\ge1,
\]
we have
\[
 d_{\rm TV}\bigl(\mathcal L(Y),\mathcal L(2Z)\bigr)
       \le C\left[\left(\frac{2e\,s}{K}\right)^K+q^{-1/4}\right].
                                                               \tag{1}
\]
Here \(d_{\rm TV}\) is the supremum over events of the absolute
difference of probabilities. For comparison to twice independent
Poisson variables of mean \(1/2\), add \(C\sum_i1/p_i!\) to
the right hand side. No estimate of the sizes of exceptional
fibers is needed.

In particular take \(q\to\infty\) with \(s\log D=o(\log q)\).
The joint law tends in total variation to the corresponding
product of **finite** laws, even if some entries have bounded
degree. This permits the whole box when \(D^7\log D=o(\log q)\).
If additionally \(\min_i p_i\to\infty\), the Poisson comparison
tends to zero as well, and even the relative estimate
\[
             \Pr(\text{every entry has a rational inverse})
                  =(1-e^{-1/2})^s(1+o(1))                    \tag{2}
\]
holds. In (2) the probability can itself tend to zero.

## 4. Counting all orders up to the cutoff

First restrict sampling to the good open of the reduction theorem
and set \(X_i=Y_i/2\). Each \(X_i\) is integral since the mate of
a rational point is rational. Use multi-indices \(k=(k_i)\ge0\)
and the notation
\[
  r=|k|=\sum_i k_i,\qquad k!=\prod_i k_i!,\qquad
  M_k(X)=\mathbb E\binom Xk
        =\mathbb E\prod_i\binom{X_i}{k_i}.
\]
If some \(k_i>p_i\) both moments for \(X,Z\) vanish. Otherwise
put \(j(k)=\#\{i:k_i=p_i\}\). We claim that for \(1\le r\le K\)
and an absolute \(A\),
\[
    M_k(Z)=\frac{2^{j(k)-r}}{k!},\qquad
    |M_k(X)-M_k(Z)|\le \frac{D^{Ar}q^{-1/2}}{k!}.             \tag{3}
\]

Take ordered tuples of \(k_i\) distinct packets at each entry,
with one orientation each. At fixed orientation origins,
every permutation of the packet indices can be lifted without
changing orientations. When \(k_i<p_i\), any requested flips
are possible by using the spare packet for parity. At the
endpoint \(k_i=p_i\) there are exactly two orbits distinguished
by the parity of all orientations. Thus there are \(2^{j(k)}\)
orbits for the whole list. For a group element the number of
fixed tuples is \(2^r k!\binom Zk\). Averaging gives the first
formula in (3) by the orbit counting lemma. In particular the
last moment of a single entry at \(k_i=p_i\) is **twice** the
corresponding Poisson moment.

Each of these geometric orbits is arithmetically stable also
on the twisted Cartan for a prescribed Weyl return. Indeed
the ordered geometric action is already the full product,
and the joint arithmetic and Weyl-return action on the inverse
points is contained in that product. Thus the endpoint orbits
are not exchanged under twists.

Here are the uniformity details for the point count. Let \(B=D^b\)
for an absolute \(b\) large enough to bound all one-root degrees,
the degrees of numerator and common denominator of the monic
coefficients, and the degree of the excluded hypersurface on
the ordered base. Over a twisted Cartan these bounds persist
by linear substitution over the algebraic closure. The monic
coefficients descend because the primitive elements are Weyl
invariant. Work in a linear frame of the twisted vector space
over \(\mathbb F_q\).

Use the tensor product on all ordered tuples, allowing every
repetition in the construction. Its dimension is
\(n=\prod_i(2p_i)^{k_i}\le B^r\). Choose an \(\mathbb F_q\)-linear
combination of the \(r\) root coordinates distinguishing all
these tuples over the generic base. This is possible if
\(q>n^2\), ensured by taking \(c\) small. The forbidden
conditions are fewer than \(n^2\) nonzero linear equations
over an extension field, each meeting the grid in at most
\(q^{r-1}\) points.

Multiplication by this combination is a sum of operators, each
a companion matrix in one position and identities elsewhere.
There is a common denominator of degree at most \(rB\) for the
sum, with numerator entries of degree at most \(rB\). Its
characteristic polynomial, cleared by that denominator to
power \(n\), has total degree at most \(n(1+rB)\). In particular
all its primitive factors, its leading coefficient and its
nonzero discriminant have degrees \(\le D^{A_1r}\) with
absolute \(A_1\), using the resultant determinant for the
discriminant. This estimate does not require a bound for a
splitting field degree. The primitive factors of the specified
geometric orbits are absolutely irreducible over the ground
field by stability and Gauss's lemma. A factor stable up to
scalar is normalized by any one nonzero coefficient. Over the
good open where the auxiliary denominator, leading coefficient
and discriminant are units, the factor covers are exactly the
tuple covers for the corresponding orbits, since the values
distinguish the tuples fiberwise.

For each such hypersurface of degree \(\delta\) in eight variables
use the Cafure–Matera bound recorded in
[Slavov, (1.2) and following discussion](https://doi.org/10.4153/S0008439522000625).
The error about \(q^7\) is at most
\[
    (\delta-1)(\delta-2)q^{13/2}+5\delta^{13/3}q^6.
\]
Removing the excluded and auxiliary hypersurfaces on the base
costs \(O(D^{A_2r}q^6)\) points on each factor for absolute
\(A_2\). Indeed each intersection is proper by dominance and
has dimension at most six and degree at most the product of
the two degrees. The elementary affine point bound used in
the reduction theorem applies. Restoring the missing good base
points for the original tuple count incurs the same type of
error since there are at most \(n\) tuples per target.
Summing over at most \(2^r\) factors and dividing by the good
base count \(q^7+O(Bq^6)\), the expected number of rational
tuples differs from \(2^{j(k)}\) by at most \(D^{Ar}q^{-1/2}\)
after enlarging \(A\). This gives (3) by dividing by \(2^r k!\).

For the quotient, the number of markings with a fixed Weyl
return is the same for each rational point of that type.
For the Lie target the additional orbit count is constant
for that type, by the torus centralizer and Lang's theorem as
in [the reduction argument](E7_ALL_REDUCTION.md), §5. Hence
the same expectation applies conditionally. The good set has
relative complement \(O(B/q)\) uniformly, including over each
type. The remaining targets outside the regular semisimple
set have probability \(O(1/q)\) in unconditional sampling.

## 5. Inversion with a uniform error

For \(|a|<K\), approximate \(\Pr(X=a)\) by
\[
    \sum_{\substack{k\ge a\\ |k|<K}}
              (-1)^{|k|-|a|}\binom ka M_k(X).
\]
The absolute error is at most
\(\sum_{k\ge a,\,|k|=K}\binom ka M_k(X)\). To see this,
fix \(x\ge a\), use
\(\binom ka\binom xk=\binom xa\binom{x-a}{k-a}\) with
coordinatewise binomial coefficients and sum over the total
extra size \(|k|-|a|\). Vandermonde's identity gives the
ordinary alternating binomial sum on \(|x|-|a|\), truncated
just before size \(K-|a|\), times \(\binom xa\). Its error
is bounded by the first omitted term in absolute value.
If \(x\not\ge a\) all terms are zero. Finally the omitted tail
\(\Pr(|X|\ge K)\) is at most \(\sum_{|k|=K}M_k(X)\), by the
same Vandermonde identity. These inequalities apply also to \(Z\).

Summing the errors for both laws uses
\(\sum_{a\le k}\binom ka=2^{|k|}\) and
\(\sum_{|k|=r}1/k!=s^r/r!\). From (3) and \(M_k(Z)\le1/k!\)
we obtain
\[
 d_{\rm TV}(\mathcal L(X),\mathcal L(Z))\ll
     \frac{(2s)^K}{K!}+
     q^{-1/2}\sum_{r=1}^K\frac{(2D^As)^r}{r!}.
\]
Since \(s\le(D+1)^7\), the sum is at most \(D^{A_3 K}\)
for absolute \(A_3\). Choose \(c\) in §3 small enough that
this is at most \(q^{1/4}\) and all earlier field size
conditions hold. With \(K!\ge(K/e)^K\) and at most \(O(B/q)\)
change on restoring arbitrary targets, this proves (1).

For one entry compare \(Z_i\) with a Poisson variable of
mean \(1/2\). Their binomial moments agree through \(p_i-1\).
At \(p_i\) they are \(2^{1-p_i}/p_i!\) and \(2^{-p_i}/p_i!\).
The same inversion at cutoff \(p_i\) bounds the distance by
\(O(1/p_i!)\). Taking independent products and using the
triangle inequality gives the asserted extra term. The
[uniform degree lower bound](E6_ALL_GROWTH_REVIEW.md), §1,
implies that there are \(O(n)\) distinct highest weights
with packet count at most \(n\), since the labels are
\(O(n^{1/7})\). Hence \(\sum_i1/p_i!\) tends to zero for
distinct weights as soon as the minimum packet count tends
to infinity, even without an additional relation to \(s\).

Lastly \(\Pr(Z_i\ge1)\ge M_1(Z_i)-M_2(Z_i)=3/8\) since
\(p_i>2\). In the stated growing-list limit \(s=o(K)\)
the right side of (1) is \(o((3/8)^s)\). Thus the probability
that all entries have inverses is the product of the exact
finite probabilities times \(1+o(1)\). Replacing each factor
by \(1-e^{-1/2}\) incurs relative error \(o(1)\) when the sum
of the individual factorial bounds tends to zero. This proves
(2). These estimates describe counts in the actual inverse
sets. They do not bound the full distribution of Frobenius
on the labeling field for a growing list.

## 6. A limitation on the size of a simultaneous list

There is an information bound even for the distribution of
the inverse counts alone. Let \(\pi\) be the law of a Poisson
variable of mean \(1/2\) and \(H=-\sum_n\pi(n)\log\pi(n)\)
its entropy in natural logarithms. Along any sequence as above
with distinct weights and \(q\to\infty\), for fixed
\(\epsilon>0\),
\[
       s\ge(7/H+\epsilon)\log q
       \quad\Longrightarrow\quad
       d_{\rm TV}(\mathcal L(Y),\mathcal L(2Z))\longrightarrow1.
\]
The same conclusion holds against twice the Poisson product.

Indeed on the regular semisimple open there are at most
\(O(q^7)\) possible count vectors even for Lie targets.
The rational points over one regular semisimple quotient value
are conjugate over \(\mathbb F_q\) by the connected torus
centralizer and Lang's theorem. The quotient values are
covered by the finitely many twisted seven-dimensional Cartans.
For the ordered Cartan use its cardinality directly. The
remaining target mass is \(O(q^{-1})\), independent of the list.
No assertion about generic finiteness at these particular
values is needed for this bound.

Omit all entries with \(p_i\le\sqrt s\). By the degree estimate
this leaves \(m=s-O(\sqrt s)\) entries. The product of their
finite comparison laws differs from the doubled Poisson product
by \(o(1)\) in total variation, by the single-entry bound
in §5. The Poisson product gives mass \(1-o(1)\) to atoms
of weight at most \(\exp(-(H-\eta)m)\) for each fixed
\(\eta>0\). This follows by the weak law of large numbers
applied to \(-\log\pi(n)\), which has finite second moment
by factorial decay. Choosing \(\eta\) sufficiently small gives
\(q^7\exp(-(H-\eta)m)\to0\). Thus any set of \(O(q^7)\)
atoms has vanishing product mass. Projection to the retained
entries cannot increase total variation, proving the claim.
This leaves a gap between the sufficient and impossible
list sizes.

There is also a discreteness obstruction to relative estimates.
For ordered targets and for regular semisimple sampling on
all three bases, every nonzero probability of simultaneous
existence is at least a constant times \(q^{-7}\). On the Lie
base use the orbit count in §4 and the fixed rank of the
centralizer torus. But the finite product probability is
\(O((1-e^{-1/2})^s)\) uniformly for distinct weights, because
\(\sum_i1/p_i!\) is bounded by the same growth argument.
Consequently if
\[
             s\ge\left(\frac{7}{-\log(1-e^{-1/2})}
                              +\epsilon\right)\log q
\]
that product is \(o(q^{-7})\), so no asymptotic ratio of one
is possible in these sampling models.
