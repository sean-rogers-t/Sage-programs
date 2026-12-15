# A sign on one oriented end for paired type A

## What this resolves

Consider a self-dual irreducible character of \(SL_N\) of order two
modulo the root lattice, where \(N=4m\). The inverse problem is the
original Springer–Cayley map on the torus, up to its trace scalar.
Away from the independent quadratics use the packet conventions of the
[unmarked transfer theorem](UNIFORM_MONODROMY_TRANSFER.md).
That theorem leaves one possible **additional translation bit on
forgetting the marking**. Its invariant-discriminant procedure decides
the bit for each input. The following alternative rule computes it
from just one oriented root wall, retaining the leading angular
coefficients there. It gives some all-rank vanishing criteria too.
It does not assume the packet group symmetric or that an extra bit
ever occurs.

This is a project deduction. Inputs are the
[torus formula](https://arxiv.org/abs/1701.01538),
the transfer and logarithmic residue arguments in the project, and
ordinary valuations and Weyl characters. For clarity we derive the
root-wall calculation directly. Statements about the indicated bit
itself use just the specified free deck action, so they make sense
even if there are additional symmetries one would otherwise use.

## 1. Formula

Use diagonal letters \(x_i\) of product one. Let \(z\) be multiplication
by the scalar \(\exp(2\pi i/N)\), also writing \(z\) for that scalar.
The central kernel \(C=\langle z^2\rangle\) has order \(N/2\).
The effective torus is the quotient by \(C\). Write \(j(t)=z/t\).
Its pairs in the effective inverse are the packets. Upstairs one has
the deck group \(C\rtimes\langle j\rangle\), with \(j\) inverting
translations. Project shifts to the bit taking value one on \(z^2\)
and zero on \(j\). Total means the sum of these bits over all packets.

Let \(s=(1\,2)\), \(H\) its target wall. Use the generic point of
\(H\), taking **geometric** places above it in the effective inverse.
For example, take tangential coordinates \(Y\) generic, pass to the
algebraic closure of their function field, and normalize along the
line with these coordinates fixed and transverse parameter \(\eta\).
Each divisorial place gives its residue degree in points, counted
once each. Ramification contributes through orders taken in the
source uniformizer. Keep only the points escaping positively, i.e.
whose vector of torus orders is a positive multiple \(a_P\) of
\((-1,1,0,\ldots,0)\). This is primitive even effectively, by testing
\(r=x_2/x_3\). All nonzero orders are on this line by logarithmic
residue. Write
\[
    E=\sum_{P\ {\rm positive}} a_P,\qquad
    b=x_3^{N/2},\qquad
    B_0=\prod_{P\ {\rm positive}} b(P)^{a_P}.
\]
Here \(b\) is an **effective** angular character, so \(b(P)\) is its
finite nonzero residue. In particular neither lifting ambiguity nor
a choice of transverse local parameter enters.

**Theorem.** \(E\) is even and \(B_0\) is \(+1\) or \(-1\).
The total bit \(\nu\) on a small reflection meridian, with Weyl
return, satisfies
\[
                        (-1)^\nu=(-1)^{E/2} B_0.               \tag{1}
\]
For a single input with zero ordered translation bit, forgetting the
marking adds a translation bit exactly for sign minus in (1).
For a list use the vector of bits and add it modulo the subgroup
already present on the marking. Indeed the ordered loops and
one reflection meridian up to conjugates suffice for the unmarked
total, since the reflections are conjugate and generate the Weyl
group. With other types of entries in a common type A list use their
corresponding reflection returns in this same vector. The unmarked
answer applies to the Lie target as in the transfer argument.

## 2. Why only inversion returns enter

Use the half-turn in \(\eta\) followed by \(s\). Compute translation
one cycle at a time on packets, multiplying shifts around the cycle.
At interior limits an inversion return would fix the limiting point
modulo center by inversion or reflection times inversion. The fixed
loci have dimension at most one, too small at the generic wall.
Pure translations cannot occur there or at escape. Indeed pass to
angular letters upstairs, quotienting by the root coroot torus.
There every representative has a specialization, and \(s\) acts
trivially. A translation return fixes that specialization. The
coroot torus has trivial intersection with the center, as seen
already in any untouched position.

Set \(g=sj\) on the effective torus. It sends \(\eta\) to its negative,
fixes \(Y\), and preserves the positive orientation. At escape choose
the positive member of each effective pair. In that convention the
packet action of the reflection meridian is given by the half-turn
followed by \(g\). Each step has used one inversion to restore
orientation.

* Two distinct places exchanged by \(g\) give only even length
  cycles, hence no inversion returns.
* At a fixed place \(g\) is a nontrivial involution on the normalized
  curve germ, hence negates a suitable local parameter. Thus its
  ramification index \(e_P=\operatorname{ord}_P\eta\) is odd.
  The square of the packet action is the ordinary transverse
  meridian, an \(e_P\)-cycle there. Hence we have one cycle
  of odd length with inversion return.

It remains to sum one translation bit per fixed place.

## 3. Angular labels and parity

An angular lift \(a\) upstairs records \(x_3,\ldots,x_N\) and their
inverse product \(x_1x_2\). At a fixed place it satisfies
\(a^2=z^\ell\) in the angular torus, for some odd \(\ell\). In fact
the return around the cycle on an upstairs representative is
\(t\mapsto z^\ell/t\), as is seen by specializing all angular letters.
Thus the cycle's bit is \((\ell-1)/2\bmod2\). Changing the lift adds
a multiple of four to \(\ell\). Choose \(d^2=z^\ell\). Then
\[
             x_i(a)=\sigma_i d\quad(i\ge3),\qquad
             (x_1x_2)(a)=(-1)^{l+1}d^2 ,
\]
where the \(\sigma_i\) are signs, \(l\) the number of minus signs,
and the second equation uses \(d^N=-1\). For each bit the labels
are exactly the sign lists up to complement, since \(-1\in C\).
Also
\[
      \left.\frac{g^*r}{r}\right|_P
        =\left.\frac{x_3^2}{x_1x_2}\right|_P=(-1)^{l+1}.
\]
Consequently \(a_P\) is odd exactly for even \(l\).

The permutation group of the untouched positions preserves the
bit and \(a_P\). It compares geometric counts by permuting the
generic tangential variables. Similarly central multiplication
by \(z\), with target negation, compares the two bits and preserves
\(a_P\) and the sign list. Both operations commute with \(g\) on
the effective torus. The induced change of the generic function
field gives a bijection after any compatible extension to algebraic
closures. No real or rationality condition on individual places
is needed.

Use \(l\le(N-2)/2\) by complement. For **odd** \(l\) the orbit of
sign lists has even size when \(N\ge8\). Indeed the size is
\(\binom{N-2}l\) unless \(l=(N-2)/2\), when we divide by two.
At this midpoint \(l=2m-1>1\) is odd, so its binary digit sum is
at least two, giving even size again by the factorial valuation
formula. Thus odd \(l\) contributes zero to the total bit. For
\(N=4\) there are no positive escaping places. Its leading face
on the root ray is a nonzero monomial times an ordinary one-string
character on the two untouched positions. Any zero there is simple.
A finite gradient would require both value and first derivatives
of the face zero, by taking leading coefficients and pairing with
the growth vector.

We may therefore weight the contribution of each fixed place by
\(a_P\) modulo two. Write \(E_f=\sum_{gP=P}a_P\).
The two bits have equal counts with these weights, so
\[
                             \nu=E_f/2\bmod2 .
\]
This proves evenness of \(E\) also. On a moving pair of places
\(b(P)b(gP)=-1\). On a fixed place \(b(P)=i^\ell\), and the two
bit classes cancel multiplicatively by central multiplication.
Thus \(B_0=(-1)^{(E-E_f)/2}\), proving (1).

### One rational relation suffices

Formula (1) admits a test avoiding the construction or even
factorization of a full joint cover. Use \(Y\) and \(\eta\)
for the actual Laurent outputs of \(F\) in tangential and normal
coordinates. Regard \(Y,r\) as independent. Indeed they give
a generically finite map of equal dimensions. For instance at
identity the log differential of \(F\) is scalar in the invariant
metric and \(d\log r\) is nonzero in the missing direction.
Compute the primitive relation of
\[
                          Z=\eta+u b
\]
over \(\mathbb C(Y,r,u)\) for independent \(u\), monic in \(Z\).
Let \(e\) be the generic degree of \((Y,r)\) divided by its
\(Z\)-degree. One may use ordinary elimination or multiplication
matrices. Alternatively use the rectangular coefficient version
of the [integer method](WEIGHT_MOMENT_ROTATIONS.md) over
\(\mathbb Q(u)\), also computing the degree of \((Y,r)\) by
ordinary algebra. Only one norm polynomial is needed. Raise the
relation to \(e\), remove the common lowest power of \(r\) from
its coefficients and reduce at \(r=0\). Discard an overall
nonzero coefficient in \(\mathbb C(Y,u)\).

Keep the monic factor consisting exactly of roots of the form
\(u\beta\), with \(\beta\ne0\) algebraic over \(\mathbb C(Y)\).
This needs no factorization. Substitute \(Z=uT\), clear
denominators in \(u\), and take the monic gcd of the coefficients
as polynomials in \(T\) over \(\mathbb C(Y)\). Remove any power
of \(T\). The degree is \(E\). The product of the roots with
multiplicity is \(B_0\).

Indeed by Gauss valuation the reduced polynomial retains precisely
the finite residues of \(Z\), with conjugate multiplicities.
Finiteness requires both \(\eta,b\) finite since \(u\) is
independent. The retained roots are those with \(\eta\to0\)
and \(b\) a unit. The same geometric curve over the algebraic
closure of the tangential field can be viewed either over \(\eta\)
or over \(r\). In intrinsic terms its components are the
geometric components of the generic \(Y\)-fiber on the torus,
each completed and normalized. None is lost identically under
either nonconstant projection, by dominance and generic finiteness
over both parameter fields (equivalently the geometric components
are conjugate). At \(r=0,\ \eta=0\) the order vector must be
normal to \(H\), by taking log residue with general \(Y\).
So it is positive and \(b\) is a unit automatically. Each such
place occurs with multiplicity \(\operatorname{ord}_P r=a_P\)
on the \(r\)-projection, giving exactly the claimed product.

## 4. A smaller obstruction test for irreducibles

The only labels requiring examination have even \(l>0\) with
\(\binom{N-2}l\) odd. Indeed the equal-sign point has nonzero leading
face by positivity and odd orbit size is necessary to affect either
bit class. Write
\[
             h=(N-2)/2,\qquad t=l/2,\qquad
             \binom{N-2}l\equiv\binom ht\bmod2.
\]
Thus for \(h\) one less than a power of two this step alone leaves
many labels.

Use the shifted vector coordinates of \(\lambda+\rho\). Self-duality
makes them opposite in pairs. The central class \(N/2\) gives
half-odd vector coordinates for \(\lambda\), so the shifted ones are
integers. Remove the extreme pair and write the remaining positive
entries as \(0<a_1<\cdots<a_h\). Set \(X_j=a_j^2\) and
\(\sigma'_j=(-1)^{a_j}\).

**Necessary condition.** For a label still contributing, the
following \(h\)-row determinant must vanish:
\[
 D_t=\det
 \begin{pmatrix}
 (X_j^k)_{0\le k<h-t}\\
 (\sigma'_j X_j^k)_{0\le k<t}
 \end{pmatrix} .                                                 \tag{2}
\]
Indeed the leading character face at root growth, after a nonzero
monomial, is the \(SL_{N-2}\) character with the remaining shifted
coordinates. This follows also from the two unique extreme choices
in the Weyl alternant along this orientation. Its value must vanish,
as in the \(N=4\) test. At the two signs remove the harmless common
letter scale and use the confluent determinant with shifted columns
\(\pm a_j\). The rows are powers zero through \(N-2-l-1\) on one
side and powers zero through \(l-1\), multiplied by \(\sigma'_j\),
on the other. The similar leading determinant for the Weyl
denominator is nonzero, for example from its explicit product.
Taking sums and differences of opposite columns gives the determinant
(2) twice, with an additional nonzero product of the \(a_j\).
This proves the test. If only a subset of the frequencies has a
given parity, the sign in (2) always uses the **shifted** integers.

Here are two uniform sufficient criteria for \(\nu=0\).

1. **Alternating parity of the remaining positive entries.**
   Then (2) never vanishes. A kernel tuple for the upper rows
   has entries \(c_j p(X_j)\), with
   \(c_j=1/\prod_{k\ne j}(X_j-X_k)\) and \(p\) of degree \(<t\),
   by interpolation. One can take it real. The lower rows now
   require \(\sum \sigma'_j c_j p(X_j)^2=0\), impossible for
   a nonzero tuple since all these weights have the same sign.
   Equivalently it suffices that the shifted simple gaps between
   these \(h\) positive entries are odd.
2. **All shifted simple gaps even**, including the omitted outer
   ones. This family shows why (2) is only a necessary test.
   All positive \(t\) make that determinant zero. Nevertheless
   there is no escape at any of these angular labels.

For the last assertion apply Weyl's formula in its doubled form,
\[
              \chi_\lambda(t)=\chi_\rho(t)\chi_\mu(t^2),
       \qquad \mu=(\lambda+\rho)/2-\rho .
\]
Here \(\mu\) is dominant integral and \(\chi_\rho\) is a monomial
times the product of all factors \(1+t^{-\alpha}\) over positive
roots. Along the root growth the squared tail letters have a common
limit. Thus the leading face of the second factor after squaring
is nonzero, again by positivity. Write the full scalar near the
label as a radial pole times an analytic unit times the product
of the vanishing factors from \(\chi_\rho\). This follows by
removing Laurent monomials separately in each root factor.
All vanishing factors involve only ratios of untouched letters,
because only those are angular. Choose independent local radial,
common angular and remaining angular log directions. The common
angular direction translates all untouched letters uniformly,
preserving their ratios. The radial direction is the root direction
itself. Neither differentiates a vanishing factor. The radial log
derivative of the scalar is therefore the scalar times a function
with nonzero constant (the radial exponent). At a putative place
over the wall this forces scalar limit zero. But then the common
angular derivative also tends to zero. The common angular direction
is nonzero modulo the root direction, contradicting the generic
wall target. This uses the full character, and applies when the
additional character has zero labels.

## Checks and remaining question

Run [the root-wall check](tools/check_paired_a_return.py) with
Sage Python. It tests the orientation reduction in rank three
and independently compares the pin test with ordinary character
values via Jacobi–Trudi, including both sufficient families.

The bit now admits an angular test, and may be discarded whenever
all the necessary labels fail (2), or under the persistent-factor
argument. For a list these assertions concern the **possible
enlargement on forgetting the marking**, independently of the
ordered subgroup. We have no proof that the bit always disappears
modulo that subgroup. In particular a vanishing tail determinant at
an inversion label gives neither an escaping place of odd order
nor proof that the corresponding count is odd. Proving universal
vanishing or exhibiting a genuine extra return for an irreducible
is still open here.
