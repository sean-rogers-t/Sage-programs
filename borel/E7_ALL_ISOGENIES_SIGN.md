# Arithmetic translation on the E7 double covers

## 1. Result and assumptions

In the [isogeny problem](E7_ALL_ISOGENIES.md) for E7 the
full double power covers have one possible arithmetic ambiguity.
When a list of twisted entries has a relation on its geometric
translation totals, an arithmetic automorphism could in principle
change that relation by a constant bit. The following argument
eliminates this ambiguity. It uses a generic pole, with **all**
orders and all their multiplicities. There is no assumption
that the pole is controlled by nonsingular facets.

Work over \(\mathbb Q\) in the split trace frame. Use only the
faithful entries for now, indexed by a finite set \(I\), in
the setting of the [classification](E7_ALL_CLASSIFICATION.md).
For each entry use the full double power cover \(x\mapsto t=x^2\)
of the simply connected torus \(T\). Put
\[
      N=Q^\vee,\quad U=N/2N=T[2],\quad
      b=2\omega_7^\vee\bmod 2N,\quad
      z=(2\omega_7^\vee)(-1),\quad z'=(2\omega_7^\vee)(i).
\]
Write \(j(x)=z'/x\) and \(D=U\oplus\mathbb F_2 j\) for the deck
group acting on each lifted packet. There are \(p_i\) packets
in entry \(i\), each with the two effective points \(t,z/t\).
The geometric packet counts are even. Use the ordered
translation-total subspace from the isogeny theorem,
\[
                    B=U\otimes J_0+\langle b\rangle\otimes J_1
                  \subset U\otimes\mathbb F_2^I,\qquad J_0\subset J_1.
                    \tag{1}
\]
Here \(J_1\) is spanned by all binary rows of oriented escape
orders, and \(J_0\) by the rows at primitive normals whose class
is different from \(b\). Formula (1) and the simultaneous choice
of origins for which all geometric Weyl returns have total
in \(B\) are checked in the
[geometric audit](E7_ALL_ISOGENIES_REVIEW.md), §§5–6.

**Theorem (project deduction).** In these same origins the
arithmetic translation totals lie in \(B\). The action on
\(D\) from the constants is exactly the coefficient action
\[
                    u\longmapsto u,\qquad
                    j\longmapsto j+\delta_\sigma b,\qquad
                    \sigma(i)=(-1)^{\delta_\sigma}i .
\]
Thus the geometric total equations have no further arithmetic
translation term. In particular after adjoining \(i\) there
is no arithmetic enlargement on the ordered double covers.
The proof works simultaneously for arbitrary lists and then
over any split characteristic-zero ground field. The arithmetic
of individual specialized targets is a different problem.

### Reduction to binary tests

The total of the flip bits is zero, including arithmetically,
by the [original arithmetic lift](E7_ALL_LIFTS_REVIEW.md), §6.
Thus the total belongs to \(U^I\), and the coefficient action on
this total is trivial. For each constant automorphism
\(\sigma\) choose a lift fixing the ordered target coordinates.
Its translation total modulo \(B\) is independent of the lift
because any two differ by an ordered geometric element.
This class is Weyl fixed. Indeed the two actions on the marked
target, Weyl and constant, commute there, and changing their
order differs by an ordered geometric element. In the product
of two lifts the totals add with the linear action of the first
on the second. The Weyl lifts have zero class, and on totals
their linear action is just the ordinary Weyl action on \(U\).

Now
\[
             (U^I/B)^W=\langle b\rangle\otimes(\mathbb F_2^I/J_1).
                    \tag{2}
\]
In fact the difference by a simple reflection of a representative
of an invariant class lies in the corresponding simple coroot
line tensored with \(J_0\), by (1) and independence of the
coroot from \(b\). Modulo \(U\otimes J_0\) the representative
is therefore fixed by every reflection, and \(U^W=\langle b\rangle\).

Select any subset \(S\subset I\) whose indicator annihilates
\(J_1\). By (2) it suffices to sum the translation totals in
these entries and evaluate by \(\mu=\omega_7\), since
\(\mu(b)=1\bmod2\). For the remainder of the proof combine
exactly these entries and set \(p=\sum_{i\in S}p_i\).

## 2. The leading-coefficient test

Use a common split target \(h=y/s\), with independent indeterminate
entries of \(y\) and Puiseux coefficients in an algebraic closure
of \(\mathbb Q(y)\). For all effective inverses, with the entry
labels retained, write
\[
            t=s^v(a+\text{higher orders}),\qquad
             v\in N_{\mathbb Q},\quad a\in T(\overline{\mathbb Q(y)}).
\]
This shorthand means an expansion character by character.
No \(v\) is zero, since the target has a pole. At each fixed
\(v\) let \(\mathcal M_v\) be the multiset of leading coefficients,
\(m_v\) its cardinality with multiplicities and
\[
                           P_v(y)=\prod_{a\in\mathcal M_v}a .
\]
These are rational torus points over \(\mathbb Q(y)\), by
coefficient Galois invariance. Weyl equivariance, the mate
involution, and the substitution \(s\mapsto s/c\) give
\[
 \begin{aligned}
 P_{wv}(wy)&=wP_v(y), &m_{wv}&=m_v,\\
 P_{-v}(y)&=z^{m_v}/P_v(y),&
 P_v(cy)&=c^{-m_vv}P_v(y).
 \end{aligned}                                                   \tag{3}
\]
The vector \(m_vv\) is integral. For example the substitution
around a full turn of \(s\) preserves the multiset and the
product. Combining the three rules at \(-1\in W\) yields
\[
                         m_vv\equiv m_v b\pmod {2N}.              \tag{4}
\]

Choose exactly one vector from each pair \(v,-v\), denoting
such choices by \(v>0\). Use the same choices for all entries.
This orients every packet, giving \(p=\sum_{v>0}m_v\).
Set \(P(y)=\prod_{v>0}P_v(y)\). For every character \(m\in P_{\rm wt}\)
of \(T\), the rational function \(P(y)^m\) is a square in
\(\overline{\mathbb Q}(y)\). Here \(P_{\rm wt}\) denotes the
weight lattice to distinguish it from the product. To prove
this, choose square roots on the oriented representatives.
The product of their leading coefficients evaluated at \(m\)
squares to \(P(y)^m\). Any automorphism of the coefficient
closure over \(\overline{\mathbb Q}(y)\), fixing fractional
powers of \(s\), preserves the orientations and acts through
ordered geometric continuation. Its translation total vanishes
on summing over \(S\), by (1). Thus this product is fixed.
In particular every divisorial order of \(P(y)\) is an even
vector in \(N\).

The stronger calculation we shall prove is
\[
             \boxed{\quad P(i y)^\mu\in
                         (-1)^{p/2}\mathbb Q(y)^{\times 2} .\quad}       \tag{5}
\]
To see why precisely this sign is needed, use the target
\(h=i y/s\) with coefficient action fixing \(y\) and fractional
powers of \(s\). If \(\sigma(i)=i\), apply \(\sigma\) directly.
Otherwise follow it by Weyl return \(-1\), which inverts the
roots on \(T\). In the latter case the combined linear action
on \(D\) is the identity, since \(-1\) sends \(j\) to \(j+b\).
In the former case it is already the identity. Consequently
the total for this operation is independent of origins. In
the normalized origins its class is the ordered arithmetic
class of \(\sigma\), because the geometric Weyl lift contributes
zero modulo \(B\) and \(-1\) acts trivially on \(U\).

Use the order orientations for this calculation. Put \(R\)
equal to the product of the chosen square roots evaluated
at \(\mu\), over the selected packets. Its leading coefficient
\(r\) satisfies \(r^2=P(i y)^\mu\). If \(\sigma(i)=i\), the total
sign is \(\sigma(R)/R\), equal to its leading coefficient
\(\sigma(r)/r\). If \(\sigma(i)=-i\), inversion reverses the
order vector in every packet, so the combined operation
ends on the mate at each packet. Its translation sign is
\[
                     \frac{R}{\sigma(R)}(z'^\mu)^{-p}
                      =\frac{r}{\sigma(r)}(-1)^{p/2}.
\]
Indeed the mate lift is \(z'/x\), and \((z'^\mu)^2=-1\).
By (5) one has \(r=i^{p/2}f(y)\) with \(f\in\mathbb Q(y)^\times\).
Both signs are then \(+1\). This proves the theorem once (5)
is established.

The generic-pole test uses no specialization claim. The field
embedding sends the target coordinates to independent elements,
and the coefficient actions just used preserve the corresponding
finite sets of inverse solutions, with the indicated return of
the marking when necessary.

## 3. Divisors of leading products

Identify roots and coroots in the simply laced normalization
\((\alpha,\alpha)=2\). For any one solution in an entry, the
trace identity reads
\(d\chi_\lambda=B_\lambda(F,d\log t)\).
Differentiate with respect to \(y\) keeping \(s\) fixed and
compare the coefficient of \(s^{-1}\). One gets
\[
           d_y [s^{-1}]\chi_\lambda(t)
                         =B_\lambda(y,d_y\log a).
\]
This holds in a finite algebraic extension of the coefficient
field, by separability. Divide by the scalar making the trace
form the common normalized form, then sum at fixed \(v\).
The result says \((y,d\log P_v)\) is an exact rational
differential. Exactness follows directly since the sum of
the adjusted potential coefficients is Galois invariant.

At a prime divisor in the affine \(y\)-space where the order
vector of \(P_v\) is \(n\ne0\), this form has residue \((y,n)\).
It must vanish there. Thus the divisor is a homogeneous
hyperplane with integral normal \(n\). For each hyperplane
\(L\) choose a primitive normal \(r_L\in N\) up to sign.
Write the order vector as \(e_{v,L} r_L\) with \(e_{v,L}\in\mathbb Z\).
By unique factorization we can write
\[
 P_v(y)=u_v\prod_{L:e_{v,L}\ne0}
     \big(\operatorname{sgn}(e_{v,L})(y,r_L)\big)^{e_{v,L}r_L},
                 \qquad u_v\in T(\mathbb Q).                    \tag{6}
\]
The power in this notation evaluates an integral cocharacter.
The linear forms in (6) are unchanged if one reverses the
initial choice of \(r_L\). The sign convention ensures **exact**
Weyl transport of the factors in (6), so that
\[
     u_{wv}=wu_v,\qquad
     e_{-v,L}=-e_{v,L},\qquad
     \sum_L e_{v,L}r_L=-m_v v .                                \tag{7}
\]
The last identity uses homogeneity in (3). These arguments work
also with coincident or multiple leading coefficients.

Put \(d_L=\sum_{v>0}|e_{v,L}|\). Since \(P(y)\) has even orders
and \(r_L\) is primitive, both \(\sum_{v>0} e_{v,L}\) and
\(d_L\) are even. Also \(d_L\) is Weyl invariant by (7).
At \(i y\), the total sign factor from \(L\) in \(P(i y)^\mu\)
is \((-1)^{d_L\langle\mu,r_L\rangle/2}\). Indeed it is the
product of \(i^{\sum e_{v,L}\langle\mu,r_L\rangle}\) and
\((-1)^{\sum_{e_{v,L}<0}e_{v,L}\langle\mu,r_L\rangle}\).
The remaining power of \((y,r_L)\) is an even power.
Consequently, in rational square classes,
\[
       [P(i y)^\mu]=
       \left[\prod_{v>0}u_v^\mu\right]\,
          [(-1)^{\langle\mu,\,\sum_L(d_L/2)r_L\rangle}] .         \tag{8}
\]
In particular the expression lies in \(\mathbb Q(y)^\times\).
One must retain the constants \(u_v\) here. Divisor orders
alone do not compute this square class.

## 4. Weyl averaging reduces (8) to the root ray

Let \(\theta=\omega_1\) be the highest root, so that in simple
coroot coordinates
\[
             \theta^\vee=(2,2,3,4,3,2,1)^t,\qquad
             b=(0,1,0,0,1,0,1)^t\bmod 2.
\]
We use the following elementary properties, with a
[lattice checker](tools/check_e7_all_isogenies_sign.py) below.

* The fundamental coweight orbit sizes in E7 are
  \(126,576,2016,10080,4032,756,56\).
  The orbit size of a dominant nonzero vector is divisible by
  every fundamental size in its support, by inclusion of the
  corresponding parabolic stabilizers. Consequently an orbit
  **modulo opposite vectors** has even size unless the vector
  is proportional to a root.
* If \(m_v\) is odd, (4) makes the orbit of \(v\) modulo signs
  divisible by four. Indeed move \(m_v v\) to the dominant
  chamber. This integral vector reduces to \(b\). All its Dynkin
  labels are even and its half is outside the coroot lattice.
  Hence some node \(2,5,7\) occurs in the support. Each of the
  corresponding fundamental sizes is divisible by eight.
* The nonzero orbits on \(U\) have sizes \(1,63,63\). Therefore
  any Weyl-equivariant \(U\)-valued function on an even-sized
  transitive Weyl set sums to zero. Each value occurs an even
  number of times. This also applies to \(U\otimes X\) with
  \(X\) a trivial binary vector space, by evaluating linear
  functionals on \(X\).
* The 63 positive coroots sum to \(2\rho^\vee\equiv b\pmod{2N}\).
  Indeed \(2\omega_i^\vee\) reduces to \(b\) exactly at nodes
  \(2,5,7\) and to zero at the others.
  Also \(U^{W_\theta}=\langle b,\theta^\vee\rangle\).
  This follows from the Cartan equations on rows \(2,\ldots,7\).
  The chosen \(\mu=\omega_7\) pairs oddly with both generators.

It follows that \(p/2\bmod2\) receives contributions only from
root rays, since outside those rays an even \(m_v\) occurs an
even number of times modulo signs and an odd \(m_v\) occurs a
multiple of four times. Write \(\mathcal R\) for the set of
occurring vectors on the positive ray of \(\theta^\vee\).
We may orient all root pairs using positive roots. Each stretch
on this ray contributes 63 copies, and \(m_v\) there is even.
Therefore
\[
                          p/2\equiv\sum_{v\in\mathcal R}m_v/2\pmod2.
                            \tag{9}
\]

For the constant term of (8) apply the orbit sum argument
to \(u_v\) in
\[
             T(\mathbb Q)/T(\mathbb Q)^2
                  = U\otimes(\mathbb Q^\times/\mathbb Q^{\times2}).
\]
It is a function on opposite pairs by \(u_{-v}=u_v^{-1}\).
Only root stretches survive. At one such \(v\in\mathcal R\)
each binary coordinate of its square class is a vector
in \(\langle b,\theta^\vee\rangle\). Summing its 63 translates
over the root pairs sends each of \(b,\theta^\vee\) to \(b\).
Since \(\mu\) pairs oddly with both, the result evaluated by
\(\mu\) is simply the original coordinate evaluated by \(\mu\).
In particular
\[
                  \left[\prod_{v>0}u_v^\mu\right]
                    =\prod_{v\in\mathcal R}[u_v^\mu].             \tag{10}
\]
This is a statement about **rational** square classes, including
the valuations at all finite primes.

Apply the same argument to the hyperplane normals modulo two,
with Weyl-invariant coefficients \(d_L/2\bmod2\). Here primitive
normals within one orbit are taken up to sign. Only the root
hyperplanes can contribute. For \(H=\theta^\perp\) put \(d_H=0\)
if it is absent. Then
\[
               \left\langle\mu,\sum_L(d_L/2)r_L\right\rangle
                                 \equiv d_H/2\pmod2 .              \tag{11}
\]

### The exponent at the root hyperplane

If \(v\perp\theta\), reflection in \(\theta\) fixes \(v\) and
takes the order vector at \(H\) to its negative. Thus
\(e_{v,H}=0\). Otherwise orient \(v\) by positive pairing with
\(\theta\) in the sum of absolute values. The group \(W_\theta\)
is the Weyl group of D6 on nodes \(2,\ldots,7\).
Its fundamental orbit sizes in that order are
\[
                            32,32,240,160,60,12 .
\]
Every nonzero vector in its reflection space has orbit size
divisible by four. Every noncollinear \(v\) under consideration
has such a nonzero projection, and \(|e_{v,H}|\) is constant
on its \(W_\theta\)-orbit. Consequently
\[
                         d_H\equiv
                   \sum_{v\in\mathcal R}|e_{v,H}|\pmod4.          \tag{12}
\]

For \(v\in\mathcal R\) write \(v=(a/d)\theta^\vee\), with
\(a,d\) positive and coprime. We shall see in §5 that
\(m_v=2dr\) with \(r\) integral. In the homogeneity identity
of (7) pair with \(\theta\), using \(r_H=\theta^\vee\).
Every orbit of \(L\ne H\) contributes a multiple of eight.
For this assertion ignore terms with \((\theta,r_L)=0\) and
orient the others by \((\theta,r_L)>0\). The D6-orbit sizes
are divisible by four as above. If \((\theta,r_L)\) is odd,
the size is divisible by 32. Indeed write \(r_L\) after D6
dominant transport in simple coroot coordinates \(k_i\).
Then \(k_1=(\theta,r_L)\), and the sum of Dynkin labels at
nodes \(2,3\) equals
\(2k_2+2k_3-2k_4-k_1\). One of these first two D6 nodes
must occur in the projected support. Their fundamental sizes
are both 32. This proves
\[
                 2e_{v,H}\equiv -4ar\pmod8,\qquad
                       |e_{v,H}|/2\equiv ar\pmod2 .               \tag{13}
\]

## 5. The root-ray constant from the angular adjoint torus

Fix that same \(v=(a/d)\theta^\vee\). On the multisets
\(\mathcal M_v\), the operation \(t(s)\mapsto zt(-s)\)
acts by multiplying the leading coefficient by
\[
                       c=z\,\theta^\vee(\exp(\pi i a/d)).
\]
Here a compatible choice of the half-turn on fractional powers
is made. The equality of targets follows from \(F(zt)=-F(t)\).
The element \(c^2\) generates the \(d\)-torsion in the root
torus \(\theta^\vee(\mathbb C^\times)\). In the angular torus
\(\bar T=T/\theta^\vee(\mathbb C^\times)\) the image of \(c\)
is the nontrivial \(\bar z\). For example the angular character
\(\beta=\omega_7-\alpha_1\) pairs to zero with \(\theta^\vee\)
and takes value \(-1\) on \(z\). Hence \(c\) has order \(2d\).
The multiset is constant in multiplicity on its orbits, proving
\(m_v=2dr\). Both cyclic subgroups \(\langle c\rangle\) and
\(\langle c^2\rangle\) are Galois stable, as the two lifts
of the angular sign in this description differ only by
radial \(d\)-torsion. Equivalently every cyclotomic automorphism
takes \(c\) to a unit power of \(c\).

Use the quotient multisets with each orbit counted with its
common multiplicity. Define two angular products
\[
 \begin{aligned}
   A_v&=\prod_{\mathcal M_v/\langle c^2\rangle}\bar t
                         &&\in\bar T(\mathbb Q(y)),\\
   D_v&=\prod_{\mathcal M_v/\langle c\rangle}[\bar t]
                         &&\in(\bar T/\langle\bar z\rangle)(\mathbb Q(y)).
 \end{aligned}
\]
Here \(t\) denotes a **leading coefficient** representative.
The products are rational and \(W_\theta\)-equivariant since
\(W_\theta\) fixes \(c\). Put
\(q:\bar T/\langle\bar z\rangle\to\bar T,\ [x]\mapsto x^2\).
Pairing the two angular representatives in each larger orbit
gives
\[
                            A_v=\bar z^r\,q(D_v).                \tag{14}
\]

The torus of \(D_v\) is the adjoint D6 torus. Indeed its
character lattice is
\[
                  Q\cap(\theta^\vee)^\perp
                     =\bigoplus_{j=2}^7\mathbb Z\alpha_j .
\]
It has no nonidentity \(W_\theta\)-fixed point, since each
of these simple roots is a reflection difference of a
neighbor in D6. The projection of \(P_v\) to that torus is
\(D_v^{2d}\). In particular the divisors of \(D_v\) occur
only among the \(L\) of (6). For each such divisor factor
\(D_v\) using its integral order vector and the **same**
linear form \(\operatorname{sgn}(e_{v,L})(y,r_L)\) as in
(6). These forms transform exactly under \(W_\theta\).
The remaining constant torus point is therefore fixed by this
group, and equals one. The same factorization for \(q(D_v)\)
also has constant one. This is where the sign convention in
(6) is needed.

Let \(\epsilon=a+d\bmod2\) and \(\eta=d\mu-\epsilon\beta\).
Since \(\langle\mu,\theta^\vee\rangle=1\) and \(\mu(z)=-1\)
in multiplicative character notation, the character \(\eta\)
is trivial on \(c\). Multiplication within the \(c^2\)-orbits
gives
\[
       P_v^\mu =
           \left(\prod_{\mathcal M_v/\langle c\rangle}t^\eta\right)^2
                           (A_v^\beta)^\epsilon .                \tag{15}
\]
Indeed on each smaller orbit the product of the \(\mu\)-values
is \((-1)^{d-1} t^{d\mu}\), and there are \(2r\) such orbits.
The \(\eta\)-values agree on both members of each larger
angular pair. The product inside the square is rational.

Use (14) in (15) and the just established constant-one
factorization of \(q(D_v)\). After division by the indicated
powers of the common linear forms, any remaining powers in a
rational square are even. Unique factorization over
\(\mathbb Q\) therefore yields the exact constant square class
\[
                            [u_v^\mu]=[(-1)^{(a+d)r}].           \tag{16}
\]
In particular no square root of two, or of another prime,
has been discarded in reducing the sign.

### Cancellation

For this stretch, (10) and (16) give the sign exponent
\((a+d)r\). Equations (11)–(13) add \(ar\). The sum is \(dr\)
modulo two, precisely the \(m_v/2\) contribution in (9).
All other directions have already canceled. This proves (5)
and the theorem.

## 6. Interpretation and reproduction

The argument proves triviality of the arithmetic discrepancy
on the simultaneous full doubles. It does not assert that
the geometric subspace \(B\) vanishes. It also does not
assert trivial coefficient action on the deck group. In
particular over a field omitting \(i\) the ordered group can
see the exchange \(j\leftrightarrow j+b\). Forgetting a Weyl
marking may identify a linear action with one already supplied
by that marking. On other finite isogenies the binary total
is the image of this one, using a common refinement with
the double covers. The actual linear action on the larger
deck groups must still be computed on those covers.

For split equations over a general characteristic-zero field
the geometric group is unchanged by extension of algebraically
closed constants. The arithmetic permutations restrict to
those over \(\mathbb Q\), with the indicated residual
coefficient action, since the equations and all lattices
are split over \(\mathbb Q\). The asserted upper bound
therefore persists and the geometric subgroup still occurs.

Run the following exact finite checks with assertions enabled.

~~~sh
python -B tools/check_e7_all_isogenies_sign.py
~~~

They verify the lattice facts, orbit divisibilities, the
root-ray witness and the elementary parity identities. The
Puiseux, residue and constant calculations above are the
proof for arbitrary highest weights. This argument is an
internal deduction from the geometric classification and
the cited lifting inputs.
