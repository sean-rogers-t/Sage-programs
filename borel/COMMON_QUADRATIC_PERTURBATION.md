# One shared perturbation gives independent symmetric inverse groups in every simple type

## 1. Statement

Let \(G\) be any simply connected complex simple algebraic
group, \(T\) a maximal torus, \(W\) its Weyl group and \(r\)
its rank. Let \(V_j=V(\omega_j)\) be the fundamental
representations. Take any finite list \(U_1,\ldots,U_k\)
of finite-dimensional algebraic representations, allowing
zero. Identify entries whose characters differ by a constant,
equivalently those having the same multiplicities of all
nontrivial irreducibles. For nonnegative integers \(a_j,n_j\)
form
\[
       R=\bigoplus_{j=1}^r
          \left(V_j^{\oplus a_j}\ \oplus\
                (V_j\otimes V_j)^{\oplus n_j}\right),
                       \qquad \rho_i=U_i\oplus R .                \tag{1}
\]

**Theorem (project deduction).** On a nonempty Zariski open
of the \(2r\) multiplicities, simultaneously for every
integral point in that open with nonnegative coordinates,
the trace-normalized Springer–Cayley maps of the \(\rho_i\)
have the following properties.

1. For **each** nonconical divisorial branch on the ordered
   Cartan there is exactly one critical inverse over its
   general point. It is an ordinary fold. No other entry has
   this branch. Each map has at least one such branch.
2. Writing \(N_i\) for the generic number of actual inverses
   of the \(i\)-th map, the geometric group on one common
   moving target is \(\prod_i S_{N_i}\). This holds over
   the ordered Cartan, simultaneous quotient and Lie algebra.
   The common Weyl marking adds an independent factor.
   Identified copies have diagonal action.

The same \(R\) is used in every entry. No mixed products
\(V_j\otimes V_l\) with \(j\ne l\) are required. For a
fixed list the condition has density one in nonnegative
integer boxes by the polynomial zero bound. One can also
choose a positive integral direction on which all but
finitely many positive integer multiples work, by choosing
a point in the open. The exceptional set is not made explicit.

This gives a uniform theorem for reducibles, including
adding \(R\) to any fixed list of irreducibles. It gives
no specialization at \(R=0\). The
[exceptional irreducible classification](EXCEPTIONAL_ALL_CLASSIFICATION.md)
requires separate arguments. A central packet constraint
present before adding \(R\) need not survive.

The [independent review](COMMON_QUADRATIC_REVIEW.md)
checks the parameter and normalization arguments and
extends the existence result to connected reductive groups
of positive rank using suitable characters in place of
the fundamental modules. Section 7 below compares the
new maps to the original inverse problem on the same target.

## 2. Coordinates

Put \(u_j=\chi_{V_j}\), \(m_j=u_j(1)\),
\(P_i=\chi_{U_i}\), \(b_j=2n_j\), and use arbitrary complex
parameters \(a_j,b_j\) in the proof. Write
\[
              R(u)=\sum_j(a_j u_j+b_j u_j^2/2),\qquad
              \Phi_i=P_i+R .
\]
By [Steinberg, §6](https://www.numdam.org/item/PMIHES_1965__25__49_0.pdf#page=15)
the quotient \(u:T\to T/W=\mathbb A^r\) is finite with
these coordinates. In particular \(P_i\) is a polynomial
in \(u\). Keep the free locus where \(du\) is invertible.

Choose an invariant nondegenerate form to identify Cartan
targets with covectors. Write \(D\) for log differentiation
and \(c(P)\) for the scalar of the Hessian at 1 in this form.
First derivatives there vanish by Weyl invariance. For
characters this scalar is the trace scalar. Thus on the
parameter open where \(c_i\ne0\) the
[Kostant–Michor map](https://arxiv.org/pdf/math/0109066)
in [Rogers's coordinates, Theorem 1](https://arxiv.org/pdf/1701.01538)
is
\[
         F_i=D\Phi_i/c_i,\qquad
         c_i=c(P_i)+\sum_j c(u_j)(a_j+m_j b_j).                 \tag{2}
\]
Every map is étale at 1 above zero on this open.

Use local log coordinates \(x=\log t\), and write \(x_j\)
for the **vector** \(\partial x/\partial u_j\),
\(x_{jk}=\partial^2 x/\partial u_j\partial u_k\).
These derivatives are rational on \(T\) and Weyl equivariant.

**Logarithmic inverse lemma.** Every \(x_{jk}\) is nonzero
as a rational vector. Indeed \(x_j\) has trivial stabilizer
at a generic point. If its image were in the union of the
fixed spaces of nonidentity elements of \(W\), irreducibility
of the torus would put it in a single proper linear space.
The span of the image is Weyl invariant, nonzero and hence
the full reflection representation. It follows by Galois
theory that the components of \(x_j\) generate \(\mathbb C(T)\)
over \(\mathbb C(u)\). If their derivatives in \(u_k\)
all vanished they would be algebraic over the field of the
other \(u\)'s. This follows by differentiating their monic
minimal polynomials. Embed the resulting extension into
\(L(u_k)\) where \(L\) is an algebraic closure of the field
of those other coordinates. The torus letters and their
inverses are integral over \(L[u_k]\) by finiteness of the
quotient. They would all belong to \(L[u_k]^\times=L^\times\),
contradicting the variation of \(u_k\).

## 3. The universal critical determinant

Consider one entry and work first before dividing by its
trace scalar. On the product of the free torus and all
parameters one may replace the \(a_j\) by the covector
\(y=D\Phi_i\). In fact
\[
             a_j+b_j u_j+\partial_j P_i=y(x_j)
\]
solves uniquely for them. In the \(u\)-frame the matrix
of the log Hessian, by the chain rule, is
\[
                 C+\operatorname{diag} b,\qquad
         C_{jk}=\partial_{jk}P_i-y(x_{jk}).                     \tag{3}
\]
Over \(\mathbb C(T)(y)\) all off-diagonal entries of \(C\)
are nonzero by the lemma. The determinant is irreducible
and reduced in the independent \(b_j\). Indeed each variable
has degree one and the top product has coefficient one.
A factorization would partition the variables. Across a
partition the coefficient omitting \(b_j,b_k\) would be
the product of the two coefficients omitting just one.
But these are \(C_{jj}C_{kk}-C_{jk}^2\) and
\(C_{jj}C_{kk}\), respectively. For \(r=1\) the determinant
is linear. The unit top coefficient excludes any additional
divisor pulled back from the \(t,y\) base.

Consequently the universal critical hypersurface on the
free torus is irreducible and reduced. At its generic point
the kernel line \(v\) in log coordinates has
\(v_j=du_j(v)\ne0\) for every \(j\), since no principal
cofactor vanishes identically there. Moreover \(t,y,[v]\)
are free generic parameters on this hypersurface. In fact
(3) solves for the \(b_j\) by dividing the negative of
the \(j\)-th entry of \(C(v_k)_k\) by \(v_j\), and then
for all \(a_j\). This identifies dense opens.

There must be a divisorial image dominating the parameters
with nonconical general fiber image. Here are the details.
For each fixed set of parameters with \(c_i\ne0\), the
map has a section near zero. Precompose with squaring on
\(T\). This connected cover still has a section near zero
and has degree at least \(2^r\). Its nonproper divisors
are homogeneous hyperplanes by [logarithmic residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md),
since it too is a scalar times a log gradient. The
[conical inertia lemma](CONICAL_INERTIA_THEOREM.md)
therefore forces a nonconical branch. Squaring is finite
étale on \(T\), so the original gradient already has this
branch. Its general target has trivial Weyl stabilizer,
so by equivariance every inverse lies on the free torus.
Thus the universal critical hypersurface just obtained
dominates the parameter space and maps generically finitely
to its image divisor in parameter-target space, by the
fiber dimension bound. This also shows that imposing
\(c_i\ne0\) does not remove the hypersurface.

By separability the restriction to the critical divisor
has full tangent rank at a general point. The full map
retains the parameters, and its determinant vanishes
simply on the critical hypersurface. Its kernel thus has
dimension one, transverse to the hypersurface. These
conditions give an ordinary fold, also with the parameters
fixed. Indeed the kernel has zero parameter component, and
in the remaining scalar equation after implicit elimination
the second derivative is nonzero.

## 4. The normal determines a single critical inverse

At a general point of the universal image divisor, the
normal to the target slice is the kernel \(v\) of the log
Hessian by symmetry. Write \(h=F_i(t)\). In the total space
the tangent equation, for any variation \(S\) of \(R\), is
\[
         \langle\delta h,v\rangle
             =\big(D S(t)(v)-c(S)\langle h,v\rangle\big)/c_i .  \tag{4}
\]
Here we used the derivative of the denominator in (2).
If two critical inverses dominate this same image, use
the same representative of their common normal. In the
case of the same map the denominator and the corrections
in (4) agree. Taking \(S=u_j,u_j^2/2\) therefore recovers
the same \(v_j\) and \(u_j v_j\) on both inverses. Every
\(v_j\ne0\), so all \(u_j\) agree. The two points are Weyl
conjugate, hence equal since \(h\) has trivial stabilizer.
This proves generic degree one on the critical divisor.

## 5. Why different entries cannot share a branch

Suppose the universal image divisors for \(P_i,P_l\) agree.
Rescale to the maps associated to
\[
                      R+\epsilon P_i,\quad R+\epsilon P_l .
\]
For \(\epsilon\ne0\) this is just substitution of
\(R/\epsilon\) into the original normalized maps, keeping
the same target. Use a general fold for \(R\) alone at
\(t\) with target \(h\) and kernel \(v\), as in §§3–4.
Continue the first fold in \(\epsilon\), with \(R\) fixed.
The remaining \(r-1\) fold coordinates
may be chosen generally. More formally, work near the
generic point on the critical hypersurface at zero. Solve
the determinant for one local source coordinate using
transversality. Keeping the remaining coordinates and \(R\)
generic gives a dominant parameterization for the moving
critical locus, since for nonzero \(\epsilon\) that locus
is irreducible by §3 and the dimensions agree. The assumed
coincidence provides a critical lift \(t'\) for the second
map after a Puiseux extension. It has the same moving target
\(h_\epsilon\) and the same normal \(v_\epsilon\to v\).

We must justify that the second lift limits to the first
point. Put \(d_j=c(u_j)\), \(\nu=\langle h_\epsilon,v_\epsilon\rangle\)
and \(C_i=c(R)+\epsilon c(P_i)\), with \(C_l\) defined
likewise. In the following formulas the unprimed coordinates
belong to the first moving lift and the primed ones to the
second. Write \(v_j=du_j(v_\epsilon)\) on each, using primes
on the second evaluation. Formula (4) for the parameters of
\(R\), followed by subtraction of \(m_j\) times the first
test from the second, gives
\[
   \frac{v_j-d_j\nu}{C_i}=\frac{v'_j-d_j\nu}{C_l},\qquad
   \frac{(u_j-m_j)v_j}{C_i}=\frac{(u'_j-m_j)v'_j}{C_l}.
\]
Both denominators have the same nonzero limit. Therefore
\(v'_j\) tends to the same nonzero value as \(v_j\), and
\(u'_j\) tends to the limit of \(u_j\). The quotient is
finite, so the second torus lift has a limit and it belongs
to the same Weyl orbit. Its unperturbed target has trivial
stabilizer, forcing that limit to be \(t\).

Finally differentiate the equality of target values along
the common arc, pairing with \(v_\epsilon\). Both moving
source derivatives drop out **identically**, even with
fractional powers, by their kernel equations. Passing to
the limit gives
\[
             D(P_i-P_l)(t)(v)
                        =c(P_i-P_l)\langle h,v\rangle .          \tag{5}
\]
For \(R\) alone the parameters \(t,y,[v]\) from §3 are
independent, but \(h=y/c(R)\) depends on all three.
We now account for that dependence.

For \(R\) alone (2)–(3) give
\[
           c(R)=\sum_j d_j\left(y(x_j)
             +(m_j-u_j)\frac{\sum_k y(x_{jk})v_k}{v_j}\right).
\]
If \(r\ge2\), for fixed generic \(t,y\) this expression
has a genuine simple pole along every \(v_j=0\). Indeed
\(d_j\ne0\), \(u_j\ne m_j\) generically, and for \(k\ne j\)
the vector \(x_{jk}\) is nonzero by §2. Thus
\(\langle h,v\rangle=y(v)/c(R)\) restricts to zero on
each coordinate hyperplane. Since (5) is an identity in
free \(v\), the linear form on the left vanishes on each
of these hyperplanes. Two distinct ones already force it
to vanish identically. Hence \(P_i-P_l\) is constant.

In rank one use \(u=t+t^{-1}\), \(s=t-t^{-1}\), \(x=\log t\).
Then \(x_u=1/s,\ x_{uu}=-u/s^3\). Thus
\[
       c(R)=d_1 y\,2(u-2)(u+1)/s^3,\qquad
       h=s(u+2)/(2d_1(u+1)).
\]
The left side of (5) in the unit log direction is \(s\)
times a polynomial in \(u\). The right side would have a
pole at \(u=-1\) unless \(c(P_i-P_l)=0\). Equation (5)
again makes the difference constant. This contradiction
completes branch separation in every rank.

## 6. Fixed parameters and inverse permutations

The universal bad subsets for the rank, fold and uniqueness
conditions have smaller dimension in each critical image,
as do intersections of different image divisors. On a
nonempty parameter open their fibers have dimension at most
\(r-2\), or are empty, by the fiber dimension theorem. This
allows the critical fibers at fixed parameters to have several
components. Every nonconical branch still has exactly the
one fold over a general point. Escapes and nonfree torus
points have only conical divisorial images, as in §3.
Thus each nonconical meridian on the common good open
acts by a single transposition on just one entry.

For each entry the normal subgroup generated by its
nonconical meridians is transitive by the conical inertia
lemma. Transpositions along a connected graph generate the
symmetric group. In the simultaneous group the same
transpositions and their conjugates have support in just
the chosen entry, since shrinking an open does not decrease
monodromy. This proves the product, with no classification
of finite simple groups required here.

For a regular semisimple target any group inverse centralizes
that target by equivariance. A Weyl marking therefore gives
a unique representative on the torus. The maximal ordered
product persists on forgetting the marking, and the full
marking group gives an independent factor. Passage to the
Lie algebra is by the geometrically integral generic
adjoint orbit. This proves the theorem.

## 7. Independence of a preassigned inverse problem

**Corollary.** Fix in advance any finite separable extension
of the target function field, for any of the three bases in
§1. After possibly shrinking the parameter open, the product
in §1 is unchanged by this field extension. In particular,
if the original maps of the nontrivial \(U_i\) have joint
group \(H\), the common target for the original **and**
perturbed list has joint group
\[
                               H\times\prod_i S_{N_i}.
\]
No assumption on the internal dependencies of \(H\) is needed.
The parameter open may depend on the fixed extension.

First work on the ordered Cartan, replacing the fixed extension
by its normal closure. On a dense open it defines a finite
étale cover. Its complement has only finitely many divisorial
components. No universal moving critical image in §§3–4 can
be the product of parameter space with a fixed such divisor.
In fact for the centered square variation
\(S=u_j^2/2-m_j u_j\) the normal displacement in (4) is
\[
                         (u_j-m_j)v_j/c_i\ne0
\]
at the generic point. A constant divisor would have zero
normal displacement for every parameter direction. Thus
intersections with any of the fixed divisors have smaller
dimension, and for generic parameters none contains a
nonconical branch component. A small meridian at a general
point of any such component acts trivially on the fixed
cover, as well as on the other entries. The conjugates of
these swaps still generate the full separate symmetric
groups. Projection onto the old group is surjective. This
gives the product by inclusion of its full new factor.

For the quotient, first enlarge the fixed extension to
include the Weyl marking. This reduces to the ordered case.
For the Lie base take the same marking. Over the regular
semisimple open the marked base is \(G/T\times V_{\rm reg}\),
and the new inverse problem is pulled back from the second
factor. A fixed bad divisor can contain a whole product
\(G/T\times B\) for a branch component \(B\) only if it
equals that product on this open, by dimensions. The finitely
many such fixed components can be avoided as above. The
meridians taken at general points of the products give
the same swaps, and projection of the marked fundamental
group to the ordered one gives the full conjugating group.
This proves independence after marking and hence also
before marking. Enlarging the fixed extension first also
proves the assertion simultaneously for any fixed finite
collection of auxiliary covers.

For instance the [exceptional classification](EXCEPTIONAL_ALL_CLASSIFICATION.md)
specifies \(H\) including the E6 total condition and the E7
pair condition. One loop can realize any allowed original
operation while fixing every perturbed inverse, and conversely.
This comparison works at common generic parameters. It makes
no assertion that one can continue a loop through every
intermediate value as the summands are switched off.
