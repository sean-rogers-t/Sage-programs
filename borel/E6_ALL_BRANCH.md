# From a determinant width to symmetric E6 packet monodromy

## Statement and scope

Work on the ordered complex Cartan of the simply connected group of
type E6. The [trace construction](https://arxiv.org/abs/math/0109066)
and [explicit torus formula](https://arxiv.org/abs/1701.01538)
give \(F=D\chi_\lambda\) up to a fixed invertible linear map, with
logarithmic derivatives. Use the effective torus of character lattice
\(M=Q+\mathbb Z\lambda\), \(Q\) the root lattice. Its degree \(p\)
is the number of inverse packets. In E6 no further inversion
identification occurs. Take any nonzero dominant integral
\(\lambda\). We only need to treat the 45 supports outside the
[simple-vertex](WALL_FACE_SIEVE.md) and
[ray](EXCEPTIONAL_WALL_SESSION.md) results. Here and below a string
like 125 denotes the set of active Bourbaki nodes.

Put \(J=\det D^2\chi_\lambda,\ P=\operatorname{conv}(W\lambda)\).
Consider its first layer at the active valuation, equation (1) below.
Mark every component of that layer furnishing a nonconical
divisorial branch on a radial slice, as defined below. Let \(K\)
be the product of the **distinct** global Laurent primes of \(J\)
carrying those components, together with any of their distinct Weyl
translates. Use the root lattice after stripping \(t^{6\lambda}\).
Equivalently include all lifts to the effective lattice.

**Width implication.** Assume the following two inputs.

* For the eight supports tabulated in §1 up to opposition, except
  balanced 16, the only first-layer component giving a nonconical
  branch is the one through the reciprocal-mass fold in §3.
  This holds, for example, if the determinant is irreducible
  after removing contracted factors. No such input is needed
  for the defining cases or balanced 16.
* Either \(w_u(\mathcal N(K))\ge5w_u(P)\) for some nonzero
  covector \(u\), or all nonconical global branch divisors have
  ramification only on the primes of \(K\). Here \(w\) denotes
  width and \(\mathcal N\) the Newton polytope.

Then the ordered geometric group on packets is \(S_p\), for
**arbitrary** positive labels on the support. It stays symmetric
on the simultaneous quotient and Lie algebra. This deduction uses
the earlier project [adjunction argument](WALL_ADJUNCTION.md),
[conical inertia](CONICAL_INERTIA_THEOREM.md),
[orbital argument](DOUBLE_TRANSITIVITY_THEOREM.md),
[configuration bound](REGULAR_ALTERNATING_THEOREM.md) including
the finite doubly transitive classification cited there, and
[E6 parity](WALL_FOLD_E6_PARITY.md). The [vertex theorem](E6_ALL_VERTEX.md) supplies the first
input. Of the eight rows only 125 has another first-layer
factor. There its angular factor kills both masses 2 and 5,
forcing a linear condition on the projected active output and
thus furnishing no nonconical branch. For the defining supports
§2 excludes nonconical ramification from vanishing angular
factors or vanishing sums of the attached masses. Thus in the
notation of that theorem the only prime we need to put in
\(K\) is the one **carrying** its residual \(K_0\).
A nonconical branch on each slice necessarily occurs by
conical inertia and the degree bounds in §§4–6. The global
width test is addressed [separately](E6_ALL_SIEVE.md). We make no assumption that
an actual global branch has a unique ramified point.

## 1. The leading map

Write \(a_i=[\alpha_i]\lambda\) for the positive simple-root
coefficients, \(S\) for the active set, \(\ell\) for its indicator,
\(H=\sum_{i\in S}a_i\), \(q=[M:Q]\in\{1,3\}\),
\(g=\gcd_i(qa_i)\), and \(\nu=q\lambda/g\) primitive in \(Q\).
Set \(t^{-\alpha_i}=\epsilon^{\ell_i}z_i\). In the root variables,
write \(z^\eta\) for a monomial using simple-root coordinates.
By the [first-layer formula](WALL_DET_NEWTON.md) the character after
stripping its vertex begins \(1+\epsilon U+\cdots\), where
\[
 U=\sum_{\ell(\gamma)=1,\ \gamma>0\ {\rm root}} z^\gamma,\quad
 W_1=DU,\quad M_1=D^2U,\quad
 K_{\rm init}=\lambda^t\operatorname{adj}(M_1)\lambda .       \tag{1}
\]
The last expression is the first determinant up to a scalar.
The first sum has multiplicities one by the Weyl formula grouped
over the inactive Levi. The first active reflection lowers the
shifted weight by at least two active units, so only the
denominator contributes at order one.

Write \(\beta_i\) for the orthogonal projection of \(\alpha_i\)
perpendicular to the inactive roots and \(p_i=z^{\beta_i}\) on a
finite monomial cover. Then \(\lambda=\sum_{i\in S}a_i\beta_i\).
Each inactive connected component is called an arm here, even if
it has multiple active neighbors. In centered coordinates
\[
 U=\sum_{i\in S} B_i,\qquad B_i=p_i P_i,\qquad
 P_i=\prod_{h\sim i}P_{hi}.
\]
The active coordinates of \(W_1\) are the masses \(B_i\).
On an arm \(A_{n-1}\), use \(x_1\cdots x_n=1\). The attachment in
position \(k\) gives \(P_{hi}=e_k(x)\), the elementary symmetric
polynomial. Choose the orientation of the coordinates accordingly.
These are the minuscule orbits of the projections of the active
simples. On D4 use triality. The inactive root letters and nonzero
masses determine the original root point since each \(B_i\) is
\(z_i\) times a polynomial in the inactive root letters.

Call the support **defining** if on each arm independently all
attachments are the same defining character, allowing reversal of
that arm. The other supports up to opposition are as follows.

| Support | Main arm | Attached nodes and characters | Other attachment |
|---|---|---|---|
| 12 | \(A_4\) | \(1:e_1,\ 2:e_2\) | |
| 13 | \(A_4\) | \(3:e_2\) | |
| 15 | \(A_3\) | \(1:e_1,\ 5:e_2\) | \(5:A_1\) |
| 16 | \(D_4\) | \(1:\) vector, \(6:\) half-spin | |
| 125 | \(A_2\) | \(1:e_1,\ 2,5:e_2\) | \(5:A_1\) |
| 126 | \(A_3\) | \(1:e_1,\ 2:e_2,\ 6:e_3\) | |
| 136 | \(A_3\) | \(3:e_2,\ 6:e_1\) | |
| 1236 | \(A_2\) | \(2,3:e_1,\ 6:e_2\) | |

A direct root check is given in §7. The word balanced for 16
means equal Dynkin labels, equivalently \(a_1=a_6\).

Use the target \(\epsilon^{-H}(\lambda-\epsilon Y)\), identifying
the quotient by \(\lambda\) with a complement. The leading
equations are
\[
                 z^\nu=\eta,\qquad \overline W_1=Y,       \tag{2}
\]
with \(\eta^g=1\). Indeed the actual vertex coefficient has
\(q\)-th power \(z^{-q\lambda}\) and is fixed to one by the radial
output. The coefficient determines the effective lift. Divide
the complementary equations by \(\epsilon\) to obtain the
second equation in (2). If \(\lambda\) is self-dual also include
the opposite chart, inverting the source and negating the target.
Here \(q=1\), so \(\eta^g=-1\). Write \(t_0=2\) in this case and
\(t_0=1\) otherwise. There are \(b=t_0 g\) connected slices.
Scaling all active letters by \(c\) multiplies the radial
monomial by \(c^{qH/g}\) and \(W_1\) by \(c\). Thus all slices
have one common degree \(m\).

On each slice the map is the logarithmic gradient of \(U\) on
a translated torus. At angular identity take \(B_i=a_i\).
Then \(W_1=\lambda\), \(M_1\) is positive definite by span of the
first roots, and (1) is nonzero. Scaling gives an étale inverse
of zero on each slice. A nonconical branch means a divisorial
branch in \(Y\) not invariant under homotheties. Such a branch
sweeps a dense open of \(Y\) by scaling, so all tests invariant
under simultaneous scaling can use generic affine \(Y\).
Divisorial escape is conical by the
[logarithmic residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
We prove next that every nonconical branch has exactly one general
ramified inverse, an ordinary fold, **even counting all the slices**.

## 2. Defining arms by one scalar equation

Put \(A_i=qa_i/g\). For each arm let \(J_h\) consist of its
attached nodes, \(n_h\) the number of defining letters,
\(A_h^*=\sum_{i\in J_h}A_i\),
\(T_h=\sum_{i\in J_h} B_i\). The \(A_i\) and \(A_h^*/n_h\)
are positive integers. For the latter, projecting the root-lattice element
\(\nu-\sum_{i\in S}A_i\alpha_i\) into that arm gives the
negative of \(A_h^*\) times a defining weight in its root
lattice. A defining weight has order \(n_h\) modulo roots.

Represent the active target by constants \(c_i\) modulo translation
by \(A=(A_i)\). Use the parameter \(u\) with \(B_i=c_i+A_i u\).
Write \(Y_{hl}\) for the trace-zero angular target on arm \(h\).
With \(F_h=\sum_l x_{hl}\), define \(r_{hl}=T_h/n_h+Y_{hl}\).
Then \(x_{hl}/F_h=r_{hl}/T_h\). The radial equation is
\[
 R(u)=\prod_i B_i^{A_i}
 \prod_h\left(T_h^{-A_h^*}\prod_l r_{hl}^{A_h^*/n_h}\right)=\eta .
                                                               \tag{3}
\]
Conversely this determines the point on the root torus by the
ratios of the \(r_{hl}\) and the masses. Over generic parameters
there are exactly the indicated cancellations of \(B_i\) with
\(T_h\) for singleton \(J_h=\{i\}\). In particular, with
\(I_1=\{i:J_h=\{i\}\text{ for some }h\}\),
\[
                    m=\sum_i A_i+\sum_h A_h^*
                              -\sum_{i\in I_1} A_i .           \tag{4}
\]
Indeed this is the numerator degree after cancellation, exceeding
the denominator degree by \(\sum_i A_i\). Scaling \(u,c,Y\)
together scales \(R\) by that positive power. Hence a fixed
nonzero level is generically simple and avoids all finitely many
exceptional arguments, including the canceled points.

We check explicitly that the scalar chart loses no ramification
over a general **nonconical** branch. By scaling use general
\(c_i,Y_{hl}\) with the radial value allowed to vary. If a
defining sum vanishes, every attached mass vanishes, so there is
only one attached parent \(i\) and \(B_i=0\). Only one sum can
vanish there. Indeed two vanishing sums at the same parent
would give zero angular output for those singleton arms.
No other singleton arm can have that parent either, since it
would have vanishing \(T\) and nonzero defining sum, also giving
zero output. All other \(T\)'s are nonzero. At the vanishing arm
the vector \(r_{hl}\) still gives the angular letters projectively,
since it equals the defining tuple times the nonzero product
of \(p_i\) and the other attaching factors. Conversely normalize
that tuple by any local \(n_h\)-th root of \(\prod_l r_{hl}\).
The ratio \(B_i/F_h\) is exactly this root, so the parent letter
is a unit across the cancellation. These are inverse coordinates
in a neighborhood. The derivative \(R_u/R\) there cannot
generically vanish. If there is another arm its summand with
nonzero \(T\) varies with its independent angular target.
Otherwise the other active masses supply a nonzero sum of
reciprocals with independent \(c_j\), keeping \(B_i=0\).
Finally if no sum vanishes then neither can any mass, and
vanishing \(T_h\) would give zero angular output. This completes
the boundary check.

Inside the chart, the critical equation is \(R_u/R=0\).
Its differential in the angular parameters includes, up to
nonzero constants, \(r_{hl}^{-2}-r_{hk}^{-2}\) from any single
arm. Some such difference is nonzero for general directions.
For size at least three this follows from distinct \(Y_{hl}\),
and for size two it follows from \(T_h\ne0\) and distinct
\(Y_{hl}\). Thus each dominating component of the critical
equation is simple. Its projection onto \((c,Y)\) is generically
étale by characteristic zero, using any complement for \(c\).
Consequently the critical argument in \(u\) is simple, and the
critical level defines an ordinary fold. One may either use
\((R,\overline W_1)\) or restrict to a fixed radial level since
the scaling derivative changes that level by a unit.

If two critical values agree up to a constant scalar generically,
their logarithmic derivatives in the angular parameters agree.
This uses \(R_u=0\) at both arguments. Hence for all \(h,l,k\)
the differences \(1/r_{hl}-1/r_{hk}\) agree. For an arm of
size at least three, the products \(r_{hl}r_{hk}\) then agree
for all pairs, forcing the same \(T_h\), since the \(Y_{hl}\)
are distinct. Thus the arguments are equal. If every arm has
size two, distinct arguments would require \(T'_h=-T_h\)
for **every** arm. In particular
\[
 u+u'=-2\sum_{i\in J_h}c_i/A_h^*
\]
for every \(h\), impossible for two different attachment sets.
If there is only one such set, some active node is unattached.
Indeed a shared set of size greater than one on two arms
would give a cycle, and a single inactive node cannot attach to
all five active nodes. Differentiating the critical value ratio
with respect to the unattached \(c_i\) now gives \(B'_i=B_i\).
The \(c_i\) may be used independently because their common
translation only translates the argument. Thus in every case
the arguments agree. Applied after simultaneous scaling to the
finite levels in (2), this proves the assertion, including for
balanced 35.

## 3. The other attachment patterns and a valuation identity

First exclude balanced 16. Set all angular letters at the identity
and use a general reciprocal-mass point
\[
             \sum_{i\in S} a_i^2/B_i=0 .                       \tag{5}
\]
In centered coordinates \(M_1\) is diagonal on the active block,
with entries \(B_i\), and has no mixed entries there. Its angular
block is \(\sum_i B_i D^2\log P_i(1)\). For at least three masses
the \(B_i\)'s on (5) are linearly independent as functions.
In reciprocal coordinates a given \(B_i\) can have a pole while
all others stay finite. Each angular block is scalar by Weyl
symmetry and at least one attachment on it has positive variance.
Thus \(M_1\) is invertible. For two masses with one common
attachment the only obstruction is
\((a_i/a_j)^2=c_j/c_i\) for the covariance scalars. On 12 and
15 the ratios on the right are \(3/2,4/3\), impossible.
On 16 they are equal and we have excluded equality on the left.
Support 13 has just one attachment.

Let \(Z=M_1^{-1}\lambda\). At (5) its entries are \(a_i/B_i\)
in the active coordinates, zero in the angular ones. The
restricted determinant is proportional to
\(\det(M_1)\lambda^t M_1^{-1}\lambda\). The derivative of the
second factor along \(Z\) is
\(-\sum_i a_i^3/B_i^2\ne0\) generically, as one sees using real
masses. This gives a simple ordinary fold at the radial level,
with normal \(Z\) on the quotient. Since \(M_1\ell=W_1\), its
normal pairing is \(W_1^t Z=H\ne0\). Thus this is a nonconical
branch. Its properties extend to the general point of the
irreducible initial component \(K_0\) through (5). The saturation
of any component of \(K_0\) at a fixed nonzero radial level
under active scaling is dense in \(K_0\), by dimension and the
positive scaling weight. This uses homogeneity of \(K_0\),
which follows from (1) and connectedness of the scaling torus.

Suppose distinct critical points \(x,y\) occur over the generic
point of this branch, allowing different slices. Primes denote
the data at \(y\). The equality of image normals gives
\[
 y^{q\lambda}=\pm x^{q\lambda},\qquad
 W'_1=W_1+\kappa\lambda,\qquad M'_1 Z=\lambda .                 \tag{6}
\]
Indeed \(Z\) kills \(\lambda\), and \(M'_1 Z\) is proportional
to \(\lambda\) by tangency. Pairing with \(\ell\) fixes the
constant by \(W'_1\cdot Z=H\). Invertibility of \(M'_1\) is
unnecessary. By simultaneous scaling these pairs dominate
\(K_0\) in the first coordinate.

Specialize the first point to a very general point of (5) with
identity angular letters. Compactify the second torus, take
the closure of a dominant component of pairs and use a curve
through a point over that specialization, generically in the
original open. Properness supplies a point over it. Use a
normalization parameter after a finite base change, including
the angular and centered covers. We choose the first point
avoiding all nontrivial algebraic-number linear relations among the
\(B_i\) when there are at least three masses. Such points exist
by the independence just proved.

**Valuation identity.** The scalar \(\kappa\) remains bounded,
and every centered active letter \(p'_i\) has order zero.
Indeed \(U'-U=H\kappa\) by active homogeneity. Differentiating
along the comparing curve yields
\[
 H\,d\kappa
   = W_1\cdot d\log(y/x)+\kappa\,\lambda\cdot d\log x.             \tag{7}
\]
Here we used the radial equation, so
\(\lambda\cdot d\log y=\lambda\cdot d\log x\).
If \(\kappa\) has a pole of order \(m>0\), the left side has
pole order \(m+1\) and the right side at most \(\max(m,1)\),
impossible. Taking residues gives
\(\sum_i B_i\operatorname{ord}(p'_i)=0\)
since the first angular moments vanish at the identity. With at
least three masses this proves the claim. With two, use also
\(\sum_i a_i\operatorname{ord}(p'_i)=0\) and the independence
of the vectors \(B,a\) from (5). In particular \(B'_i\) and
every \(P'_i\) stay bounded. No assumption on the extent of
angular escape was made here.

**The extra singleton.** In 15 and 125 write the extra defining
sum on \(A_1\) as \(v+1/v\), and its log derivative divided by
the sum as \(m\). Its angular contribution is \(L=B_i m\)
at its sole parent. Using the active row of \(M'_1 Z=\lambda\)
in its angular row gives
\[
           a_i m'+B'_i(1-(m')^2) Z_h=0 .
\]
This follows by subtracting the product of the first moments
from the second moment, leaving the variance. On the generic
pair \(B'_i\ne0\), since the angular output \(L\) is general
and \(B'_i=B_i+\kappa a_i\), with the masses at a general
second critical point nonzero on \(K_0\). Equivalently the
latter follows because this is the only initial nonconical
component and it contains (5). Thus \(B'_i m'=L\) and
\((a_i-L Z_h)m'=-B'_i Z_h\). Now \(Z_h\to0\), so \(m'\to0\).
The extra letter tends to a sign and its sum to a nonzero unit.

**No pole in the main arm.** If there is nonzero angular
valuation, each nontrivial minuscule sum on the main arm has
some monomial pole. Its full-dimensional centered hull contains
zero in the interior. At 125, 126 and 1236 every elementary
degree \(1,\ldots,n-1\) occurs. Sort the letter valuations.
After a strict gap, the elementary sum of that initial size has
a unique maximal pole term, impossible by boundedness of \(P'_i\)
and the singleton check.

In each other case there are at most two nonconstant main
attachments. Choose the largest pole order among all their
monomials. For each affected parent the leading face sum
vanishes by boundedness and the unit property of \(p'_i\).
The main angular gradient contributions at this order sum to
zero by (6). They also sum to zero weighted by \(a_i/B_i\)
because \(Z\) has those limits in the active positions and
zero angular limit. No entry of \(M'_1\) has a larger pole.
The two limiting scalars are distinct when there are two
parents, by very general choice in (5). Each affected face
therefore has zero angular gradient. This is impossible.
Proper faces of either D4 cross-polytope are simplices. The
exposed elementary faces are monomials times a linear sum or
an elementary square on tied letters, or a single monomial.
The elementary square has no stationary torus zero since its
ordinary derivatives are the total sum minus the individual
letters. At a zero the missing radial equation follows by
homogeneity. This rules out every escape.

**The finite limit.** Now (6) in active positions forces
\(B'_i=B_i\) at the limit, so all attachments are nonzero.
Put \(m_i=D\log P_i\) in the angular variables. The angular
equations imply, at that limit,
\[
                 \sum_i B_i m'_i=\sum_i a_i m'_i=0 .            \tag{8}
\]
In 12, 13, 15, 16 and 136 the main gradients vanish separately,
using (5) or generic independence and the singleton check.
In 125 and 1236 group the duplicate attachments. The two
coefficient rows are still independent after grouping by the
linear independence on (5), so the same conclusion holds.

For 126, (8) makes the three vectors proportional. If \(e_1\)
is stationary the letters are all equal. Otherwise stationarity
of \(e_3\) is impossible since it is the sum of reciprocals.
Their proportional log gradients make the \(x_l^{-1}\) affine
linear functions of the \(x_l\). Thus the letters take at most
two values. For each partition into two distinct values, vary
their ratio after determinant-one normalization. The second
equation of (8) requires stationarity along this curve of
\(\prod_i P_i^{a_i}\), formed after clearing denominators.
It is nonconstant since the positive Laurent sums include
different powers on this curve. Thus there are only finitely
many possible ratios, depending on \(a\) alone. The first
equation of (8) for very general \(B\) rules out every such
fixed nonzero tuple of gradients.

In type A the presence of a defining attachment or its dual
now forces all inactive root letters to be one. For 13 the
stationary equation for \(e_2\) alone says
\(x_i(\sum_l x_l-x_i)\) is independent of \(i\). Apart from
the equal tuple the only possible one on five letters is
proportional to \((1,1,1,-2,-2)\) up to permutation. It has
\(|e_2|=5/4^{2/5}<10\) after normalization, impossible since
the constant parent's mass fixes the modulus of its letter and
the radial relation therefore fixes the other modulus too.
In D4 the vector gradient gives four signs. The half-spin sum
is half the sum or difference of the products of
\(x_j^{1/2}\pm x_j^{-1/2}\). Nonvanishing forces the signs all
equal, giving trivial root letters again.

Thus \(y\) tends to \(x\) on the root torus by mass reconstruction.
Opposite radial signs are impossible. For the same sign local
injectivity on the critical hypersurface of
\((z^{q\lambda},\overline W_1)\) at the ordinary fold excludes
distinct points. This proves separation. Identity (7) is
essential here, since bounded masses alone would allow angular
poles canceled by vanishing centered letters.

## 4. Balanced 16 and the lower bounds for the eight rows

For balanced 16 write \(\lambda=d(\omega_1+\omega_6)\).
Then \(g=d\) and \(\nu=2(\beta_1+\beta_6)\) is primitive in
\(Q\), with simple coefficients \(2,2,3,4,3,2\).
On \(z^\nu=1\) the exponents in (1) become exactly the D5
half-spin configuration. Indeed use the D4 vector and the
even half-spin, choosing the sign convention accordingly.
The orthogonal transformation \(I-\mathbf 1\mathbf 1^t/2\)
in four dimensions sends the vector weights to odd half-spin
weights and preserves the even ones as a set. Give the two
families last coordinates \(-1/2,1/2\), respectively, the
values assigned to \(\beta_1,\beta_6\) modulo their sum.
This is a linear isomorphism on the quotient of exponent spaces.
It identifies the actual character lattices since the first
roots generate \(Q\) by path differences and the half-spin
weights generate the D5 weight lattice by their differences
and central order four. The projected logarithmic gradient is
therefore the D5 half-spin map on this slice. By the
[half-spin theorem](SPIN_MINUSCULE_MONODROMY.md) and the
[scalar stabilizer calculation](WALL_FOLD_FUNDAMENTAL.md)
its degree is 148 with one ordinary fold over a general
nonconical branch point, and the scalar stabilizer of its
irreducible branch is precisely \(\mu_4\). Active scaling by
\(c\) carries this slice to \(z^\nu=c^4\) and scales the image
by \(c\). No two distinct slices, even including the opposite
ones, therefore share such a branch.

We next give a common lower bound in the eight rows, also valid
in balanced 16. Put \(H_0=\sum_{i\in S}A_i=qH/g\). We claim
\[
                              m\ge 4H_0 .                        \tag{9}
\]
At any angular stationary point of
\(\prod_i P_i^{a_i}\) with nonzero factors and nonsingular
logarithmic Hessian of the logarithm, set \(B_i=a_i\).
Then \(W_1=\lambda\). The Schur complement of the active
diagonal block in \(M_1\) is precisely \(\sum_i a_i D^2\log P_i\),
so \(M_1\) is invertible there. Since \(M_1\ell=\lambda\)
we have \(\lambda^t M_1^{-1}\lambda=H\ne0\). Active scaling
gives \(H_0\) distinct regular inverses of zero per slice.
We exhibit at least four different angular root tuples.
One is the identity. Keep any extra singleton at its identity.

* For at least two distinct elementary degrees use \(n-1\)
  unit letters and one letter \(s\), with simultaneous
  determinant normalization. Write \(b_k=\sum_{i:P_{hi}=e_k} a_i\)
  on the main arm, \(D_k=n-k+ks\). Apart from the factor
  \((s-1)/n\), the derivative in \(\log s\) is
  \(\sum_k b_k k(n-k)/D_k\).
  This has a simple real zero between consecutive distinct
  poles, by signs and strict decrease. All defining sums in
  use are nonzero there. The other first derivatives vanish
  by permutation symmetry. On the perpendicular subspace
  varying the first \(n-1\) letters with zero sum of log
  changes, the Hessian scalar is
  \[
    \sum_k b_k k(n-k)
       \frac{D_k-1-s}{(n-1)(n-2)D_k}
       =\frac{\sum_k b_k k(n-k)}{(n-1)(n-2)}>0 .
  \]
  One gets the scalar by varying two letters inversely,
  and the equality uses the derivative equation. The axial
  second derivative is nonzero by simplicity. Permuting the
  distinguished letter gives at least three more points.
* On 13 the unequal stationary tuple of §3 works. Before
  determinant normalization the value is \(-5\) and the
  centered second moment has rank four, verified directly
  in §7. Its ten permutations distinguish root tuples.
* On 16 use the vector letters \((s,1,1,1)\) and masses
  \(a,b\) for vector and half-spin. Write \(X=s+s^{-1}\).
  The axial derivative is
  \[
    a(s-s^{-1})/(X+6)+b(s-1)/(2(s+1)).
  \]
  Take \(X=-(4a+6b)/(2a+b)\) strictly between \(-6,-2\).
  Both sums are nonzero and the derivative has a simple
  zero. Even sign changes in the last three entries and
  permutations give vanishing transverse gradient and scalar
  Hessian \(2a/(X+6)+b/4>0\). The four positions of \(s\)
  give distinct root tuples.

In each case the extra singleton Hessian if present is nonsingular,
by its positive mass. This finishes (9).

## 5. Actual labels and internal ramification

The [conical inertia argument](CONICAL_INERTIA_THEOREM.md)
on each connected slice applies by §1. Every nonconical
meridian is a single transposition there and fixes all other
slices by §§2–4. Its conjugates, for all such branches, generate
transitively on the given slice. Thus on the selected \(b\)
slices the simultaneous geometric action is \(S_m^b\).
Taking a common smaller open does not reduce individual
projections, by perturbation of loops.

These are permutations on **actual subsets** in the full problem.
Choose finitely many compact based paths realizing the product.
At general parameter their solutions on the slices lift to
effective points by the analytic implicit theorem in the scaled
coordinates of (2). The relation on the \(q\)-th power is
equivalent to the effective torus chart with the leading
coefficient of \(t^\lambda\) fixed by the output. Clear Puiseux
powers if necessary. All chosen paths lift for one common
sufficiently small \(\epsilon\ne0\). Perturb paths and base
point off any additional bad values of the full map, keeping
continuation of the selected sets unchanged. This gives a
subgroup preserving each of the sets and acting by their
independent symmetric groups. It need not fix other labels.

We give the double transitivity step to clarify exactly where
a width bound is needed. For an orbital, meaning an orbit of the
ordered monodromy group on ordered pairs of packets, let \(A\)
be its incidence matrix. Form the column of inverse pullbacks of
a fixed nonzero invariant logarithmic six-form on the effective
torus. By the [log-trace argument](BLOCK_LOG_TRACE_THEOREM.md)
every \(A\) acts scalarly, with a constant scalar. Only top
degree is used, just as in the [F4 proof](F4_MIXED_GEOMETRY.md)
§5. Indeed the trace over the mates of one point is rational
on its torus and has at most log poles on a coordinate
compactification. At a torus prime with an escaping mate the
mate has finite gradient output. Its initial face gradient
vanishes, imposing at least one equation on the five angular
leading units. The top form therefore has zero residue. Interior
mates have zero residue as well, giving regularity on the torus.
The space of global top log forms on the compactification is
one-dimensional.

Pull the column back along the scaled target and take the
\(\epsilon\)-log residue at zero in a common Puiseux field over
general \(Y\). Every entry outside (2) vanishes. Here are the
details for arbitrary supports.

* For an inverse with valuation vector \(w\) and maximum pole
  order \(h_0\) of any weight monomial we have \(h_0\ge H\).
  Contraction with \(w\) needs five independent angular
  leading units. Any nontrivial algebraic relation invariant
  under the one-dimensional scaling for \(w\) makes the
  residue zero. This can be checked in a rational lattice
  basis adapted to \(w\). For \(h_0>H\) use vanishing of the
  leading face gradient. At equality on a face of positive
  dimension use its gradient being parallel to \(\lambda\),
  a proper constraint since two distinct weights at the
  same nonzero height cannot both lie on that line.
* At equality on a vertex the leading weight is \(\lambda\)
  or \(-\lambda\), by Weyl lengths. Orient the latter by
  inversion when present. Take the valuation into the
  nonnegative chamber by the inactive Weyl group. All active
  costs are positive. If their minimum is \(s<1\), the
  first projected correction at order \(s\) must vanish.
  It is the projection modulo \(\lambda\) of the gradient
  of the terms of \(U\) of order \(s\). These terms omit
  a coordinate, since otherwise all active costs are \(s\)
  and all inactive costs zero, giving \(h_0=sH\).
  Indeed every nontrivial deficit costs at least one active
  letter, and a simple active letter of minimum cost occurs.
  The omitted coordinate is positive in \(\lambda\), so the
  gradient itself vanishes. This is another proper homogeneous
  relation. If \(s\ge1\), equality forces the active indicator
  \(\ell\) exactly, fixed by the inactive Weyl group. The
  leading units then solve (2), so by generic simplicity
  this inverse is a selected lift.

On the selected sheets contraction with \(\ell\) is transverse
to the radial slice. Each entry is, up to a common nonzero
scalar within that slice, the pullback of an invariant volume
form by its leading inverse. The two entries at a leading
fold differ since a local coordinate \(v\mapsto v^2\)
gives opposite singular pullbacks. Continue this residue column
around one general leading nonconical branch and subtract.
The difference is a nonzero multiple of \(e_i-e_j\), with all
other entries zero. Scalar identities survive continuation.
Every orbital matrix and its transpose therefore acts scalarly
on this difference. Its line projector commutes with each
matrix, and hence the swap of those two labels preserves all
orbitals.

The same labels are exchanged at an actual ordinary fold on
the prime carrying the chosen simple initial component. This
is the [residue-label comparison](DOUBLE_TRANSITIVITY_THEOREM.md)
§3. Locally the radial equation has invertible derivative and
the angular fold persists by implicit elimination of a simple
double root with transverse target parameter. A neighborhood
of the pair deforms as a degree-two neighborhood. Start off the
fold in a general patch with common convergent Puiseux labels,
then approach the actual fold for small nonzero \(\epsilon\)
avoiding other omitted values on the path. The pair remains
in this neighborhood, even if the actual meridian has other
cycles. Varying the four branch parameters and \(\epsilon\)
sweeps a full divisor. Projective directions have rank five
there since \(Y\) itself is independent of its branch tangents
at a general nonconical point. Thus this is a nonconical global
branch. At the chosen leading point all other initial factors
are units, specifying the global prime after descent to \(Q\).

Join two packet labels when swapping just those two preserves
every orbital. The graph is stable under monodromy and Weyl
transport, which normalizes the group. Its components define a
Weyl-stable intermediate field. On every global prime chosen
above the ramification index over that field is two, since
the local exchange is within a component, and the index is
constant on that prime. All effective lifts have this property.
Indeed the isogeny to the root torus is Galois and its kernel
acts by translations multiplying the output by scalars. With
base return this again normalizes the ordered action. The same
reason applies to Weyl translates.

If the graph is disconnected its field is strictly larger than
the target field. By [adjunction](WALL_ADJUNCTION.md) this
forces a translate of \(\mathcal N(K)\) strictly inside \(5P\),
contrary to the width hypothesis. In the alternative hypothesis,
all nonconical branch meridians act inside components, contrary
to the conical inertia theorem on the effective torus. Its étale
section at zero is supplied by the identity. Thus the graph is
connected. Its individual swaps generate the symmetric group
preserving all orbitals, so there are only the diagonal and
the off-diagonal. This proves double transitivity, without
claiming that the individual graph swaps lie in monodromy.

## 6. Why the selected subsets suffice even for the smallest labels

Use the configuration bound of
[the alternating argument](REGULAR_ALTERNATING_THEOREM.md),
with the finite doubly transitive list in
[Cameron, Chapter 7](https://www.cambridge.org/core/books/abs/permutation-groups/tables/AE6E9C25412917E510F18055816F8E52)
and [Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
We prove \(m\ge16\) below. Thus the exceptional isolated actions
are excluded by order and the rank-one actions with solvable
stabilizer by fixing a point of one selected subset. The affine,
projective and binary symplectic actions require vector dimension
at least \(T=b(m-1)\) in their projective realizations and hence
\(p\ge 7\cdot2^{T-5}\). This uses the actual subset action of
§5, not an abstract symmetric quotient.

Normalize roots to squared length two. The orbit hull is contained
in the six-ball of radius \(\|\lambda\|\). Its normalized volume
in \(M\), of covolume \(\sqrt3/q\), bounds the effective degree
by the [toric degree bound](FACE_NONDEGENERACY_CLASSIFICATION.md).
Consequently
\[
 p\le \frac{120\pi^3 q}{\sqrt3}\|\lambda\|^6
          < 2200\, g^6\|\nu\|^6.                               \tag{10}
\]
Let \(m_*\) denote the right side of (4) or the lower bound (9)
as appropriate. This is a linear form in the positive Dynkin
labels of \(\nu\). Let \(s\) be their sum. Each coefficient
is at least \(20/3\) by the inverse Cartan calculation in §7.
Also \(\|\nu\|^2\le 6s^2\), as the largest inverse Cartan entry
is six. For \(s\ge6\),
\[
           2200\cdot6^3 s^6 < 7\cdot2^{(20/3)s-6}.
\]
It suffices to check six, then use \((7/6)^6<2^6\). At \(s<6\)
enumerate all positive labels of that support with integral
simple-root coefficients, allowing imprimitive weights too.
The 123 inputs over all 45 supports satisfy
\[
       m_*\ge16,\qquad
       2200\|\nu\|^6 < 7\cdot 2^{t_0(m_*-1)-5}.
\]
Thus both inequalities hold in all cases. Increasing \(g\) by one
multiplies the right side with exponent \(t_0g(m_*-1)-5\)
by at least \(2^{15}\), whereas \(g^6\) increases by a factor at
most \(2^6\). This contradicts (10) for every remaining action.
Therefore the group contains \(A_p\). The
[odd packet meridian](WALL_FOLD_E6_PARITY.md) gives \(S_p\),
as claimed.

## 7. Independent checks and boundary of the result

Run the [exact checker](tools/check_e6_all_branch.py) from this
directory with Python and SymPy.

~~~sh
sage -python tools/check_e6_all_branch.py
~~~

It constructs the 72 roots by reflections, computes the first
orbits as lists of actual angular coroot pairings and compares
them with the elementary and triality descriptions. It verifies
the 45 nonsimple multiactive supports, their 27 opposition
classes, all eight tabulated rows and the two-parent covariance
exceptions. Independent direct sums verify the stationary
second moments in §4 and the signed half-spin identification.
The final degree test computes the linear forms of §6 and
enumerates all the small root-lattice inputs by positive
Dynkin labels of sum below six. It gives minimum certified
slice size 16.

The geometric proof is distinct from these finite checks.
In particular, the specialization along (5) controls all
possible second points in the *leading system*. It need not
separate full critical points of different growth orders.
Discarding those points as permutations would leave a gap.
Instead only their top logarithmic residues are discarded in §5.
The separate proofs of the global width and first-layer
condition use the inputs cited above. The
[earlier lift theorem](WALL_LIFTS.md) and
[joint sign theorem](WALL_E6_JOINT.md) address the separate
questions of individual sheets and joint monodromy.
