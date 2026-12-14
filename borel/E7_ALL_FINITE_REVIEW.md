# What a fixed E7 Weyl class reveals about the two binary spaces

**Project theorem.** Use the [finite-field setup](E7_ALL_FINITE.md)
on a fixed list \(I\) of faithful entries, recording the full
double powers. On the quotient or Lie target condition on a
specified conjugacy class of the Weyl return \(w\in W\).
On the ordered target put \(w=1\). Work in the limiting law
at one residue class of the field size \(q\bmod 4\). Write
\[
 U=Q^\vee/2Q^\vee,\quad c=\omega_7^\vee,\quad
 b=2c\bmod 2Q^\vee,\quad \overline U=U/\langle b\rangle .
\]
Use the nested binary spaces \(J_0\subseteq J_1\subseteq
\mathbb F_2^I\) of [the isogeny theorem](E7_ALL_ISOGENIES.md).
For the prescribed Weyl type put
\[
     f=\dim\ker(w-1\mid\overline U),\qquad
     \delta=\ell(w)+f+\frac{q-1}{2}\pmod2 ,
\]
where only the parity of the Coxeter length \(\ell(w)\) matters.
The information about these spaces in the joint cycle law is
precisely as follows.

| Type | Binary spaces detected | Dimension of the projected total space on \(S\subseteq I\) |
|---|---|---|
| \(f>0,\ \delta=0\) | \(J_0,J_1\) | \(f r_0(S)+r_1(S)\) |
| \(f>0,\ \delta=1\) | \(J_0\) | \(f r_0(S)\) |
| \(f=0,\ \delta=0\) | \(J_1\) | \(r_1(S)\) |
| \(f=0,\ \delta=1\) | Neither | 0 |

Here \(r_j(S)=\dim(J_j|_S)\) is the projection rank. The
probabilities of **no rational inverse in each entry of a
specified sublist**, for all sublists, already recover the
indicated spaces. Conversely no additional space is needed for
any cycle data on these levels. These are equivalences for
the group models at known packet counts. They do not require,
or assert, realization of arbitrary nested pairs by highest
weights. The two test statistics in §§4–5 give other ways
to see the information with additional observations.

## 1. Why the conditional law has this projection

We use [the arithmetic theorem](E7_ALL_ARITHMETIC.md) and
the spreading and twist argument of [the finite-field
proof](E7_ALL_FINITE.md), §2. The finite calculations below
are exact for the uniform Frobenius coset model. On the good
reductions of fixed data the event probabilities have errors
\(O(q^{-1/2})\). Conditioning on a fixed nonempty Weyl class
preserves this order since the class has positive limiting
mass. Keep the marking in the probability space when taking
the condition, even if the inverses themselves do not record
the marking. Changing the representative within the class
acts by a common change of deck labels.

In a double packet the deck space is
\(D=U\oplus\mathbb F_2 j\), of size 256. Conditional on \(w\)
we have independent uniform packet permutations \(\sigma_i\)
on \(p_i\) packets. Between packets transport is affine on
\(D\), with common linear part
\[
  T(a,s)=(wa+s(\kappa_w+\epsilon b),s),\qquad
  \kappa_w=wc-c,\qquad \epsilon=(q-1)/2\bmod2 .
\]
Indeed \(qwc-c=\kappa_w+\epsilon b\bmod 2Q^\vee\).
The shifts \(d_{i,l}\in D\) are uniform given their sums
\(\beta_i\), with
\[
                 \beta=(\beta_i)\ \text{uniform in}\
       B=U\otimes J_0+\langle b\rangle\otimes J_1 .
\]
In particular the sum of the flip coordinates is zero in each
entry. Set
\[
             R=(T-1)D,\quad C=U/R,\quad
             h=|D/R|=|\ker(T-1)|.
\]
A change of origin in any one packet by \(z\in D\) conjugates
the action and adds \((T-1)z\) to that entry's total. This
is a bijection of all shift assignments with the specified
old and new totals, including when the changed packet is
fixed by its packet permutation. Thus conditional cycle laws
only depend on the images \(\bar\beta_i\in C\). Their joint
distribution is uniform in
\[
                      C\otimes J_0+
                        \langle\bar b\rangle\otimes J_1 .       \tag{1}
\]
This also proves independence between entries **given the
projected totals**, since the separate conditional laws are
constant over the full fibers of the projection.

## 2. A parity calculation in the eight-dimensional deck group

We prove
\[
    R=(w-1)U+\delta\langle b\rangle,\qquad
    b\notin(w-1)U,\qquad
    \dim C=f+1-\delta,\qquad h=2^{f+2-\delta}.               \tag{2}
\]
All reductions below are modulo two. The quadratic form
\(Q_0(a)=(a,a)/2\) is well-defined on \(U\) by evenness
of the root lattice. Its polar form has radical \(\langle b\rangle\).
Here \(b\) has simple coordinates \((0,1,0,0,1,0,1)\), and
\(Q_0(b)=1\), as follows also from \((c,c)=3/2\).
Since \(w\) preserves the quadratic form, \(wa=a+b\)
is impossible. This proves the second assertion and gives
\(\dim (w-1)U=6-f\).

The image of \(\kappa_w\) on the nondegenerate symplectic
space \(\overline U\) lies in \((w-1)\overline U\).
Indeed every fixed vector there lifts to a fixed vector \(a\)
of \(U\) by the preceding paragraph. So
\[
           (\kappa_w,a)=(c,(w^{-1}-1)a)=0\bmod2,
\]
using integrality on \(Q^\vee\). The orthogonal complement of
the fixed subspace is the image of \(w-1\). It follows that
\(\kappa_w+\epsilon b\) modulo \((w-1)U\) is either zero or
the class of \(b\).

To choose between them extend the quadratic form to
\[
                    Q(a,s)=Q_0(a)+s(c,a)
\]
on \(D\). Its polar form is nondegenerate since
\((c,b)=3\bmod2\). In the basis of the seven simple coroots
and \(j\), it has the Cartan adjacency pairs and the extra
pair \(7,j\). A simple reflection acts on \(D\) by the
orthogonal transvection in its simple coroot, including the
required shift of \(j\) for reflection 7. Also Weyl
negation acts by the transvection in \(b\). Thus
\(T\) is the orthogonal action of \((-1)^\epsilon w\).

Here is a direct check of rank parity. For a nonsingular
vector \(v\) with \(Q(v)=1\), left multiplying an orthogonal
matrix \(g\) by the transvection in \(v\) changes the rank
of \(g-1\) by one in either direction. If
\(v\notin\operatorname{im}(g-1)\), the new fixed space is
the old one intersected with \(v^\perp\), of codimension one
since \(\operatorname{im}(g-1)=\ker(g-1)^\perp\). If
\(v=(g-1)x\), all old fixed vectors are perpendicular to
\(v\), while \(Q(x+v)=Q(x)\) gives polar pairing one for
\(x,v\). So \(x\) is an additional fixed vector after the
change, and the rank-one update allows no more. This proves
\[
             \operatorname{rank}(T-1)\equiv\ell(w)+\epsilon
                               \pmod2 .
\]
The old rank from the seven-dimensional part is \(6-f\).
The extra column raises it by exactly \(\delta\), proving
(2). Splitting off the surviving line of \(b\) in (1)
now gives precisely the rank table in the theorem.

## 3. Identifiability from counts and its numerical size

The most direct check with full rational counts \(N_i\) is
\[
  \Pr(N_i=h p_i\text{ for every }i\in S\mid w)
      = 2^{-f r_0(S)-(1-\delta)r_1(S)}
              \prod_{i\in S}\frac{h^{1-p_i}}{p_i!}.           \tag{3}
\]
A fixed packet contributes \(h\) rational points if its shift
lies in \(R\), zero otherwise. Thus maximum count requires
the packet permutation to be the identity and all shifts
to vanish modulo \(R\). The latter is possible precisely when
the projected total vanishes. The first \(p_i-1\) projected
shifts are independent uniform in \(D/R\), with the last
forced by their sum. This proves (3).

For just no-inverse events let
\[
    A_i(X)=\sum_{j=0}^{p_i-1}
                  \frac{((X^h-1)/h)^j}{j!},\qquad
    L_i(X)=h^{1-p_i}\frac{(X^h-1)^{p_i}}{p_i!}.
\]
Conditional on \(\bar\beta_i\), the probability generating
polynomial is \(A_i(X)+\mathbf1_{\bar\beta_i=0}L_i(X)\).
Indeed for \(j<p_i\) prescribed packets the probability they
are fixed and all contribute is
\((p_i-j)!/(h^j p_i!)\), whereas the full selection has
the probability used in (3). Expand in \(X^h-1\).
At \(X=0\) the product over a sublist \(S\) is computed by
expanding over subsets, using (1). Once the ranks on proper
subsets are known, subtraction leaves the right side of
(3), since the \(p_i\) are even.

Thus either version of the test recovers the exponents in
(3). For \(f>0,\delta=0\), adding one coordinate to a
subset can increase the ranks only by
\((0,0),(0,1),(1,1)\). A rank increase in the smaller space
requires a codeword supported off the old coordinates and
nonzero on the new one, also a witness in the larger space.
Hence the exponent increments \(0,1,f+1\) are distinct,
even at \(f=1\). In the two one-space cases the exponent
just gives a known multiple of the projected rank. Over
the binary field these ranks on all subsets determine the
space itself. The minimal dependent column sets of a generator
matrix have indicator vectors in its relation space, and
subtracting such a vector within the support of any relation
shows they span it. Take the orthogonal complement.

This verifies the ordered conclusions for \(w=1\), where
\(f=6\) and \(\delta=\epsilon\). For a mixture of Weyl classes,
the no-inverse test still works whenever some positive-mass
class has \(f>0\) and some positive-mass class has \(\delta=0\).
After the proper subsets have been subtracted, the average of
(3) strictly decreases along the three possible rank increments.
In particular the unmarked law detects both spaces. With full
counts, the event \(N_i=256p_i\) for all \(i\in S\ne\varnothing\)
in the mixture over the entire Weyl group isolates \(T=1\),
and amounts to (3) for that action times \(1/|W|\). Faithfulness
of the action used here follows in §6.

### Quantifying how rare the count signal is

Suppose two models at the same Weyl type and known degrees
first differ on a subset \(S\), in the sense that the
exponents in (3) differ there but agree on every proper subset.
Let \(z,z'\) be the two probabilities that \(\bar\beta_i=0\)
for all \(i\in S\). The difference of the joint count generating
polynomials on \(S\) is exactly
\[
                    (z-z')\prod_{i\in S}L_i(X_i).
\]
Their total variation distance is consequently
\[
             \frac{|z-z'|}{2}
                    \prod_{i\in S}\frac{h(2/h)^{p_i}}{p_i!}.   \tag{4}
\]
This follows by summing absolute coefficients using separate
variables. Hence identifiability by limiting rational counts
alone can coexist with factorially small separation.

## 4. A cycle test with polynomial cost

Observe the packet and double-cover cycle types. For entry \(i\)
ask that Frobenius acts by **one \(p_i\)-cycle** on packets, and
that at least one double inverse is rational over
\(\mathbb F_{q^{p_i}}\) at this same target.
Writing \(h_j=|\ker(T^j-1)|\), the joint conditional probability
of these events on \(S\) is
\[
  2^{-f r_0(S)-(1-\delta)r_1(S)}
                \prod_{i\in S}\frac{h}{p_i h_{p_i}} .          \tag{5}
\]
To check this, on a packet cycle of length \(p=p_i\)
put its shifts in traversal order. The affine return has linear
part \(T^p\) and translation \(v=\sum_{j=1}^p T^{p-j}d_j\).
The sum of the shifts is fixed at \(\beta_i\).
The return translation is uniform on \(\beta_i+R\).
Indeed it is there modulo \(R\), and changing the last two
shifts by a common \(d\) adds \((T-1)d\), with no change
to their sum. A fixed lift is equivalent to
\(v\in (T^p-1)D\subseteq R\). This first requires
\(\bar\beta_i=0\), then has probability \(h/h_p\).
The starting packet is immaterial since transport conjugates
the return maps. Multiplying by the probability \(1/p\)
of one packet cycle proves (5).

The multiplier per entry lies between \(1/(128p_i)\)
and \(1/p_i\), because \(2\le h\le h_{p_i}\le256\).
This uses additional cycle observations and removes the
factorial suppression in (3). It works without recording
the Weyl type by averaging (5) over the known types.
The same strict chain of rank increments applies, now
without subtracting proper-subset terms. The bounds here
refer to the limiting law. They do not give a uniform
good-reduction error estimate as the labels grow.

## 5. Auxiliary two-sheet quotients

With **additional deck data**, one can read the projected
totals by signs. This observation requires more than the
unlabeled cycle types on the original two levels.
For fixed \(w\), let \(\xi\) be a nonzero binary functional
on \(D\) killing \(R\). Quotient each packet of the double
level by \(\ker\xi\), giving two labels. This quotient is
Frobenius stable since \(\xi T=\xi\). On an ordered base it
is a quotient by a Frobenius-stable deck subgroup. On a
Lie fiber one may specify a common geometric marking of its
centralizing torus, hence a representative \(w\), and use
these Frobenius-stable subgroups there. This constructs
quotients of finite sets over the sampled field. We do not
claim that each is defined over the whole unmarked target.

On the \(2p_i\) labels the permutation sign is
\[
                           (-1)^{\xi(\beta_i)} .
\]
Packet permutations act twice and contribute even sign,
while the remaining signs are the sums of projected shifts.
The character kills origin changes by definition. If
\(\xi(b)=1\), the bit vector of these signs is uniform
in \(J_1\), since the image of the total space is then
\(J_0+J_1=J_1\). If \(\xi(b)=0\) but \(\xi|_U\ne0\),
it is uniform in \(J_0\). These choices are available
exactly for \(\delta=0\) and \(f>0\), respectively.
For either choice, products of signs on a sublist \(S\)
have limiting expectation one for \(\mathbf1_S\) in the
orthogonal complement of the indicated space and zero
otherwise, by binary character orthogonality. Under a change
of common marking the choices transport together and the
stated sign laws are unchanged. For probabilities with a
chosen representative \(w\), take a uniformly random common
marking realizing \(w\) before applying the chosen functional,
or average over all such markings. This is a class-invariant
test on the marked Frobenius data. An arbitrary rule for
choosing a functional from the observed shifts could bias
the result.

Conversely, on any simultaneous **Weyl-stable** further torus
levels over these same entries, even observing all projections
of ordinary Frobenius cycles cannot recover an additional
space beyond the table. Take one common refinement per entry
including the full double. Its translation group \(A\) has
\(A/2A=U\), and the abelianized packet deck group is \(D\).
On this abelianization the induced action is still \(T\).
Right or left label conventions give the same abelianized
change of total. A change of origin by a lift of \(z\in D\)
in one packet adds \((T-1)z\) in that total. It conjugates
the Frobenius action compatibly on all projected packets
and bijects the full shift assignments, since their only
constraints are on the abelianized totals by the isogeny
theorem. Thus the projected space (1) remains sufficient.
Here the full linear actions on larger deck groups use the
actual field size modulo their defining levels, which must
be held fixed or known. No assertion of equality of the
laws at two different higher cyclotomic multipliers follows.

## 6. How frequently each case occurs

For uniform \(w\in W\), the numbers of **elements** at each
\(f\) and each value of \(\delta\) are as follows. The two
rows are equal because \(w\mapsto-w\) toggles \(\delta\)
without changing \(f\).

| \(f\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(\delta=0\) | 608768 | 608832 | 202944 | 28980 | 1932 | 63 | 1 |
| \(\delta=1\) | 608768 | 608832 | 202944 | 28980 | 1932 | 63 | 1 |

Here is a derivation separate from enumerating Weyl matrices.
The action on \(\overline U\) has kernel \(\{1,-1\}\).
Indeed an element in the kernel preserves every root modulo
\(2P^\vee\), identifying roots with coroots.
Both \(w\alpha-\alpha\) and \(w\alpha+\alpha\) would be
in \(2P^\vee\), with squared lengths summing to eight.
Every nonzero vector there has squared length at least six
by the inverse Cartan matrix in a dominant chamber.
Thus each root line is fixed, implying scalar action by
the connected diagram. On \(D\), negation acts nontrivially
on \(j\), proving the faithfulness used above. The image on
\(\overline U\) has order \(1451520=|\operatorname{Sp}_6(2)|\),
so is the full symplectic group. Here the Weyl order is
\(126\cdot 2^5\cdot6!\) by the root orbit and D6 stabilizer.

Write \(N_f\) for one row of the table,
\(P(n,k)=\prod_{j=0}^{k-1}(2^n-2^j)\), and
\(S(h)=2^{h^2}\prod_{i=1}^h(2^{2i}-1)\) for the symplectic
group order in dimension \(2h\), obtained by choosing successive
hyperbolic pairs. Count fixed ordered independent \(k\)-frames
in the six-space. Burnside's lemma gives
\[
 \sum_{f=k}^{6}N_f P(f,k)=
 S(3)\sum_{h=\max(0,k-3)}^{\lfloor k/2\rfloor}
   \frac{P(k,k-2h)}{P(k-2h,k-2h)}
   \frac{P(2h,2h)}{S(h)} .
\]
Indeed the frame orbits correspond to alternating Gram
matrices of rank \(2h\) fitting in the six-space. To see
this, split off \(h\) hyperbolic pairs by basis operations
on the frame and complete its radical to \(k-2h\) further
hyperbolic pairs. This is possible exactly when \(k-h\le3\),
and frames with equal Gram matrices can now be matched by
a symplectic change of basis. Count the possible radicals
and then the nondegenerate forms on the quotient, giving
the two fractions. Solving the triangular equations from
\(k=6\) down gives the row displayed.

## 7. Reproduction

Run the [standard-library checker](tools/check_e7_all_finite_review.py).

~~~sh
python -B tools/check_e7_all_finite_review.py
python -B tools/check_e7_all_finite_review.py --full
~~~

The first command evaluates the Burnside moments and exhausts
small affine packet models, including a nontrivial unipotent
linear part of order four. It compares complete cycle laws
over every fiber of the projected total and tests the
no-inverse and single-cycle statistics and the auxiliary signs.
The optional second command also constructs all 2903040 binary
Weyl matrices from the seven reflections. It uses the 51840
elements of the E6 parabolic fixing \(j\) and 56 coset
representatives from the orbit of \(j\). For every element
it checks rank parity, the radical projection and the effect
of changing \(q\bmod4\), then compares the counts with the
frame calculation. These are checks of the finite group
argument. They do not test any individual reduction prime.
