# Small extension fields and the full signed cycle law in E7

## 1. Uniform assertions

Use the split reductions, good open, weight box of height \(D\)
and integer \(M_D\) of [the reduction theorem](E7_ALL_REDUCTION.md),
with \(\operatorname{char}\mathbb F_q\nmid M_D\). Work on the
ordered Cartan, quotient or Lie algebra, also allowing
conditioning on any Weyl type for the quotient and Lie algebra.
Use the original inverse pairs throughout.

A packet cycle of length \(r\) has sign \(+\) if a point returns
to itself after \(r\) steps of Frobenius and sign \(-\) if it
returns to its mate. Let \(C_{ir}^\pm\) be their counts for
entry \(i\). These signs are intrinsic. They are different
from the permutation sign of the packet labels.

1. For a fixed number of distinct varying weights with
   \(\min p_i\to\infty,\ D=q^{o(1)}\), the \(C_{ir}^\pm\)
   at any fixed finite set of lengths converge jointly to
   independent Poisson variables of means \(1/(2r)\) for
   either sign. In particular if we retain the base target
   and ask for inverse counts over several fixed extension
   degrees \(d\), their joint limit is given by these variables
   in the exact formula
   \[
       N_i(q^d)=\sum_{r\mid d}2r
              \big(C_{ir}^+ + {\bf1}_{2r\mid d} C_{ir}^-\big).
                                                               \tag{1}
   \]
   The limiting mean at degree \(d\) is the number of divisors
   of \(d\) plus the number of divisors of \(d/2\) if \(d\)
   is even. The different extensions are dependent.
2. For an arbitrary nonempty sublist of distinct entries put
   \(\Gamma=\prod_i W(D_{p_i})\). There are absolute constants
   \(C,c>0\) for which the distance in total variation of the
   **entire** signed cycle law from that of a uniform element
   of \(\Gamma\) is bounded by
   \[
                         C(D|\Gamma|)^c q^{-1/2}.               \tag{2}
   \]
   This estimate applies on the common good open when there
   are targets of the indicated type. It applies also to the
   conjugacy classes in \(\Gamma\) after a compatible choice
   of the labeling torsor. In particular the error goes to
   zero for \(D|\Gamma|=q^{o(1)}\). It suffices that
   \((\sum_i p_i)\log D=o(\log q)\), for example
   \(D^{14}\log D=o(\log q)\) even for the entire box.
   The stronger condition for (2) is not needed for (1).

The cycle formula follows by lifting each packet cycle to
two \(r\)-cycles or one \(2r\)-cycle. We prove the distribution
statements by twisting explicit resolvents. These are deductions
from the group and good reduction results. They do not assert
uniform distribution for weights of arbitrary size at a fixed
prime.

## 2. A size estimate for the twists

Fix slot counts \(k_i\le p_i\), omitting entries with no
slots. The tuple cover chooses one oriented point in each of
\(k_i\) **distinct** packets of entry \(i\), with ordered slots.
For \(k_i<p_i\) all choices are a single geometric orbit.
For \(k_i=p_i\) use one of the two possible orientation
components. Each is a single orbit, preserved arithmetically
and under changes of Weyl marking by the group theorem.
The product of the chosen components is geometrically
irreducible. Put
\[
                 L=\prod_i(2p_i)^{k_i}.
\]
We claim a point count
\[
            q^7+O((DL)^{O(1)}q^{13/2})                         \tag{3}
\]
for any twist by a signed permutation of the slots within
each entry preserving the chosen components, on the Cartan
with any Weyl return. Here the exponents are absolute even
for growing numbers of slots. When all slots of an entry
are used this requires even total flip there. The twist
counts tuples on which Frobenius acts by that prescribed
slot operation, including the indicated returns to mates.

We give degree details so the exponents in (3) need no
dependence on the order of the twisting operation. As in
[the reduction proof](E7_ALL_REDUCTION.md), §2, use a Weyl
invariant separating element \(w(t)\), the packet value
\(u(t)=\chi_{\rm Ad}(t)\), and put
\[
                       v(t)=w(t)-w(\tau t)
\]
with \(\tau\) the appropriate mate involution. Then \(u,v\)
separate the geometric generic points of each entry. On mates
they transform by \((u,v)\mapsto(u,-v)\). In the one-root
algebra for \(P_w\) their multiplication matrices have rational
entries of degree \(D^{O(1)}\) with common denominators of
that degree. This follows from the expressions for
\(t_j^{\pm1}\), by substituting the companion matrix for \(w\)
and using the adjugate for inverses. The Laurent polynomials
for \(w,\tau^*w,u\) have bounded exponents. Each is Weyl
invariant. Thus in a Weyl-twisted frame we still have these
functions on the descended one-root scheme.

Take one \(u,v\) per slot. They transform by permutation
and signed permutation, respectively. In a chosen Weyl-twisted
frame, choose a linear combination of these functions over
the algebraic closure that descends under the additional
slot twist. Indeed the coefficient space has an ordinary
rational frame by linear descent over the finite constants
trivializing the permutation. In that frame distinct generic
tuples still give distinct vectors. For \(q>L^2\) there is
a linear combination over the rational frame separating all
\(L\) tuples **even allowing repeated packets**, by avoiding
fewer than \(L^2\) linear equalities. The size of the splitting
field of constants need not enter the estimate.

Take the characteristic polynomial of this linear combination
on the tensor product of the one-root algebras. This uses
an \(L\) by \(L\) matrix. Multiplying common denominators over
the slots and clearing the characteristic polynomial increases
degrees to at most \((DL)^{O(1)}\), since \(\sum k_i\le L\).
The desired tuple orbit gives a single absolutely irreducible
primitive factor over the geometric base. The twist preserves
the orbit, so normalizing one nonzero coefficient descends
this factor to \(\mathbb F_q\). This is a hypersurface in
eight affine variables in the twisted frame. The factor
identifies the tuple scheme over the usual open where the
denominators, leading coefficient and discriminant are units.
One can use the primitive equation of the full resolvent
in this frame, since the whole set of tuples including
repetitions is stable too.

The same hypersurface Lang–Weil bound and removal of proper
intersections as in §5 of the reduction proof give (3).
For the parameter exceptions inside the original good open
the tuple fiber has at most \(L\) points. For \(q\le L^2\)
the trivial count \(Lq^7\) suffices upon increasing the
absolute exponent. This proves (3).

## 3. Signed factorial moments

Prescribe arbitrary fixed numbers \(m_{ir}^\epsilon\) of
positive and negative cycles and take the corresponding
permutation with signed returns on
\(k_i=\sum_{r,\epsilon}r m_{ir}^\epsilon\) slots. Eventually
\(k_i<p_i\) for every entry. The number of tuples on which the
prescribed signed permutation is realized at a target is
\[
       \prod_{i,r,\epsilon}
          (2r)^{m_{ir}^\epsilon}
             (C_{ir}^{\epsilon})_{m_{ir}^\epsilon}.
\]
Each selected cycle has \(r\) choices of a starting packet,
two choices of its orientation and uniquely determined
remaining points. The closing condition is precisely the
specified sign. Dividing (3) by the base count gives mean
\(1+O(D^{O_{\sum k_i}(1)}q^{-1/2})\) for this expression.
Here one transfers to a fixed type on the other two bases
by the equal multiplicities of their markings or orbits as
in the reduction theorem. Thus all joint factorial moments
converge to those stated in §1, proving the first assertion.

## 4. Full labelings

Use \(k_i=p_i\) throughout and a fixed orientation component.
The resulting cover has regular slot group \(\Gamma\) and is
a labeling torsor. Using all slots and one component allows
permutations moving every label. Forgetting a last slot gives
the same cardinality but would require care about such moves.
Here
\[
             L=\prod_i(2p_i)^{p_i}\le |\Gamma|^{O(1)}
\]
by \(p!\ge(p/e)^p\) and \(|W(D_p)|=2^{p-1}p!\).
For any event given by a union of conjugacy classes, sum (3)
over the elements of that union. Each successful target is
counted exactly \(|\Gamma|\) times. Divide by that number and
by the good base count, using the trivial probability bound
if the error term is large. The constants are independent of
the union, proving (2). The same argument works conditionally
on a Weyl return because the slot operations commute with it.
Passing to cycle data or forgetting the type cannot increase
the total variation estimate.
