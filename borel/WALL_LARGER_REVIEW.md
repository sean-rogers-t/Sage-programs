# Independent checks for the larger simple E supports

This review concerns the 24 proper simple-vertex supports having at
least five active positions in E6, E7 or E8. It uses the
[effective bound](WALL_EFFECTIVE.md), [fourth-root result](WALL_FOURTH.md)
and [face lemma](WALL_FACE_SIEVE.md) as inputs. These are project
arguments. The character identities used in the additional computation
are standard Jacobi–Trudi, Pieri and duality in type A.

I checked the logic of [prefix pruning](tools/check_wall_prefix.py),
including the overlapping larger faces and the final end tests. I also
implemented a second calculation of the local pair constraints. The
full execution of the prefix search is a separate check. This review
does not independently rerun every larger determinant.

## Why a bad width vector must survive the recursion

The active subdiagram is connected. The trivalent node belongs to it,
since a component of the inactive diagram has to be a chain attached
at its endpoint. At most one of the three arms can start inactive.
Hence one can enumerate supports independently by initial lengths on
arms of lengths \(1,2,r-4\), allowing at most one empty initial segment.
Discard full support and take at least four active positions besides
the junction. This gives 3 supports in E6, 8 in E7 and 13 in E8.
The audit compares the supports, tail and neighboring multiplicities,
and end rows directly
to those in the orbit-based search. All agree.

Let \(d_i\) denote the positive labels and \(\ell_i\) the residual
labels of the face lemma. Write \(h_i(d)\) for the parity-dependent
upper bound on \(\ell_i\), and put
\[
 t_i=\max\{h_i(1)-1,h_i(2)-2\}.
\]
For each of the three positive integral end rows \(b\) (sum of the
inverse Cartan rows at an end and its image under opposition,
scaled by a common denominator),
a counterexample to the sufficient width test must give
\(b\cdot(\ell-d)\ge1\). Suppose a prefix has been assigned both its
input and its residual labels. Form \(a\) from the assigned differences
\(\ell-d\) followed by \(t\) at all remaining positions. At the next
position \(m\), every completion necessarily satisfies
\[
 d_m+t_m-\ell_m\le
 R=\min_b\left\lfloor\frac{b\cdot a-1}{b_m}\right\rfloor.
\]
In particular \(d_m\le R+2\), because \(h_m(d)\le t_m+2\).
This explains all size cuts, including the finite loop over \(d_m\).
The ordering grows a connected prefix of a tree, so each added node
has just one previously assigned neighbor. A feasible full assignment
necessarily passes that pair test and each applicable larger test on
the retained labels. Induction preserves it through the last step.

## The retained diagrams and their factors

The face of the residual polynomial divides the bordered determinant
times all but one of the omitted first layers, independently for every
choice of omission. The squared transverse height in the face lemma is
nonzero here. In simple-root coordinates a nonzero dominant weight
has positive coefficients. On an inactive tail the Cartan equations
interpolate linearly from the active coefficient to zero one node
past the free end. Expressing that chain in path letters takes
successive differences, all strictly positive. This height is divided
out over the rationals before specializing modulo any prime.

Successively take gcds with the factors. The orbit-hull and coefficient
tests from the face lemma apply separately
to every piece, even for factors having common divisors.

For a retained active node, any remaining letters of its own tail use
the continuation formula at its **last retained** node. For
an omitted active node the Weyl numerator has no term of simple
deficit one there. Its shifted reflection already costs \(d_i+1\ge2\).
The denominator supplies the fundamental character \(L_j\) at the
unique retained neighbor \(j\), or 1 if there is none. Thus each letter
at that omitted position contributes \(fL_j\), or simply \(f\),
where \(f\) is the normalized retained character. The other tail
letters have the same coefficient by permutations fixing all retained
letters. In these connected charts an omitted active node can only
touch a retained *active* node. The contribution from \(L_j\) is zero
or one unit of label at \(j\), by additivity and nonnegativity of the
orbit labels. This justifies the multiplicities and the two branches
for such a letter in the recursive allocation.

The pair chart on adjacent active nodes is A2. Whenever one has an
inactive tail, the A3 chart retains its first additional letter. The
procedure also tries the opposite orientation when available. The
larger charts take consecutive active prefixes or connected triples
and add one first inactive neighbor. The code recognizes A and D by
their full adjacency patterns. Ignoring an unrecognized chart only
weakens the obstruction. The final facets delete leaf 1 or leaf 2
(Bourbaki), leaving D or A respectively. No retained path needs a
deleted leaf as an intermediate node. Only the bordered determinant
remains there, and the degree alone is tested. Twice ordinary height
is the appropriate width, since opposition preserves height.

All tests are necessary. At an omission, labels may be distributed
differently from those at another omission. Intersecting the resulting
sets of possible totals imposes no unjustified compatibility. Resource
limits preserve untested candidates. On A2 the extreme exponents for
labels \((i,j)\) are \((i+j,i+j)\), and on A3 for \((0,i,j)\) they
are \((i+j,2i+j,i+j)\). Thus the degree cutoffs 48 and 84 cover the
entire label box \(0\le i,j\le12\). The larger degree cutoff 300
is used only to test pieces within that bound.

## Independent pair calculation

The [second implementation](tools/audit_wall_larger.py) computes
the same finite-field obstructions by a different character formula.
Use the same specialization constants and primes so the exclusions
are directly comparable. Reverse the simple letters by duality. In
either rank \(n=2,3\) the dual GL partition is then
\(\lambda=(u+v,u,0,\ldots,0)\) for adjacent inputs \(u,v\) (with a
leading inactive zero in the original A3 chart). Take the alphabet
\(1,z_1,\ldots,z_n\) of successive products of the reversed simple
letters. The unnormalized Schur function differs from the retained
character by a monomial. Euler derivatives in the independent \(z_j\)
give a bordered moment matrix related by an integral affine change
of exponents with unimodular linear part. Translation and basis change
therefore leave its determinant unchanged up to a common monomial.

Compute complete functions by adjoining one letter at a time,
\(H_d^{(j)}=H_d^{(j-1)}+z_j H_{d-1}^{(j)}\). Carry first and second
Euler moments through the recursion, so the derivatives remain
independent even when evaluating on a line. Use
\[
 s_\lambda=H_{u+v}H_u-H_{u+v+1}H_{u-1}.
\]
For continuation at an endpoint, Pieri gives all vertical strips
of height \(n\) or \(1\). Omit the highest strip, evaluate each
other constituent by Jacobi–Trudi, add them, and only then remove
the common monomial. Stripping the constituents individually would
give incorrect relative shifts.

The script recomputes possible divisor triples by grouping repeated
irreducibles with all allowed multiplicities. It checks that every
label pair retained by this independent necessary test is allowed
by the original test for the same primitive piece. Inclusion in this
direction suffices because it verifies each exclusion. Neither test
claims that every surviving triple is realized by a rational divisor.

For the input envelope, choose all parities, minimize the remaining
input labels within them and maximize residual labels. Positivity of
the three end rows then gives all possible ordered adjacent pairs by
two finite integer intervals. This includes all pairs needed in the
prefix search. The resulting envelopes contain 2,210 A2 inputs and
899 A3 inputs.

~~~sh
sage -python tools/audit_wall_larger.py --quick
sage -python tools/audit_wall_larger.py --rank 2
sage -python tools/audit_wall_larger.py --rank 3
~~~

The quick check includes small labels and extreme pairs in each
envelope. It passed in both ranks. The complete comparison, run in
overlapping portions, passed for all 2,210 A2 pairs and all 899 A3
pairs. Thus the independently computed necessary sets confirm every
primitive exclusion used in the pair tests at the chosen primes.
