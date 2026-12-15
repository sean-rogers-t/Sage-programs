# Final scalar positions and a rational divisibility obstruction

Use the notation of [the path expansion](E7_ALL_PATH.md)
and [the determinant proof](E7_ALL_PENCILS.md) at the last
cost. This note treats the case where every last position is
a scalar, meaning it introduces no new angular direction.
A last position has no active child either, so each is an
actual diagram end. We use only that there are at most three,
their original parents are distinct, and the height inequality
in §4. There is no restriction on how large the labels may be.

## 1. The necessary equality

After absorbing earlier factors, put
\(D_j=L_jY_j,\ M_j=C_jY_j^{e_j}\) for the scalar diagonal
entries in the two forms, now using \(L_j\) to include any
incoming angular character. The exponent \(e_j=n_j\) since
a corrected *immediate* blue node in (4) of the path proof
would have a new angle. The constants \(C_j\) include \(B_*\)
and \(e_j^2\). The mass heights are the original \(a_j\).

A single scalar has zero-dimensional height kernel and
contributes no root. For two or three, the nontrivial polynomial
is irreducible over the direction field by linearity or
[the crossing proof](E7_ALL_PENCILS.md), §4. Its trace can
be polynomial only if
\[
       \sum_j a_j^2 C_j Y_j^{e_j-2}/L_j^2=0
              \quad\text{on}\quad \sum_j a_j^2/(L_jY_j)=0 .   \tag{1}
\]
For three with some \(e_j>2\) send that variable to infinity
on the denominator, keeping the others bounded away from zero
and infinity. This contradicts (1). For two, restricting to
the denominator line first requires \(e_j=e_k=m\), then
\[
         \frac{C_j/L_j^m}{C_k/L_k^m}
                     =(-1)^{m+1}(a_k/a_j)^{2m-2}.              \tag{2}
\]

## 2. Distinguishing paths by the variables they use

For a final scalar remove its own mass power and call the list
of prior active positions on its path its stem. If two ordinary
stems differ, so do their mass multidegrees, with the following
qualification about (5) of the path proof. In that formula
a nonempty stem starting at a free blue neighbor \(v\)
always has a factor \(Y_v^{n_v}\). It cannot be proportional
to a term on another arm since no \(X_h\) includes \(Y_v\).
On the same arm compare the coefficients of a fixed immediate
minimizer in \(X_h\). This discards the possible extra power
\(Y_v^h\) in (5) and still distinguishes different stems.
For an empty stem beginning with an immediate free blue
terminal, the earlier coefficient is itself a multiple of
\(X_h\). We deal with that possibility in §4.

Suppose two nonempty stems agree. They end at the same
preceding active node \(p\). At least one final step goes
through an inactive component, since no node is adjacent to
two original leaves in E7. Use the angular lowering variables
on the components outgoing from \(p\). Remove common highest
monomials, which is harmless in (2) since the powers of
\(L_j\) remove each terminal's individual highest weight.
For a shared step, denote the path in its component from
the attachment of \(p\) to that of the terminal by \(D_j\)
(including its two endpoints, possibly equal).
In this paragraph \(D_j\) is the path, not the diagonal entry.

For an ordinary preceding term, the bracket (2) of the path
proof has first monomial the product of the lowering letters on
\(D_j\), with coefficient one. Indeed vanishing of any of these
letters disconnects the two weights or removes one, so gives
divisibility. On the path itself with the two labels at its
ends, the squarefree path coefficient in the product of the
two normalized characters exceeds the one in the sum-weight
character by one. To check this, for a path of length \(l\)
in nodes a string starting at one end can use just an initial
segment. The product has \(l+1\) possible splits. In the single
character at squarefree degrees the Weyl numerator has no
end reflection, since both end labels are positive. The quotient
by the inactive denominator gives the partitions of the path
into intervals each meeting an end, namely \(l\) possibilities.
This includes \(l=1\) directly by the rank-one string. A direct
active step has no such path product. Two different shared
steps have different path products because the physical
neighbors of the different terminal nodes are distinct.

For a corrected preceding term sum over the inactive
neighbors \(u\) of \(p\). Each summand already has a factor
of its lowering letter \(x_u\) from the correction to the
highest weight. In the shared step the correction in that
component gives the same first monomial on \(D_j\) as before.
Indeed when the two attachments agree the subtraction is
omitted. Otherwise the nearest positive label of the corrected
weight is one step closer to the terminal, so use the preceding
path calculation on the shortened path and multiply by \(x_u\).
Every correction on a different component adds an extra
letter to the original monomial. For a direct step, instead,
the first terms are the sum of the single letters \(x_u\).
They distinguish a direct and a shared step except if there
is just one such neighbor and the two attachments coincide.
In that case the shared term divided by the direct one,
after their \(L^m\) normalizations, contains exactly
\(\chi_{m\nu}/\chi_\nu^m\) on that component, by the omitted
subtraction. This ratio is nonconstant. After stripping highest
monomials the first simple coefficient at the attachment
is one in the numerator and \(m\ge2\) in the denominator.
Thus two nonempty stems cannot satisfy (2).

## 3. Direct attachments to a nonsingleton retained component

If both stems are empty and \(B\ne\{i\}\), the attachments
\(l,l'\) in \(B\) are distinct. The earlier ratios are
\(C_l(m)/L_l^m\) and \(C_{l'}(m)/L_{l'}^m\) in the notation
of (1) of the path proof. Their first terms distinguish
them unless one attachment is \(i\), the other its unique
inactive neighbor \(b\), and \(\zeta^m=1\). Here use the
[A2 calculation](E6_ALL_TOUCH.md), §3, on the retained
path \(i,b\). Set all other retained letters to zero and put
\(v=x_b,\ N=n_i\). The ratio is
\[
 \frac{A(N+m,1)}{A(N,1+m)}
       \left(\frac{1+v+xv}{1+x+xv}\right)^m,\qquad
 A(N,k)=1-x^N-v^k(1-x^{N+k})+x^Nv^{N+k}(1-x^k)
\]
on \(A(N,1)=0\). This is regular at the corner after
cancellation of the common \(v\). At zero it equals
\(m/(N(1+\zeta)^m)\). By a field automorphism take
\(\zeta=\exp(2\pi\mathrm i/o)\) of order \(o\).
For order three the sign is \((-1)^m\), opposite to (2).
For \(o\ge4\) its logarithmic derivative at zero multiplied by
\(2N(1+\zeta)/\zeta\) is
\[
              2Nm(u+1)-N(u+2)+m(2-u),\qquad
                                u=\zeta+\zeta^{-1}.
\]
This is positive since \(0\le u<2\), eliminating proportionality.

## 4. An immediate free blue leaf

Two direct scalar leaves at a free center are impossible since
they would have the same physical neighbor. If the only direct
leaf is red, a nonempty stem on another arm has positive
earlier degree and cannot match it. If the leaf \(j\) is
blue, the other stem must consist of a single immediate
minimizer \(p\) by comparison with the multidegrees in
\(X_h\). A term starting through another free blue neighbor
is impossible for the same reason. The stem from \(p\)
must reach \(k\) directly. Indeed a shared step gives a
nonconstant angular ratio to the single term of \(X_h\)
at \(p\), by the direct-versus-shared comparison in §2.
Thus (2) reduces to
\[
      \frac{m}{n_i}=(-1)^{m+1}(a_k/a_j)^{2(m-1)}(1+\zeta)^m,
                           \qquad o\mid m,\quad o\mid n_i .     \tag{3}
\]
Here (5) of the path proof gives exactly \(m/n_i\) on the
common term, and \(L_j=1+\zeta,\ L_k=1\).

There is a short arithmetic obstruction. By squaring the
modulus in (3), all conjugates of
\(2+\zeta+\zeta^{-1}\) have the same \(m\)-th power. They
are positive, so this algebraic integer is rational. Hence
\(o=3,4,6\). At three the sign in (3) is impossible.
At four or six write \(a_k/a_j=c/d\) in positive coprime
integers. The right side has absolute value
\((c/d)^{2(m-1)}b^{m/2}\) with \(b=2\) or 3.
Its reduced numerator is divisible by \(c^{2(m-1)}\).
It must divide \(m\), giving \(c=1\). The only adjacent
configurations here are \(j=1,k=2\) or \(j=2,k=1\),
by the [diagram check](tools/check_e7_all_path.py).
Both height ratios exceed \(1/2\) by the first two rows
of the inverse Cartan matrix. Thus \(d=1\) also, whereas
\(b^{m/2}\ge m>m/n_i\). This excludes (3), including the
reverse orientation. No unproved height ordering is needed.

## 5. Three final shifted labels all equal to two

In (1) only the earlier factors remain. With nonsingleton
\(B\), contributions with a fixed nonempty stem have the
same phase at positive angular coordinates after removing
the common stem coefficient, since the brackets (2) of
the path proof are positive. Thus such a stem cannot cancel.
For all direct steps, at most one terminal attaches to \(i\).
If present, its limit at the corner is nonzero since
\(\zeta^2\ne1\). Otherwise the different path monomials in
(1) of the path proof have the same nonzero coefficient
before the positive height multipliers.

With a free center no immediate scalar terminal can be blue
at exponent two. An immediate red terminal would cost two,
which cannot tie with a longer path. For the remaining
nonempty stems, a direct first step of type (3) or (4) of
the path proof carries its own mass power. Contributions
with that same stem have positive real quotients in the
angles at positive real letters. Terms through a free blue
neighbor each contain its own mass to a positive power.
They cannot cancel contributions from a different first
step. Among such terms compare the coefficient of any one
immediate minimizer of \(X_h\), so the extra second term
in (5) drops out. The same positivity for equal stems and
distinct monomials for different stems apply. This finishes
the scalar exclusion in all three cases.
