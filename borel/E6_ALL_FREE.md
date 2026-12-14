# Nonreal string roots at a free E6 node next to a nonfree node

## Statement

Use the [mixed vertex theorem](E6_ALL_VERTEX.md) in type E6
with the same complex simply connected group and numbering. Fix
an irreducible highest weight \(\lambda=\sum d_l\omega_l\) with
mixed support \(S=\{l:d_l>0\}\). Put \(n_l=d_l+1\) and
\(a_l=(C^{-1}d)_l\), where \(C\) is the Cartan matrix. Use lowering
letters \(x_l=t^{-\alpha_l}\) on the root torus and logarithmic
derivatives \(D\). For the torus Jacobian
\(J=\det D^2\chi_\lambda\), normalized by \(t^{-6\lambda}\),
take out the distinguished prime \(K\) of the vertex theorem.
Write \(A\) for the remaining product translated and scaled to a
polynomial of constant coefficient one. Its edge at \(i\) means
the restriction to \(x=x_i\) setting the other letters to zero.

Call an active node *free* here if all its neighbors are active.
We prove the following project deduction.

**Theorem.** Suppose \(|S|\ge3\), \(i\) is free and at least
one neighbor \(j\) of \(i\) is not free. No nonreal root of
\(1+x+\cdots+x^{d_i}\) occurs on the \(i\)-edge of \(A\).
This includes orders three, four and six. We do not address
\(-1\) by this argument.

We use the [edge restriction](E6_ALL_EDGES.md) and the logarithmic
calculation from [the terminal proof](WALL_TERMINAL.md), together
with Weyl character theory. New issues here are several active
positions attached to the same inactive component, and several
different possible shapes of the last directions. We give the
details, including how the corrected numerator at two shared
positions enters a higher coefficient.

### Diagrams

There are fourteen choices up to diagram symmetry. The
columns \(k,l\) specify successive positions beyond \(j\).
A \(k\) is adjacent to \(j\) or attached to the same inactive
component. An \(l\) is adjacent to the corresponding \(k\).
The column \(b\) lists a further inactive leaf, always 6 at
position 5, when present. All other inactive components attach
to \(j\). The private ones attach to no further active position.
At \(i=3\) there is also the free active neighbor 1, treated
separately below.

| \(S\) | \(i\) | \(j\) | \(k\) | \(l\) | \(b\) | Private components |
|---|---:|---:|---|---|---|---|
| 123 | 1 | 3 | 2 | | | |
| 124 | 2 | 4 | 1 | | | 56 |
| 134 | 3 | 4 | | | | 2, 56 |
| 135 | 1 | 3 | 5 | | 6 | |
| 136 | 1 | 3 | 6 | | | |
| 1235 | 1 | 3 | 2, 5 | | 6 | |
| 1236 | 1 | 3 | 2, 6 | | | |
| 1245 | 2 | 4 | 1, 5 | | 6 | |
| 1246 | 2 | 4 | 1, 6 | | | |
| 1346 | 3 | 4 | 6 | | | 2 |
| 1356 | 1 | 3 | 5 | 6 after 5 | | |
| 12346 | 2 | 4 | 3, 6 | 1 after 3 | | |
| 12346 | 3 | 4 | 2, 6 | | | |
| 12356 | 1 | 3 | 2, 5 | 6 after 5 | | |

## 1. The displaced character zero

Fix a nonreal root \(\zeta\) of \(S_d(x)=1+\cdots+x^d\)
with \(d=d_i\). Put \(L=1+\zeta\ne0\).
Use centered letters \(y_t\) for all active positions other than
\(i\), with \(x\) unchanged. This uses the monomial cover of
the vertex theorem, so \(t^\lambda\) has no angular exponent.
The angular variables are on the inactive diagram. Write \(\nu_t\)
for the sum of its fundamental weights at the attachments to \(t\),
and \(P_t=\chi_{\nu_t}\) on this diagram. We use \(h_n\) for
a complete homogeneous polynomial, and \(s_{n,1}\) for the Schur
polynomial of partition \((n,1)\).

Set \(f=t^{-\lambda}\chi_\lambda\). Near \(x=\zeta,y=0\)
write
\[
 w=f,\qquad x=\zeta\exp X(w,y),\qquad X_0=X(0,y).
\]
The derivative \(B_*=(x\partial_x S_d)(\zeta)\ne0\)
is independent of angles. Angular dependence in these formulas
is implicit. We give the lowest homogeneous terms of \(X_0\)
involving each successive position, in total degree of the
transverse letters \(y\). Call this degree the cost of the
position. A component of angular coordinates is taken with
its first incident position in this order.

Put \(q=y_j,\ n=n_j\). Define \(N,Q\) and \(c\) as follows.
\[
\begin{array}{c|c|c|c}
 &N& Q & c\\ \hline
 \zeta^n\ne1&n&\chi_{n\nu_j}&(\zeta^n-1)/n_i\\
 \zeta^n=1&n+1&\displaystyle\sum_{u}\chi_{(n+1)\nu_j-\alpha_u}
                          &(1-\zeta)/n_i
\end{array}
\]
The sum uses all inactive neighbors \(u\) of \(j\). Call these
two rows red and blue, respectively. The blue row needs \(n\ge3\).
The lowest terms involving \(q\) have cost \(N\) and equal
\[
                          c q^N Q.                              \tag{1}
\]
The same cost applies to all angles attached to \(j\). A free
neighbor \(1\ne j\) occurs only for \(i=3\). In that case put
\(p=y_1,r=n_1\). Its first term is
\[
 \begin{cases}
   (\zeta^r-1)p^r/n_i & \zeta^r\ne1,\\
   (r/n_i)c p^r q^N Q & \zeta^r=1.
 \end{cases}                                                    \tag{2}
\]
For a position \(k\) after \(j\), write \(m=n_k\). Use
\(C_k=\chi_{m\nu_k}\). Define \(H_{jk}\) to be zero when
\(k\sim j\). Otherwise define
\[
 H_{jk}=\begin{cases}
   \chi_{n\nu_j+m\nu_k} &\text{red},\\
   \displaystyle\sum_{u\sim j,\ u\notin S,\ u\not\sim k}
      \chi_{(n+1)\nu_j-\alpha_u+m\nu_k} &\text{blue}.
 \end{cases}
\]
The first term involving \(k\) has cost \(N+m\) and equals
\[
           c q^N y_k^m (Q C_k-H_{jk}).                         \tag{3}
\]
When the inactive leaf \(b=6\) is present and \(k=5\), remove
the common satellite character \(h_m(z,z^{-1})\) from the
bracket, with \(z,z^{-1}\) its defining letters. In other words,
the dependence on this last pair is through
\(h_m(y_5z,y_5/z)\). The first term for an active \(l\) after
\(k\) is (3) multiplied by \(y_l^{n_l}\) and has cost \(N+m+n_l\).

The amplitudes in these formulas are nonzero. In (3) the bracket
is positive for positive real angular letters. The product of
two characters contains the Cartan component with multiplicity
one. On a shared angular component a pair of nontrivial
representations gives strictly more than that component. This
follows also from the Weyl dimension formula applied to a positive
root meeting both highest weights. In the blue case
\((n+1)\nu_j-\alpha_u\) still has positive label at \(u\).

### Verification in the shifted numerator

Group by the Levi comprising all inactive nodes and \(i\).
After multiplying by \(1-x\) each transverse term of the
normalized numerator contains
\[
                       1-x^{n_i+\sum_{t\sim i} e_t},
\]
where \(e_t\) is its active transverse deficit. Its other factors
are the signed mass monomial, and the character on the inactive
diagram. Indeed the Levi representation at \(i\) is the
corresponding A1 string. The lowest term at \(y=0\) is
\(1-x^{n_i}\). All remaining denominator factors are units
there at general angles. Thus the numerator has the same
implicit zero. This interpretation by Levi characters is regular
also on angular reflection walls.

For terms with \(e_t\le n_t+1\) at every transverse position,
the exact rule is as follows.

* The set \(D\) of used active transverse positions is independent
  in the diagram. Choose an independent set \(B\) of inactive
  nodes adjacent to \(D\), with at most one member adjacent to
  each used position.
* Reflect first at \(B\), then at \(D\). The sign is
  \((-1)^{|B|+|D|}\), the exponents on \(D\) are
  \(e_t=n_t+|\{u\in B:u\sim t\}|\), and the angular character
  has highest weight \(\sum_{t\in D}e_t\nu_t-\sum_{u\in B}\alpha_u\).

Here is a finite proof of exhaustiveness valid for all labels,
implemented in the [checker](tools/check_e6_all_free.py).
Use the six columns of the simple coefficients of
\((1-w)\omega_l\) for the Weyl element \(w\). Start with zero.
Left reflection at row \(v\) replaces the row by its negative
plus the row unit plus the sum of its neighbors. This enumerates
51,840 distinct matrices. Their signs are tracked by reflection.
Keep those with no left descent on the retained Levi, tested by
the positive labels of \(w\rho\) there. All matrix entries are
nonnegative. In any used row the diagonal is positive, also
checked, so the stated budget demands diagonal one and allows
at most a single extra unit, necessarily at an inactive node.
This filter is independent of the positive labels. For each of
the fourteen rows the retained signed matrices are exactly the
set in the rule. This is a Weyl group check, with no growth
assumption.

At \(x=\zeta\) a term without either neighboring position
vanishes, and a blue neighboring exponent at its minimum does
not change this. The numerator rules therefore give (1)
directly by implicit differentiation in log \(x\). In (2)
a red neighbor works identically. A blue \(p\) changes the
derivative of \(1-x^{n_i}\) by the relative multiplier
\(-(1+r/n_i)p^r\), and the term of (1) in the numerator by
\(-p^r\). This gives the difference \(r/n_i\).
With \(q=0\) and blue \(p\) the implicit zero stays fixed,
by the isolated A2 numerator or because all shifted labels
on that A2 are divisible by the order of \(\zeta\).

For (3), terms at the minimum \(m\) of \(k\) divide the implicit
right side by \(1-y_k^m C_k\) to this order. The simultaneous
term subtracts \(H_{jk}\). In the blue case a correction at an
inactive \(u\) also adjacent to \(k\) would increase the
\(k\)-exponent, so this correction is absent in \(H_{jk}\).
For \(l\) write \(v=y_l^{n_l}\). Its simultaneous presence
with \(k\) at the two minima is impossible by adjacency. The
relevant quotient through these degrees becomes
\[
       \frac{Q(1-v)-y_k^m H_{jk}}{1-v-y_k^m C_k},
\]
giving the asserted coefficient. No lower degree can involve
\(k\) without \(q\), or \(l\) without both earlier letters.
Setting a separating active letter zero leaves disconnected
parabolic factors and the implicit zero loses all dependence
on the other side. An active occurrence in any term costs at
least its shifted label. A blue \(q\) at its minimum can
contribute only through the prior displacement or another
neighbor at \(i\), at extra cost at least two. Thus after the
minimum power at each required position, the sole possible
increase by one in (3) is the displayed blue correction.
These arguments also justify the truncation bounds just used.

## 2. The determinant at the successive costs

Scale \(y_t=\epsilon Y_t\). Keep angular letters arbitrary units.
We suppress uppercase changes on \(p,q\) when taking homogeneous
parts. For a cost \(s\) substitute \(w=\epsilon^{s-1}Z\).
The remaining directions consist of masses of cost at least
\(s\) and the angular components not yet taken. At cost \(s\)
the *arriving* directions are those taken at that cost.
Let \(a\) denote the remaining mass heights with zeros on angles.
Let \(D_s\) and \(M_s\) be the restrictions to remaining log
directions of the following forms.
\[
 \begin{split}
 D_s&=D^2\sum_{t\ne i} L_t Y_t P_t,\qquad
    L_t=\begin{cases}L&t\sim i,\\1&t\not\sim i,\end{cases}\\
 M_s&=B_* D^2\big(\text{degree }s\text{ part of }X_0\big).
 \end{split}
\]
The sum is over transverse active positions. The form \(M_s\)
is block diagonal on the arrivals by (1)–(3), and zero on all
later directions. The initial determinant equation at this
scale is
\[
                     \det_{\ker a}(ZD_s-M_s)=0.                 \tag{4}
\]
A one-dimensional remaining space gives no root.

We justify use of the full determinant at possibly unequal costs.
Use the log edge direction with log transverse directions adjusted
to keep \(w\) fixed. Write \(B=x\partial_x f\) at the implicit
point, let primes mean log differentiation in transverse and
angular directions at fixed \(w\), and put
\(v=a_{\rm all}+a_iX'\), \(g=(\log B)'\). The transverse block
of \(D^2\chi_\lambda/t^\lambda\) then equals
\(-B X''+w vv^t\), with mixed column
\(-B(v-g)+a_i wv\). Here the weights in \(a_{\rm all}\)
are the heights on *all* transverse positions and zero on angles.
The shear adding \(\eta wv\) copies of the edge direction to
the transverse directions uses the regular solution of
\(1+2\eta(-B+a_iw)+\eta^2 w H_{11}=0\), with \(H_{11}\)
the edge entry. As in [§5 of the terminal argument](WALL_TERMINAL.md)
the new transverse block is \(-B X_0''+wT\) with
\[
  T|_{w=0}=(\log B)''-gg^t+(vg^t+gv^t)/2.
\]
This follows by differentiating \(X_w=1/B\) twice. The mixed
column tends to \(-B_*a_{\rm all}\). The first transverse
terms of \(f\) are \(S_d(x)(1+\sum L_t(x)y_tP_t)\), with
\(L_t(x)\) equal to \(1+x\) or 1. Since \(X_0\) has no
linear term, \(T\) starts to first order in \(\epsilon\)
with \(D_s\) on the remaining height kernel. Terms with a
height factor vanish on that restriction.

A mixed Hessian entry reaching cost \(s\) uses displacement
of degree at least \(s\), by §1. Earlier diagonal blocks
are nonsingular at their own orders on the full arriving
spaces. Indeed, after dropping nonzero scalar factors each
is a positive sum of squared weights at positive real arguments,
spanning the corresponding mass and angular spaces. This uses
the nontriviality on every incident angular component of \(Q\),
and for a last pair the defining A1 symmetric power. Different
blocks at equal cost have no mixed leading terms. Eliminating
earlier blocks therefore leaves the order \(s\) remaining
transverse block and the order-zero mixed column unchanged.
The edge entry after this operation may have a pole, but of order
strictly less than \(s\), so the leading bordered determinant
uses the limiting mixed column twice. This proves (4).

At a nonfinal cost, the restriction in (4) has as many nonzero
roots, with multiplicity, as arriving directions. To see this,
absorb \(L_t\) in the masses to make \(D_s\) positive definite
at positive real choices. Every remaining angular component
is spanned by weight differences. The projection from the
height kernel onto the arriving directions is surjective since
a later mass remains. Eliminate its kernel by the positive
form. The arriving \(M_s\) is generically invertible there,
giving the count after removing zero roots. At the final cost
there is one fewer root than arriving directions. The two
determinants on the height kernel are generically nonzero
separately. For \(M_s\) choose phases independently on the
final masses to make the blocks positive. Their amplitudes
involve only earlier directions. These counts total four.
They exhaust the roots approaching \(w=0\) since the first
transverse determinant, at order four, has a zero there of
order four. In detail, its coefficient is proportional to
\[
 W(x)S_d(x)^4\det_{\ker a_{\rm all}}
        D^2\left(\sum L_t(x)Y_t P_t\right)
\]
with \(W=S_d(x\partial_x)^2S_d-(x\partial_x S_d)^2\), by
the two-edge-column expansion. Both remaining factors are
nonzero at \(\zeta\) for general directions. The counts by
successive scales can be read by polynomial continuity in
small disjoint neighborhoods of the nonzero roots after each
rescaling. Simplicity is unnecessary for this count.

### What would an edge root force?

At \(y=0\) the restriction of \(A\) equals the edge factor
times its angular product from the [vertex table](E6_ALL_VERTEX.md),
up to units. Indeed it divides every coefficient of the first
transverse determinant. In every mass multidegree these
coefficients separate as a factor in \(x\) and a factor in
the angles. This proves the separation by unique factorization,
and setting \(x=0\) determines the angular product. Thus an
edge zero persists at general angles. Its Weierstrass polynomial
in \(w\) is monic with power series coefficients in the \(y_t\).
These coefficients are Laurent in the angular variables after
inverting the indicated angular powers. This follows also
by formal preparation, since \(B_*\) is a constant unit
and the leading unit of \(A\) at the chosen zero is invertible
in that localization.

At the *first* scale with any selected nonzero root, substitute
\(w=\epsilon^{s-1}Z\) in this monic equation. The leading
polynomial, after dropping zero roots for the later scales,
is a monic factor of the nonzero part of (4). All its coefficients
are **polynomial in the mass directions**, with only the
angular denominators just described. In particular the sum of
selected leading roots must have this property. When just one
simple nonzero root occurs at the final scale, the next
coefficient of that root must also have the same property if it
is the first selection. These assertions concern the monic
equation for \(A\), not arbitrary factors of the full critical
equation. We show that no first selection is possible.

## 3. Excluding every nonfinal selection

Fix a nonfinal cost. After absorbing \(L_t\), take positive
masses and positive angular arguments. Up to a common nonzero
complex scalar we can make \(M_s\) real symmetric on the arrivals.
For simultaneous arrivals of \(p,q\) in (1)–(2), the two
coefficients agree up to sign since \(r=N\) and \(p\) is red.
All subsequent terms from \(q\) have a common phase, with
positive real residual amplitudes. A blue \(p\) introduces
\(L^{-r}\), real since \(\zeta^r=1\).
If a red \(p\) arrives with a term after \(q\), use the phase
of the already eliminated \(q\) to align them. This does not
affect \(D_s\). These choices are Zariski dense in the required
mass parameters. More explicitly, earlier masses with a chosen
phase can range independently on rays, and the phase adjustment
involving \(q\) uses no remaining mass.

Scale *all later* masses by \(\tau>0\). On the arriving space,
after eliminating later directions as above, (4) gives the
nonzero generalized eigenvalues of
\[
                    Z(D_{\rm arr}+\tau B_0)-M_{\rm arr}.
\]
The first form \(D_{\rm arr}>0\) comes from the arriving masses
alone. The correction \(B_0\ge0\) is obtained by minimizing
the later mass form over later coordinates subject to the
height constraint. Its kernel consists of arriving vectors
whose mass part pairs to zero with the arriving heights
and which vanish on every angular component also touched by
a later position. Indeed a zero for the later form forces
all later masses and all its incident angles to vanish, by
the positive outer products and the spanning of each irreducible
component by weight differences. Conversely these conditions
permit the zero extension. Elimination is valid since the
later form is positive definite on the kernel of the projection.
This establishes the formula, including the linear dependence
on \(\tau\).

All eigenvalues stay bounded as \(\tau\to\infty\), by the positive
lower bound for the first form. A monic selection has coefficients
polynomial in \(\tau\), so they are constant. A constant nonzero
eigenvalue requires an eigenvector in \(\ker B_0\). Indeed take
a differentiable real kernel vector on an interval of constant
rank and differentiate its equation, contracting with that
vector. The \(B_0\)-norm is zero. It remains to exclude such
eigenvectors for general choices.

The arriving blocks have disjoint spectra generically since a
block of exponent \(e\ge2\) scales by the \((e-1)\)-st power
of its own independent mass. Thus one block would have an
eigenvector with mass coordinate zero and all shared angular
coordinates zero. Scalar blocks and blocks without private
angles already give a contradiction. For a last A1 satellite
with \(m\ge2\) the two forms are the log Hessians of
\(y(z+z^{-1})\) and \(y^m h_m(z,z^{-1})\) up to scale.
At \(z=1\) the mixed entries vanish. Under a small log perturbation
the first variation of the mixed row of the pencil at the
angular eigenvalue is nonzero, since the two mass powers
are \(1,m\). The same reasoning covers a single private A1
at \(j\), holding the shared angles at identity.

### The private A2 and the product of A1 and A2

Only \(124,134\) require this additional test. In both the
attachment of \(j=4\) has defining character \(P=T_2 T_3\),
where \(T_d\) denotes a sum of \(d\) letters of product one.
The A2 is private. In \(124\) the A1 is shared and we keep it
at identity. With superscripts recording alphabet sizes,
\[
 \begin{split}
 Q_{\rm red}&=h_n^{(2)} h_n^{(3)},\\
 Q_{\rm blue}&=h_{n-1}^{(2)}h_{n+1}^{(3)}
                        +h_{n+1}^{(2)}s_{n,1}^{(3)}.
 \end{split}                                                     \tag{5}
\]
At the identity use the log directions \((1,-1)\) and
\((2,-1,-1)\) respectively. The second moments of \(P\) are
6 and 12. Write \(m_1,m_2\) for those of \(Q\), and \(R_3\)
for its A2 third moment divided by \(m_2\).

| Row | \(m_1\) | \(m_2\) | \(R_3\) |
|---|---|---|---|
| Red | \(n(n+1)^2(n+2)^2/6\) | \(n(n+1)^2(n+2)(n+3)/4\) | \((2n+3)/5\) |
| Blue | \(n(n+1)^2(n+2)(n+3)/2\) | \(n(n+1)(n+2)(3n^2+13n+16)/4\) | \((n+4)(6n^2+11n-1)/(5(3n^2+13n+16))\) |

Thus \(2m_1>m_2\), and \(R_3>1\) since \(n\ge2\) in red
and \(n\ge3\) in blue. The formulas follow by
\(s_{n,1}=T_3 h_n-h_{n+1}\) and the Taylor coefficients
\(\binom{n+2}{j+2}\) of \(h_n(1+t,1,1)\) at order \(j\).
On A1 the second moment of \(h_n\) is \(n(n+1)(n+2)/3\).
We give further checks in §7.

Consider a putative angular eigenvector with zero mass component.
At identity each angular eigenspace lies in just one simple
component by the moment inequality. Scale the forms so that
the two masses in the comparison are \(yP\) and \(y^N Q\)
at \(y=1\). Perturb the private angular logs by \(\epsilon\xi\),
taking traceless generic directions on each component.
In A2 the angular eigenvectors in the limit must be eigenvectors
of the compression of \(\operatorname{diag}(\xi)\) to the
sum-zero space. Indeed the invariant cubic on this space
is proportional to the sum of cubes, and \(R_3\ne1\) gives
a nonzero multiple of this compressed diagonal in the first
variation of the pencil. There is no invariant mixed cubic.
For generic \(\xi\) both eigenvalues are simple, and every
eigenvector \(v\) has \(\xi^tv\ne0\). Otherwise \(v\) would
already be a coordinate eigenvector of the uncompressed
diagonal. The analogous pairing is immediate in dimension one.
If \(\rho\) is the angular eigenvalue at identity, the mass
row evaluated on this vector has first derivative
\((N-1)\rho (D^2P)(\xi,v)\ne0\). Variations of the eigenvector
and eigenvalue do not affect this derivative since the mixed
row vanishes at identity. This excludes the required eigenvector.
One may take limits along real perturbations of the symmetric
pencil, or use compactness of the unit eigenvectors and their
first variation equation. Testing shared angles at identity
suffices since existence of such a projective eigenvector is
closed where the compared forms are invertible.

This finishes the exclusion at every nonfinal cost.

## 4. Final arrival involving the first nonfree neighbor

If \(q\) arrives at the last cost, the only case is
\(134,i=3\), with red \(p\) arriving earlier or at that same
cost. If earlier, (4) reduces up to units and constant changes
of \(Z\) to the purely angular pencil
\[
                        ZD^2P-D^2Q                              \tag{6}
\]
of (5), since the remaining height fixes the mass direction.
By the vertex table, among angular characters only the A1
character \(T_2\) can occur in a denominator for the coefficients
of a selection. We prove that (6) has no nonconstant monic
factor with coefficients regular even after inverting \(T_2\).

At identity the A1 root is simple and separated from the A2
roots. Hold A1 at the identity and let A2 vary. The A1 root
is rational by symmetry, given by the ratio of the A1 second
moments. If selected, it satisfies the monic equation on this
whole slice by continuation. The denominator is \(2T_3\).
In red the numerator is a positive constant times \(h_n^{(3)}\).
In blue its residue modulo \(T_3\) is a nonzero constant times
\(h_{n+1}^{(3)}\), since the A1 second moments at \(n-1,n+1\)
are distinct. Both numerators are nonzero generically on
\(T_3=0\). Indeed on that divisor the complete homogeneous
generating function is \(1/(1+e_2 z^2-z^3)\). Each coefficient
of index at least two is a nonzero polynomial in \(e_2\),
and \(e_2\) can vary freely by taking the three roots of a cubic
of product one. The resulting pole is impossible.

A factor selecting either A2 root at identity must select both.
The tangent determinant at that eigenvalue in log coordinates
is the determinant of the compression of
\(\operatorname{diag}(\delta+\gamma \xi_j)\) to the traceless
space, up to a nonzero constant. Here \(\delta\) is the
eigenvalue displacement, \(\sum\xi_j=0\), and \(\gamma\ne0\)
by the cubic comparison. In the three independent entries
\(u_j=\delta+\gamma\xi_j\) it is the irreducible quadratic
\(u_1u_2+u_1u_3+u_2u_3\). The pencil's top coefficient is a
unit at identity, so after specializing a monic factorization
there a splitting into two factors vanishing at that eigenvalue
would contradict irreducibility of this tangent determinant.

With A1 fixed at identity take the A2 line
\((b^2,b^{-1},b^{-1})\), \(y=b^3\). Selection of both roots
would include the radial one, again a rational ratio of second
moments on this line by symmetry. Its denominator equals
\(2b^{-1}(4y+2)\). At \(y=-1/2\), its numerator multiplied by
\(b^N\) equals
\[
 \begin{cases}
  2(n+1)^2(n+3)(3n-2+2y^n)/9 &\text{red},\\
  (n+1)(n+2)(9n^2+45n-10+(6n+10)y^n)/9 &\text{blue}.
 \end{cases}
\]
These are nonzero. To verify them set
\(h_n(y,1,1)=(n+1-(n+2)y+y^{n+2})/(1-y)^2\).
Use \((3y\partial_y-N)^2\) on
\((n+1)h_n\) in red or \((n+2)(2+y)h_n-2h_{n+1}\) in blue.
Thus this root also has a forbidden pole. The argument is
unaffected by taking the monomial coordinates used in §1.

### Simultaneous \(p\) and \(q\) in this row

Here \(r=N\). Eliminate the \(p\)-coordinate by the heights,
so its log displacement is \(-a_j/a_1\) times the log displacement
of \(q\). Work over the field of angular rational functions
and general nonzero \(q\). In the mass, angular splitting of
(4) only the mass diagonal depends on \(p\). It is changed by
\[
                    \beta(LZp-c_1p^N),\quad
       \beta=(a_j/a_1)^2,\qquad c_1=r^2 B_*(\zeta^r-1)/n_i\ne0 .
\]
The remaining forms in (4) are \(LqD^2(yP)|_{y=1}\)
and \(B_* c q^N D^2(y^N Q)|_{y=1}\), using an auxiliary mass
\(y\). At \(p\to\infty\) three bounded roots tend as a multiset
to (6) up to scalar. Indeed divide the determinant by \(p^N\)
and use the mass diagonal expansion. The one other root is
\[
 \frac{c_1}{L}p^{N-1}
     -\frac{c_1q}{L\beta}
       \left(P-(DP)^t(D^2P)^{-1}DP\right)p^{N-2}
     +O(p^{N-3})+O(p^{-1}),                                      \tag{7}
\]
where the derivatives on \(P\) alone are angular. This follows
by eliminating the angular block at large \(Z\), whose leading
Schur coefficient in the mass entry is
\(Lq(P-(DP)^t(D^2P)^{-1}DP)\).

If the selection contains bounded roots only, its coefficients
are bounded polynomials in \(p\), so taking the limit gives a
forbidden monic factor of (6). If it contains the large root
and any bounded roots, extract the coefficient of \(p^{N-1}\)
in its monic polynomial. Up to \(-c_1/L\) this is the monic
equation of the selected bounded limits, again forbidden.
These limits can equally be taken over a Puiseux field, since
the leading polynomial of the bounded roots was just computed.
Thus only the large root could be selected. But the coefficient
of \(p^{N-2}\) in (7) has a pole on the same A2 line at \(y=-1/2\).
The angular gradient there is purely radial and nonzero, while
the radial second derivative vanishes simply. This is impossible
for a coefficient regular off \(T_2=0\), including when \(N=2\).

## 5. Final arrivals of distinct positions

Only scalar positions and possibly one A1 satellite pair remain
after \(q\). A lone scalar contributes no root. We first treat
two or three scalars, allowing the separate position \(p\)
from (2). In each case use \(Y_t\) for its mass direction,
\(m_t=n_t\), and let
\[
        D_t=L_t P_t Y_t,\qquad M_t=c_t m_t^2 Y_t^{m_t},
\]
where each nonzero \(c_t\) includes \(B_*\) and the earlier
factors in (1)–(3). These factors use no other final mass.
The final determinant is proportional to
\[
           \sum_t a_t^2\prod_{v\ne t}(ZD_v-M_v).                \tag{8}
\]

For three positions (8) is an irreducible quadratic over the
field of the mass directions, even with the earlier field
algebraically closed. Eliminate the third coordinate by its
height and set \(Y_3=0\) in this restricted pencil, renumbering
for this argument only. The two roots are the first two ratios
\(M_t/D_t\). Make them equal at nonzero masses. Their difference
is a local coordinate. At the crossing the first variation in
\(Y_3\) is a rank-one matrix with nonzero off-diagonals, since
the common root is nonzero, \(L_3P_3\ne0\), and \(m_3\ge2\).
Consequently the initial discriminant is a square of a linear
form with nonzero difference coefficient plus a nonzero
multiple of \(Y_3^2\). This cannot be a square. The restricted
leading coefficient is a unit at the crossing, so a rational
factorization would contradict this local test by integral
closedness.

The sum of these two roots is
\[
       \sum_t M_t/D_t -
       \frac{\sum_t a_t^2 M_t/D_t^2}{\sum_t a_t^2/D_t}.          \tag{9}
\]
Three positions can occur only on \(12346,i=3\), with
\(p,2,6\) final. The exponent of \(p\) is greater than two,
either from blue \(p\) or because red \(p\) arrives with terms
after \(q\). On the zero locus of the denominator in (9)
let \(p\) tend to infinity, keeping the two other letters
bounded and nonzero. The numerator has a growing term which
cannot cancel. Thus the sum has a pole, excluding selection.

For two scalars, the unique root is
\[
                \frac{a_2^2 M_1+a_1^2 M_2}
                     {a_2^2 D_1+a_1^2 D_2},                    \tag{10}
\]
again with local indices. A cancellation needs equal exponents
and proportional earlier coefficients after dividing each by
\((L_tP_t)^{m_t}\). In particular, an already eliminated angular
component still contributes its character to the scalar comparison.
We give the full check because a shared inactive chain can
supply the same preceding mass on both paths.

* A last \(l\) and another position after \(q\) have different
  preceding paths. A red \(p\) with a position after \(q\)
  also has a different preceding path.
* Two positions \(k\) after \(q\) without a satellite and
  without an \(l\) can occur together in \(1236,1246\), or
  \(12346\) at \(i=3\). Their \(L_t\)'s are one. For even
  common exponent cancellation is impossible by the positive
  real angular coefficients after removal of the common factor.
  Let the common exponent be \(m\ge3\). In comparing positions
  \(k,k'\) multiply their brackets in (3) by \(P_{k'}^m,P_k^m\),
  respectively.
  In \(1236\) the shared A2 is attached to \(j\) and node 2
  at one end, and to node 6 at the other. Use labels with the
  first end first. In red, the top labels of the two products
  are \((n+m-2,1+m)\) and \((n-1+m,m-1)\), by the Pieri rule
  after removing the Cartan summands. In blue, the first
  product contains the highest weight \((n-1+m,1+m)\).
  The second has only strictly lower weights since its Cartan
  summand was subtracted. In \(1246\) there are two A1 factors.
  For position 1 the largest first A1 label after multiplication
  is \(n+m-2\) in red and \(n+m-1\) in blue. In the latter case
  use the summand of \(Q\) corrected at that A1, and subtract
  the Cartan component in the other summand. For position 6
  this label is \(n+m\) in red and \(n+1+m\) in blue. In
  \(12346\) position 2 is direct, whereas position 6 uses
  the shared A1. The respective products in red have top
  labels \(n+m\) and \(n+m-2\). In blue they are
  \(Q T_2^m\) and \(Q h_m^{(2)}\), nonproportional since
  \(T_2^m\) and \(h_m^{(2)}\) have different coefficients at
  the second-highest power and the same leading coefficient.
* A blue \(p\) with a position through a shared component
  leaves the same common exponent \(r=m\ge3\) to test.
  The cases are \(1346,12346\) at \(i=3\). The shared
  component is A1. Compare \(Q T_2^m\) at this component
  with the bracket in (3). In red at \(q\), use the
  difference \(n+m>n+m-2\) of the top shared labels.
  In blue, when a private A1 is also present, the largest
  shared label in \(Q T_2^m\) is \(n+1+m\) and in (3) is
  \(n+m-1\), just as on \(1246\). Without the private A1,
  compare \(Q T_2^m\) and \(Q h_m^{(2)}\) as above.
* A blue \(p\) and a direct position require \(12346,i=3\)
  with position 2 and \(r=n_2\). Cancellation in (10) would
  require the following identity, now using the diagram heights.
  \[
        \frac r{n_i}=(-1)^{r+1}(a_2/a_1)^{2(r-1)}L^r .
  \]
  We have \(a_2>a_1\) by the inverse Cartan matrix since
  \(d_1=d_2>0\). Apply a cyclotomic automorphism so
  \(\zeta=e^{2\pi i/h}\), \(h\) its order. Here \(h\mid r,n_i\).
  At \(h=3\) the right side is negative. At \(h\ge4\)
  its modulus is at least \(2^{r/2}>r/h\). Both contradict
  the identity.

Thus (10) always has a forbidden pole.

## 6. The last satellite

This occurs only for \(135,1235,1245\), at \(k=5\). Use
\(u=y_5 z,\ v=y_5/z\) for the two letters of its A1 satellite,
with \(z,z^{-1}\) the defining angular letters there. They
are independent over the earlier field. Indeed after centering
on the *other* components one can use the root letters
\(u,v/u\) up to monomials in earlier angles. In the leading
pencil use the directions of \(u,v\) with the same notation.
Both heights are \(a=a_5/2>0\). Put \(m=n_5\).
On this pair \(D_s\) is diagonal with entries \(L_0 u,L_0 v\),
where \(L_0\) is one for a direct position and the shared
defining character otherwise. The displacement Hessian uses
\(C h_m(u,v)\) with \(C\ne0\) by (3), incorporating \(B_*\).
The angular product of \(A\) at zero active letters does not
involve the satellite, by the vertex table. In particular the
coefficients of a selection are regular at \(u+v=0\) for
general earlier angles. They are rational in \(u,v\) over the
earlier field, since the root-letter description does not
require taking a square root there.

### With one more position

In \(1235,1245\) there can be a final scalar position together
with this pair. We recall the discriminant test of
[the terminal argument, §7](WALL_TERMINAL.md) to make its
hypotheses explicit. Eliminate the \(v\)-coordinate by the
height relation. At \(v=0\) the two roots are
\[
          C m^2 u^{m-1}/L_0\quad\text{and}\quad M_t/D_t
\]
for the other position \(t\). They meet simply in \(u\)
at nonzero values. At that crossing the off-diagonal coupling
in the first \(v\)-variation, up to the height ratio and sign,
is \((2-m-m^2)C u^{m-1}\ne0\). This follows by differentiating
the \(vv\) entry minus the \(uv\) entry of \(M-ZD\).
The same local quadratic discriminant test as in §5 forces
both roots to be selected together.

Their sum is given by the matrix version of (9), replacing
the first term by \(\operatorname{tr}(D^{-1}M)\) and the
numerator and denominator of the correction by
\(a^tD^{-1}MD^{-1}a\) and \(a^t D^{-1}a\) in the three
directions. This follows by expanding the bordered determinant
at infinity. At the denominator zero let \(v\to0\), holding
\(u\) general and solving for the scalar letter, which has
order \(v\). The \(vv\) term in the numerator has order
\(v^{-1}\) with coefficient a nonzero multiple of \(u^{m-1}\)
from the \(u^{m-1}v\) term of \(h_m\). The remaining terms
are bounded, including the scalar term since \(n_t\ge2\).
Hence the sum has a pole at general nonzero letters on this
denominator locus. The polynomial condition in the masses
rules this out.

### The pair alone

Write \(\partial_-=u\partial_u-v\partial_v\).
The sole candidate at its cost \(s=N+m\) is
\[
             R_0=C\,\frac{\partial_-^2 h_m(u,v)}
                                {L_0(u+v)} .
\]
For even \(m\) the numerator at \((1,-1)\) is \(C m(m+2)\),
giving a pole. For odd \(m\ge3\) we need the coefficient one
order later. We include its derivation since an extra
shared-angle term is present in two diagrams.

At cost \(s+1\) keep just degree \(m+1\) in \(u,v\) in
the displacement, with the same factor \(B_*\). Its expression is
\[
                  -C'uv h_{m-1}(u,v)-C''h_{m+1}(u,v).           \tag{11}
\]
Both constants use the same earlier power \(q^N\) and phase
as \(C\). Hereafter set the shared angles to identity for
the coefficient test. This is permitted in the identities
of rational coefficients derived at general letters.
We have
\[
       0<C'/C<2,\qquad C''/C\ge0,\qquad L_0=t\in\{1,2,3\}.
                                                                    \tag{12}
\]
For direct attachment in \(1245\), \(t=1,C'=C,C''=0\).
Otherwise \(t=2,3\) for \(1235,135\) respectively. Both \(j\)
and 5 attach to the same end of the shared factor. Put
\(D_a=\binom{a+t-1}{t-1}\) and omit the common factor
\(B_* c q^N\) in the following comparison.

* For red \(q\), the value of \(C\) is
  \(D_nD_m-D_{n+m}\). For \(C'\) increase \(m\) by one.
  Their ratio is \((m+1)/m\) when \(t=2\). When \(t=3\)
  the difference is \(mn(mn+3m+3n+5)/4\), giving ratio
  at most \((1+1/m)^2<2\).
* For blue \(q\) they are \(Q(1)D_m,Q(1)D_{m+1}\), with
  ratio at most \(3/2\).
* In both cases the ratio for \(C''\) is nonnegative.
  Indeed a correction at 6 gives the changed-label rule
  for \(C'\), contributing the factor \(uv h_{m-1}\).
  A correction at the shared attachment, instead of 6,
  contributes \(h_{m+1}\). Its term in the implicit denominator
  gives \(Q\) times the corresponding corrected angular character
  with a minus sign in (11). In red it cannot occur simultaneously
  with the minimum at \(j\). In blue the simultaneous term
  arises by using the shared inactive reflection **once** before
  both active reflections. Its sign is negative by the rule
  of §1, giving an additional nonnegative contribution to \(C''\).
  These exhaust the possibilities with \(m+1\) at 5, since a blue
  \(q\) at exponent \(n\) would require another displacement
  at cost at least two.

The pure square coefficient in the log of \(B\) on the two
last letters, using no earlier mass, is \(g_2=t/2\) at the
shared angular identity. The linear coefficient is \(L_0\).
Indeed at such transverse degrees one and two the numerator
does not use position 5 since \(m\ge3\). The inverse denominator
on the component including 5, its satellite and possibly the
shared chain is the product over the first-layer weights
there. The component is a chain so there is no root using
position 5 twice. This gives \(L_0(u+v)\) and
\(g_2(u^2+v^2)\) in the log. The displacement does not affect
these pure low degrees.

On the two last coordinates use the vector
\((a-\epsilon L_0 v,-a+\epsilon L_0 u)\) perpendicular to
the mixed column through first order, by the \(v-g\) formula
in §2 (there \(v\) denotes a column). Call the numerator and
denominator corrections in the next quotient \(N_1,D_1\).
As in [the terminal calculation, §8](WALL_TERMINAL.md), keeping
degree \(m+1\) in the next numerator \(N_1-R_0D_1\), the
values at \((1,-1)\) are
\[
 \begin{split}
 R_0&=C(m+1)((m+1)^2-3)/(2L_0),\\
 N_1&=2a L_0 C m(m+1)+a^2 C'(m^2-1)
                         -a^2 C''(m+1)(m+3),\\
 D_1&=8a^2g_2+4aL_0^2.
 \end{split}                                                      \tag{13}
\]
For example \(R_0\) is evaluated by differentiating the
divisible numerator at \(u+v=0\). The mixed vector correction
in \(N_1\) uses homogeneity and \(\partial_- h_m(1,-1)=m+1\).
The other contributions follow by applying \(\partial_-^2\)
to (11) and to the two pure log squares. These evaluations
use the alternating sums of powers through degree three,
or the geometric series for \(h_m\).

Here are the order checks for (13). Use the sheared matrix
of §2 with \(w=\epsilon^{s-1}(R_0+O(\epsilon))\).
First pivot on the edge and one last mass, a unit two-by-two
pivot. Restrict transverse vectors to the kernel of the actual
mixed column by adding that last direction. The correction
from this unit pivot on two last entries has order at least
\(2s>s+1\). The change in \(wT\) from replacing \(T\) by
its value at \(w=0\) is \(O(w^2\epsilon)\). On the mixed
kernel at \(w=0\) the terms
\(-gg^t+(vg^t+gv^t)/2\) vanish. A first-order change of \(B\)
multiplying the leading numerator is zero in the required
degree on \(u+v=0\). Terms using an earlier mass in the
second-degree log expansion have last degree at most one.
Mixed entries between an earlier and a final direction, at
order \(s\), have last degree at least \(m\) there. The
displacement needs \(m\) powers and the perturbation has \(R_0\)
of last degree \(m-1\) times a last linear term. The same holds
for entries produced by the mixed-kernel adjustment, since
one adjusted vector lies in the last pair. The inverse of
the earlier block has order at worst \(1-s\), and at that
order its coefficient is independent of the last letters by
the previous full-block pivots. Thus its Schur correction at
\(s+1\) has last degree at least \(2m>m+1\). The restriction
at \(u+v=0\) here is taken on coefficients before division by
the final denominator. The earlier blocks are invertible at
their orders independently of that satellite.

The next coefficient would have to be regular along \(u+v=0\).
In (13) cancellation, even after dropping the nonpositive
term after division by \(C\) involving \(C''\), would require
\[
 \frac{C'}{CL_0}\ \ge\
 \frac{(4g_2/L_0^2+2/a)((m+1)^2-3)-2m/a}{m-1}.
\]
The right side exceeds \(2\) since \(4g_2/L_0^2=2/t\ge2/3\)
and \(m\ge3\). This contradicts (12). The pole rules out the
last possible selection. Together with §§3–5 this proves the
theorem.

## 7. Verification and scope

~~~sh
python -B tools/check_e6_all_free.py
~~~

The [checker](tools/check_e6_all_free.py) verifies the support
list and the signed low-order numerator terms for the entire
shifted-label range by the six-column test of §1. It verifies
the moment and pole formulas symbolically, with independent
evaluations by interlacing the three-letter characters to two
letters. It also checks the shared dimension inequalities, the
competing height inequality, and sample direct differentiations
in (13). Those samples only check the calculation. The argument
in arbitrary odd degree is the geometric-series evaluation above.
The scale comparison, the spectral implication, the pole
arguments and passage back to the full determinant are proofs
in characteristic zero. No inference about the number of
critical points over a branch value follows from this edge
exclusion alone.

### Second calculation at shared positions

~~~sh
python -B tools/check_e6_all_free_angles.py
~~~

The [second checker](tools/check_e6_all_free_angles.py) works with
the original uncentered lowering letters. It uses neither the
first checker's signed coset list nor the tensor decompositions
above. Keep just \(j,k\) and the inactive nodes. Assign symbolic
shifted labels \(n,m\) at \(j,k\), and one at every other
retained node. Reflect the shifted weight on this parabolic
diagram, using triples of integers for affine-linear deficits
in \(n,m\). In particular the test covers \(n=2\) in red and
\(m=2\). All increments along reduced paths have nonnegative
coefficients since they are pairings with positive coroots.

For clarity, one can remove \(i\) from this calculation. On
pairing the numerator terms by its reflection, the two entries
are precisely at \(i\)-deficits zero and
\(n_i+\sum_{t\sim i} e_t\) by the transverse budget in §1.
The factor at \(x=\zeta\) for the displacement involving \(j\)
is common and nonzero. Denote by \(F_0,D_j,D_k,D_{jk}\) the
four signed alternant coefficients on the smaller diagram
at transverse exponents \((0,0),(N,0),(0,m),(N,m)\).
Do not divide by the inactive denominator yet. The coefficient
in the implicit zero involving both positions is proportional to
\[
                 (D_{jk}F_0-D_jD_k)/F_0^2.
\]
Indeed the simultaneous numerator contributes the first term
and the derivative of the terms of zero \(j\)-degree gives the
second by ordinary division. Two displacement factors both
involving \(j\) cannot contribute. For comparison with a direct
position or blue \(p\), the corresponding numerator is proportional
to \(D_j F_0\).

In the two-position test multiply by \(F_0^2\) and divide each
bracket by the \(m\)-th power of the first ratio at its own
position, now in *uncentered* coordinates. The character ratio
has constant one in those coordinates. The checker obtains it
through inactive degree two from the norm-two vectors with
coefficient one at the chosen position. It retains all terms of
total inactive degree at most two in each normalized expression,
using the binomial expansion of exponent \(-m\). The resulting
two coefficient vectors have a two-by-two minor equal up to sign
to 1 or \(m-1\), for both colors in all four rows
\(1236,1246,12346,1346\). Thus the proportionality obstruction
survives even at the smallest labels. Keeping the first ratios
is necessary here since previously eliminated angular variables
remain parameters.

For (11), set the angular letters other than those at the
satellite to identity by putting their simple lowering variables
equal to \(\exp(-s)\) and extracting the leading coefficient
of the inactive alternant. Its order is the number of positive
roots there, one or three. The script checks the cancellations
at all smaller orders. It keeps the satellite lowering ratio
\(v/u\) free. Before dividing by \(1-v/u\), the constant and
linear coefficients in this ratio of the degree-\((m+1)\)
part, with \(u^{m+1}\) removed, separate the \(h_{m+1}\) and
\(uv h_{m-1}\) terms. The same alternant division as above
therefore recovers \(C,C',C''\) up to a common scalar, using
\(m+1\) instead of \(m\) for the last two and reversing the
sign for those terms. The checker proves the inequalities (12)
by expanding the signed expressions for \(C,C',2C-C',C''\)
in \(m-3\) and either \(n-2\) in red or \(n-3\) in blue.
All nonzero coefficients are positive after the common sign
choice, with \(C''=0\) only at the direct attachment.

### Check against the unmodified six-by-six determinant

~~~sh
sage -python tools/check_e6_all_free_raw.py
~~~

The [direct check](tools/check_e6_all_free_raw.py) addresses
the order comparison at the last pair of §6 by a separate
finite calculation. Use \(\mathbb F_{1009}\), a primitive
third root for \(\zeta\), and the three supports \(135,1235,1245\).
At \(i\) the shifted label is 3. At \(j\) use \(n=2,3\)
and at 5 use \(m=3,5\), taking 2 at any remaining active
node. Use the root letters \(2,3,5,7,11,-1\), replacing the
center by \(x\) and multiplying all other active letters by
\(\epsilon\). The sixth letter is the satellite ratio \(v/u\).

For each of the twelve tests sum the full 51,840-term Weyl
alternants \(A',B'\) of \(\lambda+\rho,\rho\) in simple deficits.
For \(w=\epsilon^{s-1}Z\), \(s=N+m\), solve \(A'=wB'\)
at \(x=\zeta\) by formal Newton iteration. The denominator is
a unit there. Compute the unreduced six-by-six log Hessian of
\(t^\lambda A'/B'\), divided by \(t^\lambda\) and multiplied
by \((B')^2\), directly by the quotient rule. This computation
uses no log shear, no angular characters and no Schur eliminations.
Write \(D=4N+m\) for \(135\), \(D=4N+m+2\) in the other two
rows. At the sixth letter \(-1\) the coefficient of
\(\epsilon^D\) in its determinant vanishes for \(Z=0,1\).
The derivative along this sixth letter, keeping \(w\) fixed
and varying \(x\) implicitly, gives two distinct values.
The zero of their affine interpolation recovers the continued
leading ratio independently of (13). Substitute that value for
\(Z\), and then that value plus \(\epsilon\). In every test
the coefficient of \(\epsilon^{D+1}\) is the same nonzero
residue for both substitutions. In particular the full determinant
exhibits the expected obstruction to a regular next coefficient.
These are finite checks, not a replacement for the argument in
all labels.
