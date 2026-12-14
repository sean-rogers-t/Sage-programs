# Independent check of the free E6 edges

## Result and boundary

Take the complex simply connected E6, Bourbaki numbering, and
the irreducible character of a dominant integral weight with mixed
support \(S\) as in the [vertex theorem](E6_ALL_VERTEX.md).
Work on the root lattice after stripping \(t^{6\lambda}\) from
the logarithmic Hessian determinant. Let \(A\) be the translated
complement of the distinguished prime with constant one.

I find **no nonreal string root on any free active edge of \(A\)**.
Here free means all neighbors are active. The main case is
[the free-node proof](E6_ALL_FREE.md), whose notation I use below.
I checked the two additional reductions at the end of this note.
I use the vertex theorem's angular table and Weyl stability, the
[edge restriction](E6_ALL_EDGES.md) and the
[outer angular proposition](E6_ALL_OUTER.md) as inputs. The
argument allows \(-1\). Together with the curvature exclusion this
is stronger on free edges than the [sieve hypothesis](E6_ALL_SIEVE.md).
Edges with an inactive neighbor, the global sieve and the passage
to branch permutations are independent obligations.

The [review checker](tools/check_e6_all_free_review.py) obtains
the supports from the inactive Weyl orbits of the active simple
roots. These give exactly the tangent rays at the highest vertex.
Indeed a functional nonnegative on their union can be made
dominant by inactive reflections, so maximizes at that vertex.
Each orbit has its own active unit coordinate and constant norm,
so every member gives an extreme ray. Counting nonsimple vertices
on supports of size at least two gives 45 supports and 136 pointed
active edges. Of the latter, 100 touch an inactive neighbor,
27 belong to the free-node proof, six to the consecutive free
nodes and three to the outer pairs. Up to symmetry the free cases
give respectively 14, three and two pointed supports.

## 1. A word proof of the low-order rule

Set \(T=S-\{i\}\) and group by the Levi on its complement. Normalize
roots to squared norm two. For a minimal left representative
\(w=s_{l_1}\cdots s_{l_k}\) each prefix inversion root
\(\beta_r=s_{l_1}\cdots s_{l_{r-1}}\alpha_{l_r}\) meets \(T\).
It is positive and \(w^{-1}\) negates its sign, which cannot
happen for a positive Levi root. The shifted deficit is
\(\sum_r n_{l_r}\beta_r\). In a used transverse row \(t\) the
coefficient of \(n_t\) is positive. Indeed that row requires a
reflection at \(t\), and the coefficient is
\[
   (\omega_t,(1-w)\omega_t)
      = \|\omega_t-w\omega_t\|^2/2>0
\]
by the same inversion sum for \(\omega_t\).

Under the row budgets \(e_t\le n_t+1\), each such coefficient
is one and the row has no other active contribution, since all
active shifted labels are at least two. Thus every occurrence of
an active reflection must use precisely its own transverse row.
There is no reflection at \(i\) and no repeated active reflection.

Now read the reduced word in order of action. Every step increases
its own deficit by a positive integer. Each inactive step must
have a later adjacent step, since otherwise it commutes to a
forbidden left descent (or cancels a repeat). If an inactive
deficit ever reaches two, follow successive later adjacent steps.
The deficit stays at least two at every newly reached inactive
node, by the reflection formula at first use or by strict increase
on reuse. The eventual active step would exceed its budget.
Hence inactive nodes occur only once, with deficit one and
no earlier neighbor. Active nodes are pairwise nonadjacent by
their own budgets. This gives precisely the independent sets
\(B,D\) of §1, with each inactive node in \(B\) adjacent to \(D\).
Conversely reflecting \(B\) then \(D\) leaves positive shifted
labels on the retained Levi and has sign \((-1)^{|B|+|D|}\).
The argument applies to outer pairs too.

At \(x=\zeta\) the \(i\)-factor after multiplying by \(1-x\)
is \(1-\zeta^{\sum_{t\sim i}e_t}\). A blue \(q\) at its minimum
needs a further displacement or another neighbor at cost at
least two. The \(n+1\) term thus supplies the first displacement.
For blue \(p\) the coefficient of \(q^N\) acquires the ratio
\((1-p^r)/(1-(1+r/n_i)p^r)\) through \(p^r\). No \(p^{r+1}\)
term can use an inactive neighbor. With \(q=0\) both shifted
labels on the \(i,p\) chain are multiples of the root order,
so the zero stays fixed. For \(k\) the mixed coefficient is
the product of the separate characters minus the simultaneous
one. For a further \(l\), at the minima of \(k,l\) their joint
reflection is forbidden and the coefficient is unchanged.
Omitting an intervening active position disconnects the
character. These checks give the costs and signs of (1)–(3).

## 2. Selection and collisions

The restriction at zero transverse masses divides every mass
coefficient of the first determinant. Separation of each such
coefficient in edge and angular letters gives the separation of
the restriction by unique factorization. At \(x=0\) its angular
part is bounded by the vertex table. Formal preparation of \(A\)
in \(w=f\) therefore inverts only these angular factors and units.
If \(d'\) roots are selected and the first selected order is
\(s-1\), substitute \(w=\epsilon^{s-1}Z\) and divide the monic
equation by \(\epsilon^{d'(s-1)}\). The constant term in
\(\epsilon\), after removing powers of \(Z\), is monic with
coefficients polynomial in the mass directions. This works with
multiplicities. A unique simple final selection forces \(d'=1\),
so the next coefficient must also be regular.

In the fixed-\(w\) frame the shear of §2 gives the transverse
block \(-BX_0''+wT\), with
\[
 T=-B(X''-X_0'')/w+\eta B(vg^t+gv^t).
\]
At zero masses \(T=0\) for every \(w\). Using \(X_w=1/B\)
recovers the stated \(T|_{w=0}\). One can pivot **first** on
the edge and a remaining mass of nonzero height. Adjust all
other transverse vectors by this mass to annihilate the actual
mixed column. The pivot is a unit and its correction is
\(O(\epsilon^{2s})\) since every transverse entry involving
the chosen mass has order at least \(s\). In this basis the
earlier block has invertible diagonal parts at their own orders,
with mixed entries between unequal orders at least the larger
order. Between equal orders the leading parts are disjoint.
Consequently its inverse has order at worst \(1-s\), and
elimination affects the current pencil only from \(s+1\) on.
The resulting height restriction is (4). The nonfinal counts
are full arriving dimensions by projection onto the arrivals
and positivity of the later metric on the projection kernel.
The final count loses one dimension. Their sum is four, the
exact edge multiplicity from \(W(\zeta)\ne0\), \(L\ne0\) and
the first determinant at general directions.

For nonfinal costs the later metric after projection is
\(D_{\rm arr}+\tau B_0\), with the first term positive definite
and \(B_0\) positive semidefinite. With the \(L_t\) absorbed
in positive masses the displacement blocks can have **opposite**
signs after removal of a common phase. At \(r=N\), red \(p\)
has the same coefficient as red \(q\) and the negative of the
blue one. Later, blue \(p\) uses real \(L^{-r}\). A coincident
red \(p\) after \(q\) allows the earlier \(q\) phase to be
chosen freely. Symmetry suffices for bounded real eigenvalues
and the constant-eigenvalue derivative test. Independent scales
separate the arriving blocks. On a single block the required
vector has zero mass and vanishing shared angles. The private
angular equation can thus be taken **before** the omitted mass
row, even if its eigenvalue coincides with a mass eigenvalue.

For (5) put \(H=((1-yz)(1-z)^2)^{-1}\), \(\Theta=z\partial_z\)
and \(\delta=0,1\) in red, blue respectively. With A1 fixed at
identity, the generating functions of \(b^{n+\delta}Q\) on
\((b^2,b^{-1},b^{-1})\), \(y=b^3\), are
\[
     (\Theta+1)H,\qquad (y+2)(\Theta+2)H-2(H-1)/z .
\]
The radial operator is \(3y\partial_y-\Theta-\delta\).
The checker compares the second and third moments at one and
the second at \(-1/2\) as rational series, using
\(\sum_{n\ge0}\binom nk z^n=z^k/(1-z)^{k+1}\).
This confirms the moment and pole formulas of §§3–4.
In particular \(2m_1>m_2\), and the blue \(R_3-1\) has numerator
\(2(n-2)(3n^2+16n+21)\) over the stated denominator.
The apparent collision at \(n=2\) is excluded by the nonreal
root hypothesis in blue. The A2 first variation therefore splits
by the compressed diagonal at a general traceless perturbation
\(\xi\). No limiting eigenvector is orthogonal to \(\xi\), since
it would be a traceless coordinate eigenvector of the full
diagonal. The mass-row variation is nonzero by the factor
\(N-1\), also in a private A1.

At final \(q\) on \(134,i=3\), only the A1 character may be
inverted. The simple A1 branch on the identity slice has a pole
at \(T_3=0\) by the generating function in §4. The A2 double
branch stays together by its rank-three quadratic tangent cone,
then the radial pole above rules it out. If red \(p\) arrives
simultaneously, expansion in \(p\) gives three bounded limits
and one large root. In a selection containing this root, the
coefficient of \(p^{N-1}\) in the entire monic polynomial is
a nonzero constant times the polynomial of selected bounded
limits. This rules out every mixed selection. The isolated large
root has the stated Schur coefficient at \(p^{N-2}\), singular
at \(y=-1/2\). The bounded part of the mass Schur equation
changes that root only by \(O(p^{-1})\), including for \(N=2\).

## 3. Final scalars and satellites

Two scalar positions with different preceding paths cannot
cancel at the reciprocal pole. Here is another short test for
equal paths. Normalize \( (QC_k-H_{jk})/P_k^m\) by removing
the common highest monomial \(e^{N\nu_j}\). Expand in the
inactive simple lowering letters. For a shared component the
constant is zero and the linear part in **either** color is
\(\sum_{b\sim j,\,b\sim k,\, b\notin S}x_b\). In red this is
the overlap of the two sets of simple first lowerings after
subtracting the Cartan component. In blue each correction
starts with \(x_b\) and is subtracted precisely for \(b\not\sim k\).
The direct position or blue \(p\) uses normalized \(Q\),
with constant one in red and all \(j\)-attachments in blue.

Thus the two shared positions on \(1236\) give \(x_4\) versus
zero at degree one, and on \(1246\) they give \(x_3\) versus
\(x_5\). For \(1346\) the extra private node 2 distinguishes
blue \(Q\). On \(12346,i=3\) with only one shared A1 the blue
shared ratio differs from the direct one by the multiplier
\(h_m/T_2^m=1+(1-m)x_5+\cdots\).
The sole identical angular comparison, blue \(p\) against node
2, needs \(r=n_2\) and the equality of §5.
Here \(3(a_2-a_1)=(-1,3,1,3,2,1)\cdot d>0\).
At order \(h=3\), \(L^r=(-1)^{r/3}\) after conjugation, so
\((-1)^{r+1}L^r=-1\). At \(h\ge4\), conjugation gives modulus
at least \(2^{r/2}>r/h\) on the right.

Three scalars occur only for \(12346,i=3\). In the local crossing
test the coefficient of the off-diagonal first variation is
nonzero, and for the satellite plus scalar it is proportional to
\(2-m-m^2\ne0\). Thus the initial discriminant in each case is
a nonsquare binary quadratic. The leading coefficient is a unit
there, so a split over the function field would split over the
normal local ring. Both roots would have to be selected together.
In (9), the \(p\)-term in the correction numerator grows like
\(p^{r-2}\), \(r>2\), on the indicated denominator. For a
satellite, \(M_{vv}/D_v^2\) instead grows like \(v^{-1}\) while
the scalar term stays bounded. These prove genuine trace poles.

For the last pair alone, \(u,v\) are rational coordinates over
the earlier field. In the original root letters \(x_5\) is
\(u\) times an earlier angular monomial and \(x_6=v/u\).
The vertex table on \(135,1235,1245\) permits no satellite
denominator. In particular taking the square root of \(uv\)
is unnecessary, also in the preceding crossing test.

The sign in (11) at a shared attachment is important. At shared
identity write \(D_b=\binom{b+t-1}{t-1}\) and \(E_b\) for the
dimension with highest weight \(b\omega-\alpha\) at that end.
Remove \(B_*c q^N\). In red the three constants are
\[
 D_nD_m-D_{n+m},\quad D_nD_{m+1}-D_{n+m+1},\quad D_nE_{m+1}.
\]
In blue they are
\[
 E_ND_m,\quad E_ND_{m+1},\quad E_NE_{m+1}+E_{N+m+1}.
\]
The last positive term comes from one shared reflection followed
by both active ones. Its negative sign in the displacement
agrees with the correction from the implicit denominator.
Correction at 6 gives the middle constant in each row.
The direct case has \(C'=C,C''=0\). Thus \(0<C'/C<2\) and
\(C''/C\ge0\) for odd \(m\ge3\).

For \(H=((1-uz)(1-vz))^{-1}\), put \(\partial_-=D_u-D_v\).
At \((1,-1)\) the series \(\partial_-^2 H\) equals
\(8z^2/(1-z^2)^3\). This gives \(m(m+2)\) for even \(m\).
The odd part of its ordinary \(v\)-derivative there is
\(z/(1-z^2)^2+24z^3/(1-z^2)^4\), giving the continued \(R_0\)
of (13) after multiplying by \(C/t\). The checker contracts
the next forms on the moving direction in §6, with the pure
square coefficient \(t/2\) from the chain denominator. The
obstruction at degree \(m+1\) simplifies to
\[
 \frac{N_1-R_0D_1}{a^2 C(m+1)}
 = (m-1)C'/C-(m+3)C''/C
   -2((m+1)^2-3)-\frac{2t}{a}(m+2)(m-1)<0 .
\]

For the order check, scale both last directions by an auxiliary
\(\lambda'\) on the line \(u+v=0\) before dividing by that
linear form. The adjusted mixed kernel in §2 kills the
non-Hessian terms of \(T|_{w=0}\), and \(w^2 O(\epsilon)\)
lies beyond \(s+1\). The moving vector through first order is
\((a-\epsilon t v,-a+\epsilon t u)\). At order \(s\) each
coupling to an earlier direction has last degree at least \(m\),
since it uses the degree \(m\) displacement or \(R_0\) times
a last letter. Adjustment of earlier vectors adds a last
direction with constant coefficient at order zero. The coefficient
of the earlier inverse at order \(1-s\) is independent of the
last letters. Hence the correction at \(s+1\), even with a
preceding cost exactly \(s-1\), has degree at least \(2m\) in
\(\lambda'\). Terms using an earlier mass in the second log
layer have last degree at most one before multiplication by
\(R_0\). A linear multiplier of the leading displacement Hessian
vanishes on this line after contraction. This isolates the
displayed obstruction and excludes a regular next coefficient.

In fact the degree-\(2m\) correction can be **nonzero**.
If a scalar \(k\) arrives at \(s-1\), let \(M_k\) be its full
leading displacement entry. Write \(\lambda'\) for the first
last letter on the line. In the \(ZD-M\) convention the mixed
entry between the adjusted scalar and the last vector starts at
\[
 -a_k C(m+1)(m+2)(m-1)(\lambda')^m/2 .
\]
Indeed only the height adjustment \(-a_k/a\) times the \(v\)
direction contributes. The leading pair matrix applied to
\((a,-a)\) has equal entries on this line, and summing them uses
homogeneity and \(\partial_-h_m(1,-1)=m+1\).
The scalar pivot is \(-M_k\), so the correction is the square
of this mixed entry divided by \(M_k\). This explains why
isolating the degree in the last letters matters.

## 4. The other free edges

For \(13,56,24\) at the outer leaf, §1 gives a single mass
\(q\) with \(X_0=c q^N Q+\cdots\). Its height eliminates that
mass, leaving exactly the four-dimensional pencil
\[
     Z L q D^2P - B_* c q^N D^2Q .
\]
All four roots occur here since both angular Hessians are
generically nonsingular by positivity. Fix a general nonzero
direction \(q\) and rescale \(Z\) by a constant. The vertex
table allows no angular inversion for \(13,56\) and only the
two defining characters for \(24\), precisely within the outer
proposition. This agrees with the direct pivot in the
[edge review, §5](E6_ALL_EDGES_REVIEW.md).

For the [consecutive free nodes](E6_ALL_BRIDGE.md), at \(i=1\)
a root shared with node 3 gives the exact binomial on the
two-node face. The edge zero is simple in that character,
the transverse first ratios are units and the stripped
affine determinant has only one copy there. The complementary
face through the corner therefore has this binomial as a
factor. The parabolic Weyl action transfers it to node 3,
where the free-node proof applies.

For an unshared root, node 3 arrives alone with nonzero
displacement and no angular direction. The later metric excludes
its selection. To check propagation through 4, put
\(a',b',d'\) for the minimal mass monomials of \(3,4,k\)
respectively, where \(k\) is a child of 4. Through these
multidegrees the displacement divided by \(c a'\) is
\[
      \frac{1-d'C_k}{1-b'Q-d'C_k+b'd'H_{4k}} .
\]
This follows from §1 since the minima at 3 and 4 cannot
coexist. Thus the coefficients at 4 and its children are
exactly the red formulas, with the same earlier multiplier.
On \(134\) the private angular argument above applies, and on
\(1346,12346\) the shared A1 test and the red scalar comparisons
apply. This verifies the use of the [two residual
configurations](E6_ALL_TOUCH.md) in that reduction.

## Reproduction

~~~sh
python -B tools/check_e6_all_free_review.py
sage -python tools/check_e6_all_free_raw.py | python -B tools/check_e6_all_free_review.py --raw
~~~

The script checks the diagrams and identities in the unbounded
degrees by rational series. The second command compares all
twelve outputs of the [original determinant test](tools/check_e6_all_free_raw.py)
with independently predicted leading roots and next coefficients.
It uses uncentered \(u=x_5,v=x_5x_6\), so the shared alphabet is
\((1,x_4,x_4x_2)\) or \((1,x_4)\), and just \((1)\) for direct
attachment. Replace \(t\) by the sum \(L\) of this alphabet
and \(t/2\) in the square coefficient by half its sum of squares.
Use complete functions and \(h_1 h_{b-1}-h_b\) for the uncentered
characters \(D_b,E_b\), respectively. At order \(s+1\) terms
with only \(m\) powers in the displacement have satellite factor
\(h_m\) by the minimal exponent at 5, and mixed log squares
with one last letter have factor \(u+v\) by symmetry. Both
vanish after the required contraction on the line.
The remaining scalar entry is \(R_0D_1-N_1\) with its last
degree \(m+1\), plus the degree-\(2m\) correction above.
To recover the raw coefficient multiply by
\(D_0^{12}B_*^2\det M_q\) and also by \(M_k\) when present.
Here \(D_0\) is the limiting Weyl denominator. The unit pivot
supplies \(-B_*^2\) after the vector basis change, and the
three earlier directions contribute a second minus sign.
The finite residues check the normalization. The determinant,
divisibility and pole arguments are characteristic-zero deductions.
This review makes no assertion about the number of folds per branch value.
