# Independent checks for singular highest weights in rank three

These are internal mathematical checks of the proofs linked below. We distinguish arguments that apply for **all** labels from exact tests of the algebra. The character-level calculations use the same logarithmic gradient normalization up to common scalar. The rank-three [polar counts](BC3_REGULAR_DEGREES.md) and [SL4 counts](A3_REGULAR_DEGREES.md) were developed separately from the fold and determinant arguments.

Run in this directory with assertions enabled.

~~~sh
sage -python tools/audit_a3_singular_vertices.py
sage -python tools/audit_bc3_singular_vertices.py
sage -python tools/audit_rank_three_singular.py
~~~

The [SL4 script](tools/audit_a3_singular_vertices.py) also works with Python and SymPy. The [first signed script](tools/audit_bc3_singular_vertices.py) reconstructs determinants from weight multiplicities. The [second signed script](tools/audit_rank_three_singular.py) includes two alternate proof certificates and the interpolation check below. All three passed.

## SL4, adjacent and opposite end labels

I find no remaining gap in the [adjacent](A3_ADJACENT_MONODROMY.md) or corrected [two-end](A3_TWO_END_MONODROMY.md) arguments. The basis for adjacent labels is a root basis even though a vertex has nontrivial stabilizer. Its monomial lifts are therefore counted once in those coordinates. The single-edge determinant test needs the implicit variable based on the **actual** normalized character at the string zero. Its derivative depends on the next terms of the numerator. Five full Jacobi–Trudi calculations check the initial cubic around minus one, including both possible order-three perturbations. In the odd-order graph test away from minus one, replacing the phase by its standard primitive conjugate is valid because the vanishing test has rational coefficients.

There was one substantive correction to the two-end proof. At the resonance \(c=a+4\), a tempting purely local first-order obstruction on the edge **vanishes identically**. In the earlier notation, let \(S=S_a,\ P=D_x\log S,\ h=P-a/2,\ L=S_{a-1}/S,\ v=D_x\log L\), and write primes for \(D_x\). At a nonzero root of \(P'\), put
\[
      B=a+2,\quad C=a+3,\quad K=L-(1-L)/x-L^2/2,\quad N=1+1/x .
\]
Then the proposed coefficient
\[
   -BL(v')^2/P''+B(2K'-4Kv)/L+(C-C^2/B)(N'-vN)
\]
is zero. One way to avoid the differentiation trap is to use \(Y=x^a/S=1-L\). At this point \(Y'=(a-P)Y,\ Y''=(a-P)^2Y\), since \(P'=0\). In contrast one cannot differentiate an equality valid only at the root. The script retains the zero as a negative control.

The replacement proof uses a different obstruction, the **whole split facet**. Any extra factor must have simplex hull since its minimizing monomials can change only along top swaps. In particular its simple root displacement is polynomial in the second edge variable there. But the full log Hessian, contracted against the fixed limiting kernel, requires a displacement with a genuine pole. I independently obtain
\[
 (D_x+b)^2(N-L)
      =\frac{a(a-2h+2)(a+2h+2)^2}{4(a+2)^2(a+2h)},\qquad
                   b=(P+1)/(a+2)
\]
with \(b\) frozen. This follows from the two derivatives of \(Y\) above and
\((x+1)/(x-1)=a(a+2)/(4h)-h\). The fraction is nonzero, and the pole comes from multiplying by \(S_{c-1}/S_c\) with nonvanishing transverse coefficient. Thus the corrected contradiction is valid. The same nonzero coefficient serves in the [signed two-end proof](BC3_TWO_END_MONODROMY.md), with a different angular ratio.

The equal-label two-end argument also works at \(a=c=1\) without needing a separate irreducibility assertion about an upstairs adjoint determinant. In the notation there the second jet is now
\[
    \log f=u+v+w+z+X-\big((u+v)^2+(w+z)^2\big)/2+O_3
\]
by the Pieri product with the constant subtracted. Consequently at \(u=v=t,\ X=-t^2\) the mixed coefficient after eliminating the radial pivot is
\(4-(1-2)^2-2=1\), again nonzero. It negates for \(v=-t\). The same rank-three quadratic therefore joins the two initial binomials and supplies the needed rank test along the fold. The script computes this Schur correction directly from the original shifted derivative matrix, for both the exceptional and higher jets.

The competing edge argument admits a short uniform test. If a nonzero leading string gives a prescribed rational target direction, positive exposing height fixes a unique rational value of its moment \(P\). That value cannot be stationary. Otherwise the displayed Riccati relation forces rational \(x\), whereas \(S^2 D_x P/x\) is monic integral with constant one. Neither \(1\) nor \(-1\) is a root. This leaves only finitely many limiting kernel lines because the radial and edge minor is invertible. At a simple string zero the mixed derivative already gives that rank. The argument also works in the signed cases where there are four edge steps.

## Signed adjacent weights

The [initial adjacent proof](BC3_ADJACENT_FIRST.md) and [last adjacent proof](BC3_ADJACENT_LAST.md) pass these checks.

* In the first family the midpoint in B is required even though its angular second derivative along \(D_y-D_z\) is zero. On the singular chart, tilting preserves total transverse width, so a split ratio polynomial cannot transfer only one root to a different factor. After exclusion of changes over the exchanged edges the aggregate hull gives regularity at the first edge. More explicitly, dividing the aggregate by its maximizing monomial gives constant vertex term and support in the integral vertex cone. Its complementary Laurent factor is regular there too. Pairing with any supporting valuation, the aggregate has minimum zero and minima add. The integral monoid in this cone is generated by the outer steps and the midpoint. The complementary distinguished factor vanishes on the edge since the aggregate has nonzero restriction there.
* The [local first-edge proof](BC3_FIRST_EDGE.md) includes a correction detected by full Hessian tests. For B, \(P=a+1\) even and \(Q=b+1=2\), the cubic has a possible extra linear graph. The mixed transverse coefficient lacks the pure square contribution from denominator units. Testing just the cubic would leave the problem open. The crosspolytope support forces both outer angular terms, excluding that graph. Fourteen independent first-edge calculations from the full weight sets passed with the corrected coefficient.
* In the last family the use of the log-derivative weight of a **single radial layer** at a divided angular triple resolves an actual change from regular labels. The desired target can now be fixed by the angular reflection. But after division the linear perturbation gives a radial term of full exponent \(L-1>0\). Its displacement order \(u\) must be greater than one by the target pole. With angular displacement order at least \(u\), all other layers start after order \(u+1\), so subtracting \((L-1)\) times the directional potential from its radial derivative contradicts the prescribed order of that potential. In the fully divisible cubic case the angular projection is general because all three target entries are nonzero.
* For the cube obstruction, normalizing the aggregate by an integral **vector** monomial is legitimate also in C. It checks a Laurent identity on a cover. The centered support has integral exponents since its width is even. Weyl invariance up to constants becomes actual invariance by evaluation at the identity. Width four forces both local edge roots into the same aggregate, so axis root orders can be tested from its entire face. At an inactive root the exact vanishing on the face preserves the log-angular ideal, since Euler derivatives preserve a coordinate ideal. The moving partner then has order at least two, contradicting width four. For width two and higher contact one needs the mixed angular term. Its contraction by the moving perpendicular vector in the C case has a squared difference of coefficients, hence does not generate the missing degree-three term.

### A second exact check of the delayed C face obstruction

In the notation of the last-adjacent proof take even \(r\ge2\), angular invariants \(V,Z\), and the full rank-two character \(f_0\) there. On \(V=1/z,\ Z=d z\) the possible exceptional factor requires vanishing of the log Hessian for **both** opposite values of \(d\). I checked the two decisive coefficients by a different procedure. Build complete Chebyshev polynomials by the recurrence, divide exactly by \(V-Z\), and take ordinary derivatives in both variables **before** specialization. The torus second derivative in \(V\) is \((V^2-4)\partial_V^2+V\partial_V\), similarly for \(Z\). The square of the mixed coefficient obtains the product \((V^2-4)(Z^2-4)\). Multiplying the determinant by \((2(-1)^{r/2-1}z^{r+1}f_0)^4\) gives exactly the coefficients in the note. In particular the degree-four obstruction requires \(r d^2=18\), and then the part even in \(d\) in degree six is strictly nonzero.

The check is exact for **all** even \(r\) by polynomial interpolation. Here are details of the bound. Regard \(Z\) first as independent of \(z\), both of degree one. Through degree five each coefficient of
\(2(-1)^{r/2-1}z^{r+1}f_0(1/z,Z)\) has polynomial degree in \(r\) at most its total degree. Indeed the top-down Chebyshev coefficients are signed \(\binom{n-j}{j}\) at drops \(2j\), and at zero the coefficient of \(Z^i\) of the correct parity is a sign times \(\binom{(n+i)/2}{i}\). The overall sign removes the alternating dependence on \(r/2\). Division uses the geometric series in \(z Z\). In the reversed numerator term the leading extra factor is \(z^3\), so the assertion includes \(r=2\) with no extension of the top-down formula beyond the polynomial.

Only degree five of this normalized input is needed through output degree six. There are four factors, each starting in degree one before differentiation, and at most two derivatives in \(Z\). The radial Euler derivative also multiplies by a quantity at most linear in \(r\) due to the removed power. Thus output degree \(j\le6\) has \(r\)-degree at most \(j+4\) and \(d\)-degree at most \(j\). In the even coefficient substitution \(d^2=18/r\), multiplying by \(r^3\) therefore gives degree at most thirteen in \(r\). The script checks fifteen distinct even inputs from 2 through 30, enough for the polynomial identities.

## Signed last node

I find no gap in the [last-node proof](BC3_LAST_NODE.md). In odd B, after cutting out the two persistent local factors, their crossing moves at order two in the Spin radial parameter at every single pin. This uses the nonvanishing adjacent angular character, and the vector parameter is a unit times the square of that Spin parameter. The mixed chain-rule term in the remaining radial equation is therefore of order two for general angular output. At the fixed crossing it vanishes identically, leaving the term of order \(k\). This explains why the degree loss \(k\) at **every** node differs from the returning cycle length. Multiplying a pole order in the local uniformizer by that length again in the norm would be erroneous. The local norm contribution in the target parameter is already that uniformizer order. The stated branch-degree computation uses the latter prescription.

Here are independent alternatives to two exact C certificates.

**Double column.** Reconstruct the shifted Hessian determinant \(j\) from weight multiplicities of \(2\omega_3\). Its total degree is 32 and the gcd of all coefficients in \(x\) is constant. At \(y=35,z=1228\bmod1009\) its reduction is irreducible of the full \(x\)-degree 12. Hence it is irreducible over \(\mathbb Q\), by content and preservation of degree. Since there is a unique simple complex factor through the origin by the smooth quartic initial, that factor is Galois invariant up to scalar, proving absolute irreducibility too.

**Projective vertex separation.** Instead of complex conjugation take \(b=(1,2,-3)\). For \(P=D_bQ,\ G_i=D_iP\) the script checks all principal minors, length four in the chart \(X_1=1\) equating the three \(G_i\), and invertibility there of the coordinates, common value, Jacobian, cubic and a complementary Hessian entry. The principal minors exclude solutions outside that chart. The multiplication polynomial of \((X_1X_2X_3)^2/G_1^3\) is
\[
 T^4+\frac{147420509}{7250750000}T^3+
 \frac{1617841}{10876125000}T^2+
 \frac{8399}{39154050000}T+\frac1{8157093750}.
\]
Its squarefree reduction has degree pattern \(1,3\) at 11 and \(4\) at 19. Thus the Galois group contains a three-cycle and a four-cycle, hence is \(S_4\). No ratio of distinct roots is a root of unity. Otherwise the commutator \(A_4\) would fix that ratio, since its action on roots of unity factors through an abelian group. A double transposition interchanging the pair then forces ratio \(-1\). This is impossible by transitivity on ordered pairs and four distinct nonzero roots. This supplies separation for every \(k\), including up to negation. Each fixed-power exclusion is algebraically open.

The [independent polar script](tools/audit_rank_three_singular.py) also compares 128 degrees across the middle and last rays with the separate all-label angular order tables.

## Signed middle node

I checked the [middle-ray argument](BC3_MIDDLE_NODE.md), including the extension from local jets to all competing limits. The independent script reconstructs all weights at \(k=2,3,4,5\) in each type. It checks the edge layers by direct coefficient extraction, and in C recomputes the weighted initial determinant even at \(k=2\) by evaluating the entire shifted Hessian near \(z=i(1+t)\) with the weights specified in that proof.

The two directions of the C initial over the \(z\)-field could in principle belong to separate factors. However each such factor of positive \(x,y\)-order vanishes at the weighted test point, after removing monomial shifts. The irreducible weighted initial therefore joins them. For the subsequent transport between charts, the nonzero \(XY\) coefficient at \(w=0\) matters. It prohibits losing a hidden common monomial in the restriction of another factor to \(X=Y=0\). In the edge test with \(h=2\), irreducibility is needed in the \(w\)-chart itself. Primitivity there follows since the constant term in the linear edge displacement does not vanish identically modulo the prime graph \(4Y+h^2 L(X_0)w^h\). These checks justify using actual vector-torus factors.

At a triangular competitor with leading gradient normal to the radial vector, the missing coordinate gives a multiple root of the complete homogeneous polynomial as a univariate polynomial. The multiple-root locus on the other ratio line is finite since at zero the specialized string is squarefree of the same degree. At each such limit the radial input belongs to the prescribed normal plane but is sent to a nonzero vector by the Hessian. Thus the general normal cannot lie in the limiting kernel. In the other triangular case the two distinct nonzero triple roots of a monomial plus quadratic are excluded by its first and second derivatives. The derivative argument at a repeated point is legitimate because differentiating the string identity three times gives a nonzero right side on the torus. These details rule out spurious angular competitors in both types.

Finally, the odd C corrections for \(k\ge3\) come from a nonzero constant at first transverse order. This prevents bounded escape but loses one point per node against a general perturbation. On a general ray the exceptional sheets have \(u\) of order \(L^{-1/(k-1)}\) with \(k-1\) distinct leading choices. The derivative in that rescaled radial variable has nonzero leading value, and each angular rescaling contributes one additional inverse power of \(u\) to the log Jacobian. After taking all \(k-1\) sheets this adds **two**, independent of \(k\), to norm growth per node. This agrees with the branch-degree formula and distinguishes finiteness from attaining the whole Newton volume.

I found no remaining gap in the listed arguments. These checks do not constitute independent external review. The comparison between **different** weights uses additional estimates in the [simultaneous proof](RANK_THREE_JOINT_MONODROMY.md).
