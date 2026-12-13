# Both end labels in A3. A vertex with four edges

## Statement

For every \(a,c>0\) take the \(SL_4\) irreducible of highest weight
\(\lambda=a\omega_1+c\omega_3\). Its [Springer–Cayley map](https://arxiv.org/abs/math/0109066) has effective ordered monodromy \(S_m\). There is a single irreducible interior branch surface with just one ordinary fold over its general point. The logarithmic Jacobian is reduced irreducible even on the simply connected torus. The [closed A3 formula](A3_REGULAR_DEGREES.md) gives the degree and translation totals. On the simply connected inverse the group is the inverse image of those totals under summation in \(C^m\rtimes S_m\), with \(C\) the central kernel. The groups persist over the simultaneous quotient and Lie target. These are project deductions. The case \(a=c=1\) also follows from the separate [adjoint proof](CLASSICAL_ADJOINT_INVERSE_BRANCH_THEOREM.md).

The vertex here has a nonsimplicial normal cone. We prove the result using all four incoming steps and the actual torus relation. In particular when \(a=c\) the leading critical equation splits into two factors. The next term is necessary.

## Coordinates

Use the [logarithmic formula](https://arxiv.org/abs/1701.01538) \(F=D\Phi,\ J=\det D^2\Phi\), up to the invertible trace normalization. Use determinant-one eigenvalues \(t_i\). The highest weight, in their sum-zero frame, is
\[
          (A,M,M,-C),\quad
 A=(3a+c)/4,\quad C=(a+3c)/4,\quad M=(c-a)/4,\quad
 B=(a+c)/2.
\]
Write \(H=A+C=a+c\). The negative edge monomials and relation are
\[
 u=t_2/t_1,\quad v=t_3/t_1,\quad X=t_4/t_1,\qquad
 w=X/u,\quad z=X/v,\qquad uw=vz=X .
\]
Use \(u,v,X\) on the root torus, or a local cover
\[
             u=U s,\quad v=U/s,\quad w=W/s,\quad z=W s,
             \qquad t^\lambda=U^{-A}W^{-C}.
\]
For fractional powers the last equality denotes a chosen monomial lift. On the root torus \((U,W,s)\) has the common sign ambiguity. Lifting further to the effective torus gives \([M_{\rm eff}:Q_{\rm root}]\) distinct phase choices for \(t^\lambda\).

The support deficits lie in the monoid of the four steps. For example
\[
       \Phi=h_a(t)h_c(t^{-1})-h_{a-1}(t)h_{c-1}(t^{-1})
\]
by the Pieri rule, with \(h_i\) complete symmetric. Thus \(f=\Phi/t^\lambda=1+u+v+w+z+\cdots\), the omitted terms of total order at least two in those steps. Every vertex is Weyl equivalent to this one. The steps are the four extremal rays, and nonnegative valuations of them describe the whole normal cone. The facets correspond to one high entry, one low entry, or a split into two pairs. On their fundamental coweights the heights are \(A,C,B\), all strictly less than \(H\). The corresponding angular characters, up to monomials, are a complete symmetric polynomial in three letters or two independent root strings multiplied together. The former has smooth zero set by the [coprime A2 test](FACE_NONDEGENERACY_CLASSIFICATION.md). The latter has only nodes.

## One factor reaches adjacent edges

Put \(j=J/t^{3\lambda}\). At the common scaling of the four steps the first part of \(j\) is, up to constant,
\[
 T=4(CU-AW)^2+(A+C)^2 UW(s+s^{-1})^2 .                  \tag{1}
\]
Indeed the constant log Hessian of \(\Phi\) after dividing by \(t^\lambda\) is rank one. Compress the term linear in the steps to its kernel, using directions \((C,-A,0),(0,0,1)\) in \(U,W,s\). Its diagonal entries are \((C^2 U+A^2W)(s+s^{-1}),(U+W)(s+s^{-1})\) and its off-diagonal entry is \((CU-AW)(s-s^{-1})\). This gives (1). As a polynomial in \(U/W\) it is irreducible over \(\mathbb C(s)\) if \(A\ne C\). The nonsquare part of its discriminant is
\[
                    (A+C)^2(s+s^{-1})^2-16AC ,
\]
with simple roots. Primitivity then gives Laurent irreducibility, also in the original root torus. So one global factor receives (1) and occurs once.

For \(A=C=a\), (1) is proportional to \((u+w)(v+z)\), two distinct primitive binomials on the root torus. We show one global factor receives **both**. Take \(a\ge2\) here (the adjoint case is known separately). Put \(X=-t^2,\ u=t U_0,\ v=t V_0\) near \(U_0=V_0=1,\ t=0\), and work with log directions \(u,v,X\) before substitution. Both initial factors vanish simply in the two independent displaced coordinates. But the local determinant after removing its power of \(t\) has irreducible quadratic initial form.

To verify this, through scaling order two the Pieri expression gives
\[
            \log f=u+v+w+z+(u^2+v^2+w^2+z^2)/2+X+O_3 .
\]
The log derivative Hessian of the original potential divided by \(\Phi\) is \(D^2\log f+gg^t\), with \(g=D\log f-a\,d\log X\). Eliminate the \(X\)-entry, a unit with limit \(a^2\). The remaining two by two block has entries divisible by \(t\), with quotient limiting to the diagonal \(U_0-U_0^{-1},V_0-V_0^{-1}\). At \(U_0=V_0=1\) the mixed coefficient of \(t^2\) before division by \(t\) is
\[
                       4-(1-2a)^2/a^2\ne0 .
\]
Indeed the uncorrected mixed term comes from the product of the two gradient components, and the two mixed radial entries begin with \((1-2a)t\). Thus the determinant of the divided block starts with the product of two independent displaced linear coordinates (possibly shifted by multiples of \(t\)) minus a nonzero multiple of \(t^2\). This has rank three. If two global factors received different binomials, removing their individual scaling orders would give two local nonunits, a contradiction. The same calculation permits either sign at the simultaneous zeros. With \(v=-t\) the mixed coefficient changes sign only.

For completeness, this distinguished factor controls the **whole interior of the vertex cone**. Every monomial of \(j\) uses at least two distinct steps in some expression, by Cauchy–Binet with three independent weight columns. The products \(uv,uz,vw,wz\) all occur in (1). The remaining opposite product \(uw=vz\) also occurs, with coefficient \(2(A-C)^2\) up to scale, and its order can tie the minimum without occurring when \(A=C\). Indeed its order is the midpoint of the orders of \(uv,wz\). Thus for every valuation strictly positive on the steps, the initial of \(j\) is exactly the initial of \(T\). Higher terms are strictly above the two-step minimum. If a second factor has just one monomial at common scaling, it has this same sole minimum throughout the open cone. To see this, take weights in the cone. Each factor's minimum is at most its minimum on its own common-scaling terms. The sums agree by (1) and multiplicativity of initial forms, so equality holds separately. An additional tie at an interior weight for the second factor would violate this inequality after a small perturbation.

## Open-edge test, including the resonant labels

By reversal it suffices to use the edge \(x=u\) and normal variables \(y=v,\ z=X/v\). Then \(w=yz/x\), and the weight coefficients are \((A-B,B,C)\) in this basis. Use the [edge test](A3_ADJACENT_MONODROMY.md) with
\[
   S=S_a(x),\quad L=S_{a-1}/S_a,\qquad
   f=S(1+yL+z)+O((y,z)^2).
\]
The term of order one in \(y,z\) in \(j\) is
\[
    W_0\big(C^2 y S_{a-1}+B^2 z S_a\big),\qquad
    W_0=S_a^2 D_x^2\log S_a.
\]
The adjacent strings have no common torus root. At a nonzero root of \(W_0\), put \(h=D_x\log S_a-a/2\). The same Riccati computation as in the adjacent-label note gives \(D_x\log L=-1/2-h/(a+2)\). Hence the edge obstruction scalar is \(h(1-B/(a+2))\), nonzero except for **\(c=a+4\)**. Outside that resonance the local quadratic initial is irreducible at every common edge root.

**Audit correction.** An earlier attempt used a first-order coefficient after eliminating the angular Hessian block at the edge. When differentiating \(\log L\) twice, that calculation held \(D_x\log S\) fixed even to second order. Only its first derivative vanishes. With the missing derivative restored the proposed obstruction is zero. We instead compare motion over an entire facet below.

## From local to global irreducibility

We spell out the transport because this vertex chart is not smooth. Fix an edge as above. At valuation \(\operatorname{ord}x=0,\ \operatorname{ord}y=\operatorname{ord}z=1\), each factor has a leading homogeneous polynomial in the two transverse variables up to Laurent monomials, with Laurent coefficients in \(x\). There is exactly one factor with a genuine dependence on their ratio, since after removing monomials the displayed total leading polynomial is linear and has both terms. It is the distinguished vertex factor. Indeed tilting slightly toward that vertex by giving \(x\) small positive order preserves the tie between the two terms of lowest \(x\)-degree, as \(S_a,S_{a-1}\) both start at one. Every other vertex factor has a unique monomial there by the interior argument. The same applies at the neighboring vertex, using its own edge chart. Transverse orders are the two primitive facet normals, so the two charts along the edge differ by units in \(x\) and permutation of normal variables (as also seen directly by the swap \(t_1,t_2\)). Thus the distinguished factor agrees across the edge. The common coefficient tests above apply to every other factor after dividing out monomials. In the ordinary nonresonant local quadratic test the ratio-dependent factor necessarily vanishes at the edge point, since it has transverse degree one after monomial removal.

Consequently at every nonresonant edge valuation each other factor has just one leading monomial. Otherwise the extra Laurent coefficient would have a nonzero root. Hence its unique minimizing exponent at the two neighboring vertices must be the same, by small tilts toward each. In the absence of resonance, connectivity forces each extra factor to be a unit.

## The resonant obstruction across a whole facet

By reversing the labels assume \(c=a+4\). Only the edges swapping the top letter with a middle letter can still change the minimizing exponent of an extra factor. Indeed all bottom swaps are nonresonant. For each fixed top letter \(i\), all three choices of bottom letter are connected by bottom swaps. Hence the extra factor has a single extremal exponent \(m_i\) there. Every vertex of its Newton polytope occurs in this list, since an open cone exposing that vertex meets the interior of some chamber. For distinct \(i,k\) choose the same bottom letter. The vertices are adjacent in the weight hull, so \(m_i-m_k\) is proportional to \(e_i-e_k\) by continuity of the support function across the wall. All these proportionalities agree by addition around triangles. Therefore, up to translation, the polytope is a single point or a positive multiple of the defining simplex. In the latter case the factor can be written up to a unit as a homogeneous polynomial in the four letters, with all four pure powers present. Indeed its exponent differences are integral root vectors, so the common scale is an integer.

Take such a nonunit extra factor. It has on the split facet with top pair \(1,2\) the form \(P(1,x,y,yz)\) after trivialization, in the edge coordinates above. On \(y=0\) this is a nonconstant polynomial in \(x\) with nonzero constant. Any root \(\xi\) is simple and belongs to \(W_0\), by the common coefficient test. Its implicit displacement in \(\log x\) to first order in \(y\) must be polynomial in \(z\), indeed of degree at most one. We obtain a contradiction even with the weaker requirement that it be Laurent.

Using the Pieri formula across this facet, write \(S=S_a(x),\ L=S_{a-1}(x)/S,\ N=1+1/x\). For general \(z\),
\[
 f=S S_c(z)(1+y f_1+O(y^2)),\qquad
 f_1=(1+z)L+z(N-L)\frac{S_{c-1}(z)}{S_c(z)} .
\]
At \(x=\xi,y=0\), use log directions in the order \(x,y,z\). After dividing the Hessian by \(\Phi\), its matrix is
\[
 \operatorname{diag}(0,0,D_z^2\log S_c)+g g^t,\qquad
 g=(P_0-(A-B),-B,D_z\log S_c-C),\quad P_0=D_x\log S .
\]
The rank is two for general \(z\). Its kernel vector is \((1,q_0,0)\), where
\(q_0=(P_0+1)/(a+2)=-D_x\log L\)
at this resonant root. Differentiate the simple determinant equation in the displaced \(x\) and small \(y\). Only contraction with that fixed kernel enters, so the differentiated rank-one term is zero. The \(x\) derivative contributes \(P_0''=D_x^2P_0\ne0\) since the edge critical point is simple. The coefficient of \(y\) in the logarithmic root displacement must therefore equal
\[
                 - (D_x+q_0)^2 f_1\,/\,P_0''
\]
evaluated at \(\xi\), holding \(q_0\) constant. Here the \(q_0\) in the operator comes from \(D_y y=y\), even though the coefficient comparison uses ordinary powers of \(y\).

This expression has poles at every root of \(S_c(z)\). Indeed \(S_{c-1}\) is nonzero there, and direct simplification gives
\[
       (D_x+q_0)^2(N-L)
       =\frac{a(a-2h+2)(a+2h+2)^2}{4(a+2)^2(a+2h)}\ne0 .
\]
For verification, write \(Y=x^a/S,\ L=1-Y,\ N-L=1/x+Y\). At the edge critical point \(D_xY=(a-P_0)Y,\ D_x^2Y=(a-P_0)^2Y\). Use \(Y=(1+(1-1/x)P_0)/(a+1)\), \(h=P_0-a/2\), and the string identity \(t=(x+1)/(x-1)=a(a+2)/(4h)-h\). The excluded values \(h=-a/2,\ \pm(a+2)/2\) would force \(t=\pm1\). This proves the pole assertion, contradicting the extra factor. It completes reduced irreducibility in all cases.

It persists under all connected torus isogenies. Take \(\operatorname{ord}x=0,\operatorname{ord}y=k,\operatorname{ord}z=1\) for \(k=2,3\). The initial in this chart is the \(z\) term, since terms of higher transverse degree have higher order. Its coefficient has a simple nonzero zero at any root of \(S_a\), including \(a=1\). Hence there are smooth punctured arcs with winding vectors \((0,k,k+1)\) in \(u,v,X\) by implicit lifting. Interchanging \(u,v\) supplies the swapped vectors. These generate the full lattice. Use the [winding argument](RHO_MULTIPLE_MONODROMY.md) on the smooth locus.

## Producing and separating an actual fold

Write \(v_\epsilon\) for a log direction with \(\lambda(v_\epsilon)=\epsilon\), specializing to general \(v_0\in\lambda^\perp\). We study critical points of \(v_\epsilon\cdot F\), so the Hessian kills \(v_\epsilon\). At our chosen vertex scale the four steps to order one in \(\epsilon\). The critical equations below are the leading equations after extracting the common nonzero monomial from the potential and dividing by \(\epsilon\). The variables denoting order-one steps in the limiting equations are their **leading coefficients**. Ordinary implicit lifting applies whenever the limiting Jacobian of these equations is invertible. A Puiseux root can be used for the vertex monomial. At the resulting critical inverse the target has leading direction \(\lambda\), pole order \(H\), and pairing with the kernel has order \(1-H\). Varying the normal gives a dense fold family as in the [regular proof](A3_REGULAR_MONODROMY.md).

### Unequal end labels

In \(U,W,s\) log coordinates take \(v_0=(C,-A,k)\) with \(k\) general. Put
\[
 L_1=(C+k)s+(C-k)/s,\qquad
 L_2=(k-A)s+(-A-k)/s .
\]
The scaled logarithmic directional derivative after monomial removal starts with \(f_*=1+U L_1+W L_2\). Its three critical equations are equivalent to
\[
 f_*=\frac1{1-H},\quad U L_1=A f_*,\quad W L_2=C f_*,
 \qquad A D_s\log L_1+C D_s\log L_2=0 .
\]
The last is quadratic in \(s^2\) after denominators. Near \(k=C\) its roots tend to \(-1,0\), both simple in the cleared equation. At the small root \(s^2\) has order one in \(k-C\), with \(L_1\) of order \(1/2\) and \(L_2\) of order \(-1/2\), by substitution (here \(A\ne C\)). They are distinct legitimate roots for generic \(k\). The common sign choices are coordinate redundancy. On the root tending to \(-1\) the monomial \(U^{-A}W^{-C}\) stays finite nonzero. On the other its order in \(k-C\) is \((A-C)/2\ne0\). Thus even allowing all effective phases, their leading targets do not coincide generally.

Choose the **small** root. The compressed Hessian leading block used in (1) has rank at least one there. The two diagonal entries cannot both vanish, since \(s^2\ne-1\) and \(A\ne C\). Hence the full Hessian has rank two at general nearby solutions. This choice matters. On the other root \(s^2=-1\) the whole compressed leading block can vanish. The third derivative along the chosen kernel, divided by the vertex monomial and \(\epsilon\), has nonzero limit generically. To see this, let \(b_i\) be the four directional coefficients \(C+k,C-k,-A-k,-A+k\), in step order \(u,v,w,z\). The equations say \(b_1u+b_2v=A f_*,\, b_3w+b_4z=C f_*\), and \(b_1u-b_2v=b_3w-b_4z=T f_*\). At the small root \(T\to C\) as \(k\to C\), since the \(1/s\) term dominates \(L_2\). The scaled third derivative is therefore generically nonzero, since its leading expression is
\[
  b_1^3u+b_2^3v+b_3^3w+b_4^3z
     =(A+C)f_*(AC+k^2+2kT)\ \longrightarrow\
           (A+C)f_*(AC+3C^2)\ne0 ,
\]
by cubing the four first-step directional coefficients. Thus these are ordinary folds. The nonzero kernel pairing makes the branch nonconical.

### Equal end labels

Now \(a=c,\ t^\lambda=X^{-a}\). Take log directions in \(u,v,X\) equal to \((b,d,-\epsilon/a)\) with general \(b,d\). Scale \(u,v\) to order one and \(X\) to order two. The leading directional term is \(f_*=1+b(u-w)+d(v-z)\). The critical equations give
\[
        w=-u,\quad z=-v,\quad X=-u^2=-v^2,\qquad
        b u+d v=a/(1-2a).
\]
There are two simple solutions indexed by \(v=\pm u\), by direct elimination with \(b\pm d\ne0\). The leading target scales \(X^{-a}\) are distinct even up to negation for general \(b,d\). The third derivative test is \(2(b^3u+d^3v)\ne0\). For \(a\ge2\) the mixed entry computation at the simultaneous zeros used above guarantees rank two, since it stays nonzero to second order even under the next displacement terms. The resulting nonconical folds have the claimed orders, using \(f_*=1/(1-2a)\). For \(a=1\) use the separate adjoint theorem.

## Every competitor

At a general point of this branch any competing critical point has the same kernel by generic separability and symmetry. There is no divisorial escape here by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Follow such a competitor along the degeneration just constructed. The maximum weight height on its negative valuation vector must be at least \(H\). If strictly larger, the leading face value and gradient vanish. Only the finitely many nodes are possible. Their scaled Hessian limits have rank two and cannot kill general \(v_0\). Hence equality holds.

* A facet limit is impossible. On each facet the first positive transverse order of a root-lattice monomial is at least \(H/h>1\), where \(h=A,C\) or \(B\) is its height in fundamental coweight units. Apply the exposing log derivative to \(v_\epsilon\cdot F\) and subtract its face height times \(v_\epsilon\cdot F\). The former is zero by criticality while the latter has order \(1-H\). But the difference, supported off the facet, has strictly greater order.
* On an edge where the leading character vanishes, its simple zero gives a nonzero target along the edge root. The scaled Hessian there has rank at least two from the radial and edge derivatives, since the mixed entry is nonzero and the radial diagonal zero. The finitely many possible kernel lines are excluded. Else the leading direction is that of an affine point of the edge **line**, with coordinate \(P_0=D_x\log S_a\) measured in edge steps (or use \(c\) at the other edge). To give a direction conjugate to \(\lambda\) this point must be an endpoint. Indeed its two untouched coordinates are \(M,-C\). For \(M<0\) these are distinct negative coordinates, so proportionality to two entries of \((A,M,M,-C)\) forces these same entries in this order and scalar one. For \(M>0\) the only negative entry is \(-C\). Positive proportionality again forces equality, and negative proportionality would require \(C^2=MA\) or \(C^2=M^2\), impossible since \(C>A,M\). For \(M=0\) the same check allows also negation, still giving an endpoint. Apply reversal to the other edge type. Thus \(P_0=0\) or \(a\). At either, \(D_x P_0\ne0\) by the string Riccati identity (the point \(x=1\) is not an endpoint value). The radial and angular block of the leading Hessian is nonsingular since its determinant is a nonzero multiple of \(S_a^2 D_xP_0\). This again leaves only finitely many possible kernel lines.
* Thus we are at a vertex in the desired direction, or its opposite. The opposite is available only when \(a=c\), in which case inversion negates the target. All four steps have **exactly** order one. Indeed if the minimum were below one, the leading critical equations after removing the vertex monomial would force the steps of minimum order to be dependent. More explicitly for \(g=(v_\epsilon\cdot F)/t^\lambda\) one has order one and \(Dg=-\lambda g\). At lower order only the linear terms in the smallest steps contribute, with nonzero coefficients since none is parallel to \(\lambda\). Every proper subset of the four steps is independent. If all four attain the minimum, the height fixes it at one. If all orders are at least one, the same conclusion follows from the expression of \(\lambda\) using all four steps positively.

The leading systems therefore exhaust all competitors. Their scales separate the solutions. In the equal case the opposite vertex cannot contribute the negative scale, and in either case only one effective lift can give the actual leading vector. Simplicity in the implicit equations gives uniqueness of the full germ. Hence the general branch has just one ordinary fold. Irreducibility of the determinant and [conical inertia](CONICAL_INERTIA_THEOREM.md) prove the stated groups, with the [A3 valuation and return calculation](A3_REGULAR_DEGREES.md). In particular the possible escape normals are fundamental coweight directions, so no reflection wall carries escape and no new lift total arises on Weyl return.
