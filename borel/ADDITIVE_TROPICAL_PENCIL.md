# One tropical curve gives the inverse degree and all the central rotation tests

## What changes when one differentiates the character instead of its logarithm?

Work over \(\mathbb C\) with vanishing-positive orders. Let \(T\) be an \(n\)-torus, \(n\ge1\), with character and cocharacter lattices \(M,N\). Let \(\Phi\) be any Laurent polynomial with dominant logarithmic-coordinate gradient \(F\), so \(d\Phi=F\cdot d\log t\). For a general constant \(c\) put \(u=\Phi-c\). View the open set \(u\ne0\) as its closed graph \(U\) in the torus \(T\times\mathbb C^\times\). Use the order lattice \(N\oplus\mathbb Z\) there. For a general affine line \(\ell\subset M_\mathbb C\) form the two curves in this graph
\[
 C_{\rm add}=\{F\in\ell\},\qquad C_{\log}=\{F/u\in\ell\}.
\]
Both carry their generic intersection multiplicities. The first curve slices the inverse problem of interest, including the Springer–Cayley problem after a fixed linear change of coordinates. The second is a likelihood polar curve.

**Theorem.** The two curves have the same weighted tropical fan over the trivially valued field, including all its ends. Equivalently their orders at missing points of smooth completions, grouped along positive rays and **summed** with their integral magnitudes, agree. In particular the closures represent the same class on every smooth complete toric compactification of the ambient graph torus. This is the signed one-dimensional Chern–Schwartz–MacPherson class of \(U\), with sign \((-1)^{n-1}\).

* Its upward ray \((0,1)\) has weight \(\deg F\).
* Its horizontal ray \((v,0)\) for primitive \(v\in N\) has weight \(E(v)\) of the [oriented escape theorem](BOUNDARY_EULER_ROTATIONS.md). The weight is zero for an absent ray.
* Its downward rays are the ends of the additive inverse curve over infinity in the line. The sum of their weights times the absolute last coordinates of their primitive generators is also \(\deg F\). An explicit signed Euler formula for each such weight is given below.

In particular on passing to the torus cover given by \(N'\subset N\) of finite index, take the difference of the two opposite horizontal weights, multiply by \(v\), and reduce modulo \(N'\). This gives the full rotation sum on one meridian. For several representations use the resulting columns indexed by the **common target hyperplanes**. For strictly dominant E6 this computes the only possible constraint left after permutation and local rotation arguments. The distinction between the orientations can change the group. See the [example with full triple rotations](E6_TOTAL_SESSION.md).

There is now also a shorter [common line bundle proof](SCALAR_PROJECTION_THEOREM.md), valid in every polar dimension. The proof below independently computes the actual ray weights.

This is a comparison of weighted fans. It neither identifies the two covers nor determines the cycle partition above a given end. Genericity of \(c\) matters. In one variable take \(\Phi=1+t\). For \(c=1\) the logarithmic map is constant. One must also keep the graph coordinate when reading the weights. Projecting it away can mix poles with finite-target escape.

## The published step and the extra step

On the graph, \(d\log u-a\cdot d\log t\) and \(b\cdot d\log t\) become dependent precisely on \(C_{\log}\), for \(\ell=a+\mathbb C b\). The second form never vanishes in the torus. These two forms span a general pencil of ambient invariant one-forms, by elementary row operations. [Esterov, Theorem 1.1](https://arxiv.org/abs/2408.06270) gives the signed CSM assertion for this logarithmic curve. For the analogous zero-dimensional count see also [Huh, Theorem 1](https://arxiv.org/abs/1207.0553). For limiting likelihood critical points see [Sattelberger and van der Veer, §3](https://arxiv.org/abs/2101.03570). The additive curve uses \(du\) in place of \(d\log u\), which changes the equations. The comparison below is our deduction. No schön or face smoothness assumption enters. We make no claim of priority.

For curves, the description by orders is the usual geometric tropicalization, or follows by normalizing and taking orders of the character functions. To see the asserted equality of classes directly, refine any smooth complete toric fan until each of the finitely many order rays is a ray. Each missing point specializes in the open orbit of its ray, with intersection multiplicity the order magnitude by toric coordinates. The ray divisors generate degree two cohomology and the curve classes are detected by those pairings. Push to the original fan. One may work rationally. For toric and tropical background see [Fulton](https://doi.org/10.1515/9781400882526) and [Maclagan and Sturmfels](https://doi.org/10.1090/gsm/161).

## Proof by two sections

Use the smooth projective scalar resolution \(X\), boundary \(D=\bigcup_i D_i\), pole line bundle \(L\) and pole section \(\sigma\) of the [oriented escape theorem](BOUNDARY_EULER_ROTATIONS.md). Thus \(X\) dominates a complete toric compactification of \(T\), equals \(T\) off \(D\), and \(\Phi\) is a morphism to the projective line. Choose \(c\) general. Its fiber \(H\) is smooth transverse to all strata of \(D\), with no boundary component, and disjoint from the poles. Along \(D_i\) write \(v_i\ne0\) for the order vector on \(T\) and \(k_i\le0\) for the order of \(u\). Components with \(k_i<0\) are polar. Write \(w_i=(v_i,k_i)\). Put
\[
 q_i=(-1)^{n-1}\chi_c\!\left(D_i\setminus
              \left(H\cup\bigcup_{j\ne i}D_j\right)\right).
\]
Here even polar components participate. For any primitive \(w\) with nonzero first projection we claim the weight is
\[
                 \sum_{w_i=m_i w,\ m_i>0}m_i q_i .
                 \tag{1}
\]

### The logarithmic curve

Use the section on \(X\times\mathbb A^1_s\)
\[
    d\log u-(a+s b)\cdot d\log t
         \quad\text{of }\Omega_X^1(\log(D+H)).
\]
At finite parameters the residue one over \(H\) excludes zeros. Along \(D_i\) the residue cuts the unique parameter
\[
                       s=(k_i-\langle a,v_i\rangle)/\langle b,v_i\rangle .
\]
All denominators are nonzero. For general \(a,b\) two such parameters coincide only for proportional \(w_i\). Divisors meeting at a point have \(v_i\)'s in a common pointed cone, so proportionality there is positive. Homogenize on \(X\times\mathbb P^1\), twisting by \(\mathcal O(1)\) on the parameter. At infinity there may be zeros of \(b\cdot d\log t\) as a section logarithmic along \(D+H\). These lie on \(H\) and away from every \(D_i\), by the torus trivialization off \(H\) and by nonzero \(D_i\)-residues. The resulting zero scheme is proper. All residue graphs over \(D_i\) remain in the finite chart, where the parameter twist is trivial. Inside the graph we have exactly the likelihood curve with its unique line parameter. The map \(F/u\) is dominant for general \(c\). At a fixed point with invertible differential of \(F\), the differential of \((-c)F/u\) tends to that invertible differential as \(c\) tends to infinity. The line cuts a generically reduced curve by generic smoothness, avoiding the codimension at least two locus of positive-dimensional fibers.

Intersect the one-dimensional localized zero class with \(D_i\) pulled back to the parameter space. Its degree is \(q_i\). Indeed the residue quotient cuts one simple parameter graph over the whole \(D_i\). The remaining bundle there is \(\Omega_{D_i}^1(\log((D-D_i+H)|_{D_i}))\), by the logarithmic residue sequence. Its top Chern degree is the indicated signed Euler characteristic. Factoring the zero section and pushing the localized class to the projective parameter graph gives this equality even for excess zeros. This uses precisely the refined intersections detailed in the [boundary proof](BOUNDARY_EULER_ROTATIONS.md), with no line twist here.

By Chow localization this class differs from the closure of the actual interior curve by a cycle of proper boundary curves. Those over parameter infinity miss every \(D_i\) and contribute nothing. For each remaining correction curve all \(D_i\) meeting it have the same positive ray of \(w_i\), by the residue rule and the existence of a boundary divisor containing the curve. For that ray choose an ambient character pairing to one with its primitive generator. Its principal divisor has degree zero on the curve, including self-intersections. The curve misses \(H\). Thus the weighted sum of boundary intersections with coefficients \(m_i\) is unaffected by the correction. On normalizing the actual curve this sum is exactly the total order along the ray, since at each missing point the contributing vectors are positively proportional. This proves (1) for \(C_{\log}\).

### The additive curve and a change of parameter at poles

Use the total space of \(L\), with tautological line coordinate \(\tau\). Use there the section
\[
      \sigma\,d\Phi-(\sigma a+\tau b)\cdot d\log t
               \quad\text{of }\Omega_X^1(\log D)\otimes L
\]
with pullbacks understood. On \(T\) this is the additive problem with ordinary line parameter \(\tau/\sigma\). Using \(\tau\) lets us separate the pole directions. Again there are no points at parameter infinity after projectivizing the line bundle, by nonvanishing of \(b\cdot d\log t\). Equivalently the equation determines \(\tau\) over a closed subscheme of \(X\) by taking the quotient by this nowhere zero section.

On nonpolar \(D_i\) the residue cuts the parameter graph
\[
           \tau=-\sigma\langle a,v_i\rangle/\langle b,v_i\rangle .
\]
On polar \(D_i\) trivialize \(L\) by \(u\sigma\), which is nonzero near the poles. The residue now cuts the graph
\[
                        \tau/(u\sigma)=k_i/\langle b,v_i\rangle .
\]
These latter values are nonzero. Thus a zero belongs to no intersection of polar and nonpolar components. Away from the poles the nonpolar rule compares ratios \(\langle a,v_i\rangle/\langle b,v_i\rangle\). At the poles the polar rule compares ratios \(k_i/\langle b,v_i\rangle\). In either case a common zero again requires a common **oriented** graph ray.

By the same residue intersection argument, the degree on \(D_i\) is now
\[
       \int_{D_i} c_{n-1}\left(
          \Omega_{D_i}^1(\log((D-D_i)|_{D_i}))\otimes L|_{D_i}
                         \right)=q_i .
\]
Indeed the twist is trivial along every pole. On a nonpolar component it adds the signed contribution of cutting out the general fiber \(H\), by its square-zero class and log adjunction as in the [boundary proof](BOUNDARY_EULER_ROTATIONS.md). In the localization argument a possible boundary correction can now meet \(H\). Choose a **rational character on the original torus alone**, meaning a rational multiple of an integral character pairing to one with the nonzero first projection of \(w\). Its principal divisor has no \(H\) term and gives exactly the same cancellation with weights \(m_i\).

The actual additive curve here was first closed without deleting \(H\). It is independent of \(c\), as are its finitely many boundary points on \(X\). A general \(H\) misses those points and meets no component identically. This choice is compatible with general \(a,b,c\) by constructibility, or one may take independent generic parameters. Deleting \(H\) adds only upward ends. At the other missing points the order vector in the graph is therefore read directly from the \(w_i\)'s, proving (1) for \(C_{\rm add}\) as well.


### The upward ray and the degree

For either curve a missing point with \(T\)-order zero has an interior \(T\)-limit. Hence its only possible graph direction is upward. Balancing in the last coordinate follows by summing orders of \(u\) on smooth complete curves. It gives equality also for this last ray. For the additive curve the polar ends account for precisely the degree of the map to the line. Indeed \(\tau\) in the pole frame is nonzero there by the residue equation. Thus \(\tau/\sigma\) and \(u\) have identical pole orders. At all other points \(\tau/\sigma\) is finite. Over a general value of the line the number of points is \(\deg F\), so balancing gives the upward weight asserted. Finally the horizontal terms in (1) are precisely the nonpolar terms of the earlier boundary formula.

## How to use the comparison

One can compute the same information by understanding either polar curve. For instance a generic parameter field and the equations \(F\in\ell\), with the single extra graph coordinate \(u\), suffice. On normalizing that curve, recording just the poles of \(u\) and all the ends where \(u\) stays a unit gives the inverse degree and every total-rotation meridian. One may instead compute the weighted tropical curve without normalizing. The [initial graph test](BOUNDARY_EULER_ROTATIONS.md) is an alternative when just one horizontal ray is of interest.

Even a correct fan will generally not give the permutation sign of a meridian. Several ramified places can contribute the same weight as one place. This is why the branch and parity arguments in the exceptional classification are separate work.


## Independent calculation with multiple roots

Take \(T\) with letters \(t,y\), \(h>0\), and
\[
 \Phi=t^{-h}P(y),\qquad
 P(y)=y^l\prod_{j=1}^d(y-a_j)^{b_j},\quad
 d\ge1,\quad a_j\ne0\text{ distinct},\quad b_j\ge1,\quad l\in\mathbb Z .
\]
Write the general line as \(A F_1+B F_2=1\) in target coordinates, using \(F_i/u\) instead on the log side. Put \(M=-h A+B yP'/P\), a rational function of degree \(d\). Off finitely many points both curves are Kummer covers of the \(y\)-line, given respectively by
\[
 \begin{array}{c|cc}
   &t^h&u\\ \hline
 {\rm add}&P M&1/M-c\\
 {\rm log}&P(1-M)/c&cM/(1-M).
 \end{array}
\]
There is no vertical component over exceptional \(y\)'s. For example at a root of \(P\), the first target entry vanishes and the other is zero or a nonzero multiple of \(t^{-h}\). This also holds for \(F/u\) since \(u=-c\) there.

At any point downstairs the total order vector contributed over it is
\((\operatorname{ord}t^h,h\operatorname{ord}y,h\operatorname{ord}u)\),
discarded if zero. All points over it have the same direction by the two displayed formulas. This follows by summing the local ramification indices of the degree \(h\) cover, allowing a disconnected normalization. Thus the two fans are identical by the following complete list. The entries already include weights as integral vectors.

| Points of the parameter line | Summed vector at each such point |
|---|---|
| \(0\) | \((l,h,0)\) |
| \(\infty\) | \((-l-\sum b_j,-h,0)\) |
| \(a_j\) | \((b_j-1,0,0)\) |
| \(M=0\) on the additive side, \(M=1\) on the log side, \(d\) simple points | \((1,0,-h)\) |
| \(M=1/c\) on the additive side, \(M=0\) on the log side, \(d\) simple points | \((0,0,h)\) |

The upward weight \(hd\) is independently the inverse degree since the ratio of target coordinates fixes a general value of \(yP'/P\) and the radial equation then fixes \(t^h\). This test uses neither compact intersection theory nor a smoothness restriction on the zero scheme of \(P\).

