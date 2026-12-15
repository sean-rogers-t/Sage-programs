# Forced affine escape on every facet in a shifted stretch

## Statement for all simple types

Use rank \(r\ge3\). Suppose every shifted Dynkin label \(l_i+1\) is divisible by a common \(m\ge2\), with arbitrary positive quotients. This ensures strict dominance. Write
\(\lambda=m(\nu+\rho)-\rho\) with \(\nu\) dominant. Let \(M=Q+\mathbb Z\lambda\) and \(n=[M:Q]\). Use the effective torus and the original Springer–Cayley map, in logarithmic gradient coordinates. Every facet gives a **genuine affine nonproper hyperplane**. For **each orientation** there is an explicit lower bound on its weighted escaping orders and an explicit subcollection of the actual inertia cycles at a general wall value. No hypothesis on residual face smoothness is needed.

The pure case \(\nu=0\) has a [full arrangement count](RHO_ESCAPE_AND_DEGREE.md). Here the residual character can destroy that global arrangement model. The point is to find enough places where the *entire* residual factor is a unit. This gives uniform information on the original maps, even when net rotation is zero.

## Counting a guaranteed collection

Take a standard facet obtained by deleting node \(i\), of primitive outward normal \(v=c_i\omega_i^\vee\) on \(M\). Put \(h=\langle\lambda,v\rangle\). The angular lattice on that facet contains the retained simple-root lattice with index \(n/c_i\), by comparing the radial images of the two lattices. By the Weyl formula the normalized scalar is a product of the shifted Weyl denominator quotient and the residual character at the \(m\)-th powers. Choose an angular point by assigning an arbitrary **nonidentity \(m\)-th root of unity** to every retained simple root and taking any lift to the full angular lattice.

Let \(b\) count the retained positive roots whose value is different from one at this assignment. It is at least \(r-1\). Let \(\mu\) denote the number of projective normal inverse points for the product \(P\) of the corresponding \(b\) linear forms, the logarithmic linear equations of the active angular hypertori. Explicitly \(\mu\) is the number of solutions of \(d\log P(z)=\beta\) for a general covector \(\beta\), or the absolute constant coefficient of the characteristic polynomial of this essential real central arrangement by the arrangement calculation. In particular \(\mu\ge1\). For just positivity, intersect with the slice \(\beta(z)=b\). For \(\beta\) interior to the dual of one full-dimensional pointed chamber the slice of that chamber is bounded. The strictly concave \(\log|P|\) has a nondegenerate interior maximum on it, giving a simple solution. The essential condition gives pointedness and negative definiteness of the log Hessian inside real chambers.

With \(g=\gcd(h,b-1)\), the chosen lift contributes
\[
                   \mu g\text{ cycles of length } h/g
\]
near the generic point of the affine wall \(v^\perp\). The order vector of the torus on each normalized cycle is \(-((b-1)/g)v\). Its contribution to \(E(-v)\) is consequently \(\mu(b-1)\). To read this on the actual torus one can start with \(M=P_{\rm wt}\), the full weight lattice, and use the corresponding \(n,c_i,h\) throughout. Alternatively lift a cycle by the indicated order vector modulo the simply connected lattice. This determines the product translation around that cycle. The lists from all the chosen angular points are disjoint. They need not exhaust the wall.

In particular for the effective problem,
\[
 \begin{split}
             E(-v)&\ \ge\ (n/c_i)(m-1)^{r-1}(r-2),\\
    B_{\rm aff} &\ \ge\
          n(m-1)^{r-1}(r-2)
           \sum_i |W\omega_i^\vee|\,\langle\lambda,\omega_i^\vee\rangle .
 \end{split}                                                       \tag{1}
\]
Use [the degree deficit](DEGREE_DEFICIT.md) to compare the second line with \(V-d\). It already forces loss of order \(m^r\) for any fixed seed. Other affine sectors and infinity can only add to this bound. The statement concerns escaping sheets on the torus. Their escape persists in the group map since the torus is closed. Simultaneous Weyl quotient is finite on both sides, so it cannot restore properness either.

## Local calculation

In a primitive radial chart \(x\to0\) and logarithmic angular displacements \(u\) at the specified lift, the entire scalar takes the exact form
\[
                        \chi=x^{-h} U(x,u)P(u)
\]
with \(U\) analytic and a unit. Indeed the denominator quotient contributes factors \(1+z+\cdots+z^{m-1}\) for negative root letters \(z\). The retained ones give the displayed simple linear zeros times units. Outside letters tend to zero. After removing the highest monomial the residual character at the powered point has leading face value the dimension of its retained Levi module, since differences in that face are retained roots. This is nonzero independently of the lift, proving the claimed unit property.

Fix the angular gradient equal to a general \(\beta\). Put \(x=w^{(b-1)/g}\), \(u=w^{h/g}z\). The limiting equation is \(U(0,0)dP(z)=\beta\). Each projective solution gives \(b-1\) simple affine scalings. Indeed \(d\log P\) has degree minus one under dilation, so each projective solution with \(P\ne0\) corresponds to one solution of the logarithmic equation. The latter solutions are simple generically by separability, and recovering the scales for \(dP\) is étale. A point on \(P=0\) could give only zero or a single normal direction, excluded by generality. The implicit function theorem gives the actual sheets. On each, the radial gradient has a nonzero leading term proportional to
\(h U(0,0)P(z)w^{h/g}\). Thus it tends to zero.

Changing \(w\) over \(x\) identifies the \(b-1\) scalings in free orbits of size \((b-1)/g\) since the two exponents are coprime. Each orbit gives one normalized disk with parameter \(w\), as also seen from the coprime leading orders of \(x\) and a nonzero angular displacement. Its radial map has the claimed ramification order \(h/g\). Distinct lifts are distinguished by their angular limits. Only existence and the counts of these disks are asserted, so one needs no exclusion of other scales. Summing and using Weyl symmetry proves (1). In a dual or self-dual comparison, orders on opposite orientations can subtract from one another in the total, even though both sets of cycles really exist.

These are local deductions from the ordinary Weyl formula and the arrangement calculation. They do not give a finiteness criterion when the shifted gcd is one.


## A sharper count requiring only the component sizes

One can use **all** \(m\)-torsion assignments to the retained simple roots that are nontrivial on every connected diagram component. In an irreducible component the active roots span. Indeed reflections in inactive roots permute the active roots since those reflections preserve the assignment. Reflections in active roots preserve their span automatically. The nonzero span is therefore Weyl stable and full. The preceding proof applies verbatim. Write \(r_C,p_C\) for the rank and positive root count of component \(C\), and \(N=\prod_C(m^{r_C}-1)\). Every root is primitive in its root lattice, so for one positive root in \(C\), exactly \((m-1)m^{r_C-1}\) assignments there make it active. Retaining just \(\mu\ge1\) and summing \(b-1\) proves
\[
              E(-v)\ \ge\ (n/c_i)N
                    \left(\sum_C
               \frac{p_C(m-1)m^{r_C-1}}{m^{r_C}-1}-1\right).
\]
For the rank-three Weyl-vector example in the [deficit proof](DEGREE_DEFICIT.md) this counts the three end intersections in root coordinates and the one middle intersection. All local counts there have \(\mu=1\). This refinement and the truncated multiplicity rule in that proof came from a separate internal review.

