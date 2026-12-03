# Nonproper values of the adjoint Springer–Cayley map on the E6 torus

Use the logarithmic gradient of the full adjoint character in the root lattice \(Q(E_6)\). The Killing form gives an invertible linear identification with the adjoint Springer–Cayley torus map. The simply connected torus with character lattice \(P(E_6)\) covers this torus with degree three.

**Theorem.** The nonproper values are exactly the **27 hyperplanes perpendicular to the pairs of opposite minuscule facet normals**. At a generic point on one of them the root-torus fiber is reduced of cardinality \(898=918-20\). On the simply connected torus it has **2694** geometric points, losing 60 of the usual 2754. Each of the twenty escaping root-torus branches is unramified over a transverse target disk, although its order along the toric facet divisor is two. Each is totally ramified of index three after the simply connected central covering. The intersections of two facets account for no additional hyperplanes. Escaping arcs with both normal coordinates tending to zero do occur; their targets satisfy two independent normal equations.

The prior program proves the following data on the projective toric variety of the root polytope. The 54 height-one facets comprise two Weyl orbits of 27 interchanged by negation. Each has 15 critical curves and ten triple intersection points in its torus. On their twofold étale facet cover the full Laurent character has three layers
\[
 \Phi=s^{-1}f(x)+g(x)+s\,k(x),\quad
 f=\tfrac12\left(\prod_{i=1}^5(1+x_i)+\prod_{i=1}^5(1-x_i)\right),\quad
 g=\sum_{i<j}(x_i+x_i^{-1})(x_j+x_j^{-1}),\quad k=f(x^{-1}),
\]
up to an irrelevant constant. The critical curves fix two coordinates of each sign \(+1,-1\) and leave one coordinate free. The cover involution sends \(x\) to \(-x\) and pairs distinct triple points. The 270 four-cross-polytope faces have unimodular two-dimensional normal cones and three Morse critical zeros each. All remaining lower faces are nondegenerate simplices. These are inputs from the root calculations behind the earlier generic degree 918 on the root torus, and 2754 on the simply connected torus. [Root-lattice and facet certificates](EXCEPTIONAL_DEGREES.md) · [Independent deformation and two-normal audit](E6_ADJOINT_DEFORMATION.md)

## Open facet curves force two equations

Consider a bounded target at the limit of an escaping arc. In a toric compactification the leading normal equation forces the initial face character to vanish, and the tangent equations force its derivatives to vanish. The origin is interior and the face height positive. The listed face strata exhaust the possible limits. Finite target coordinates can vary along the arc.

Inside the facet torus the target form in tangent directions is a constant linear combination of \(d\log x_i\). It remains independent of the normal coordinate \(s\) in this chart. Along an open critical curve let \(q\) be its free coordinate, with the other four coordinates displaced from their signs by transverse coordinates \(w\). The Hessian in those four directions is nonsingular. The four cleared tangent equations have the form \(D_w f+s(D_wg-c_w)+O(s^2)=0\). They solve \(w=O(s)\) uniformly near the limiting \(q\), since \(w=0\) is the entire critical section at \(s=0\). Here \(f=O(w^2)\), \(D_qf=O(w^2)\), and \(Dg=0\) on the critical curve from the displayed middle layer. Thus the limiting normal target \(D_s\Phi=-f/s+s\,k\) and the limiting \(q\)-component \(D_q\Phi\) both vanish. The latter uses the fixed coordinate direction in the original torus, so it is one further fixed linear equation on the tangent target. There are finitely many such curves. Their images miss a generic point of the facet-normal hyperplane.

## One branch per triple point

At a triple point two of the signed coordinates have one sign and three the other. The two products in \(f\) are units times products on disjoint transverse sets of sizes two and three. Absorb each unit into a variable in its own product. This is an invertible analytic change of the five tangent coordinates, independent of \(s\), and gives the exact function \(f=v_1v_2+u_1u_2u_3\). In particular we are computing the original logarithmic gradient, even though the tangent coordinates have changed. If the alternative toric chart multiplies the face function by a unit, it is absorbed at the same step. The target tangent covector in these coordinates has analytic coefficients, obtained from the original constant logarithmic ones by the coordinate Jacobian. Their five values at the triple range independently with the tangent target.

Fix a generic tangent target. The five equations therefore have the exact forms
\[
 v_{3-i}=s B_i,\qquad u_j u_l=s A_i\quad(\{i,j,l\}=\{1,2,3\})
\]
with analytic units \(A_i,B_i\) at the point. The constants are generic because \(dg=0\) on the critical set. On any interior arc approaching the point one has \(\operatorname{ord}(v_i)=\operatorname{ord}(s)\) and \(\operatorname{ord}(u_i)=\operatorname{ord}(s)/2\). Put \(u_1=w,\ u_2=w U_2,\ u_3=w U_3,\ s=w^2 S,\ v_i=w^2 V_i\). At \(w=0\) there is exactly one nonzero leading solution:
\[
 S=A_1/(A_2A_3),\qquad U_2=SA_3,\qquad U_3=SA_2 ,
\]
with the \(A_i\) evaluated at the limit and the \(V_i\) determined linearly. The system has invertible Jacobian in these leading unknowns: the last two \(U\)-equations are linear, and substitution in the first leaves \(S(SA_2A_3-A_1)=0\) at a simple nonzero root. The implicit function theorem gives one smooth branch parametrized by \(w\). The valuation equalities show that this chart accounts for all such arcs, including after base extension. Finally,
\[
 D_s\Phi=-f/s+s\,k=-w\,U_2U_3/S+O(w^2)=-A_1 w+O(w^2).
\]
Thus the normal target is a local parameter. The two sign choices that appear if one starts with a square root of \(s\) are the two values of \(w\) over \(s\) on this *one* branch. In the actual facet lattice the étale involution has no fixed triple. Each of the ten quotient triples contributes one branch. The computation also works with the tangent target as a parameter near the chosen generic value.

## Two-facet corners have codimension-two images

At an actual cross-face node take normal coordinates \(s,t\) and four tangent logarithmic coordinates \(u\), writing \(\Phi=F/(st)\). Its tangent equations are \(D_uF=st\,c_u\). Their Hessian at the limiting point is invertible, so they have a unique solution \(u=u(s,t,c_u)\). On either normal axis this is exactly the incident facet critical curve: it solves the four tangent equations on that axis, and uniqueness follows from the Hessian. Hence \(\widehat F=F(s,t,u(s,t,c_u))\) vanishes identically on both axes, for every \(c_u\), and is divisible by \(st\). This argument concerns actual axis germs. Cancellation of a few Taylor coefficients would not suffice.

To differentiate the eliminated expression with the target held fixed, choose logs centered at the limiting unit tangent coordinates and put
\[
  L(s,t)=\widehat F/(st)-\sum c_{u,i}\log u_i(s,t,c_u).
\]
It is regular as an analytic germ (or formal power series in the centered coordinates). The tangent equations cancel the chain-rule contributions. The original two log-normal derivatives, evaluated at the unique tangent solution in the torus, are precisely \(s\partial_s L,\ t\partial_t L\). Both approach zero on every arc where \(s,t\to0\), at any ratio of orders. Equivalently, the cleared normal Schur remainders are \(st\) times units or functions with constant terms minus their individual target parameters, as found independently in the earlier deformation proof. The two independent normal pairings must vanish. Conversely, setting \(s=w^a,t=w^b\) for any positive integers \(a,b\) and solving the tangent equations does give an escaping arc with prescribed tangent target and both limiting normal components zero. Such mixed valuations are genuine and supply no further divisorial target images.

## Counts in the two lattices

For a single generic normal hyperplane, its two opposite facets are the only facets with that hyperplane. The curve and corner restrictions exclude every other boundary point. Thus twenty branches leave the torus at this hyperplane. A generic point there has a reduced, finite interior fiber. The normal pullback is, up to units on the facet-coordinate cover, \(f(x)-s^2 k(x)\). It is squarefree over the rational function field of \(x\), since \(f,k\ne0\) and the characteristic is zero. Any common factor of its coefficients occurs only once: \(f\) is squarefree as a Laurent polynomial because a repeated factor would give at least a four-dimensional singular-zero locus, whereas its actual singular-zero locus is one-dimensional. This proves reducedness of the divisor, which descends from the étale torus cover. Its dominant components are generically finite and separable. Removing the images of intersections and of nondominating components gives reduced finite fibers within the torus.

Take the closure of the graph rather than the full unsaturated projective intersection, which contains extraneous boundary components. It is proper over the target, with only the twenty boundary branches just computed above a generic point of the hyperplane. Their smooth normalized charts each have degree one over a transverse target disk. Interior points also contribute one by reducedness on the hyperplane (equivalently, use the finite map over the generic transverse discrete valuation ring and its reduced fiber). Conservation of degree gives \(918-20=898\). Every hyperplane occurs by the triple-point construction. No other nonproper values occur: open-curve and double-facet limits already lie in the indicated union, and properness is local on the target. Alternatively apply the [valuation and normalization theorem](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md).

Finally the primitive facet cocharacter in \(Q(E_6)^*\) is conjugate up to sign to \(\omega_1^\vee\). Its class in the coweight lattice modulo the coroot lattice has order three, as \(\langle\omega_1,\omega_1^\vee\rangle=4/3\). The escaping branch has valuation vector twice this primitive normal. A weight-lattice unit whose cube is a root-lattice character therefore has nonintegral order \(8/3\), up to a sign, on this branch. The degree-three cover is totally ramified there with index three. Each of the twenty places is one place upstairs with three escaping generic sheets. The interior fibers have the ordinary three distinct lifts. A generic target on any of the 27 hyperplanes is regular semisimple: no minuscule normal is proportional to a root, as their squared lengths in the common rational lattice are \(4/3\) and \(2\). The centralizer identity for the generalized Cayley map then also places every group solution in the torus. The map is the trace projection constructed by Kostant–Michor. The degree and boundary data quoted at the start are prior project results, and the hyperplane determination and local specialization are deductions here. [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## Independent finite-field calculation

The [quotient check](tools/check_e6_nonproper_fibers.py) uses the adjoint pullbacks of the six basic invariants in the representation-ring presentation. It verifies that each selected target lies on exactly one minuscule hyperplane and on no root hyperplane, then computes the length of its quotient fiber with a Gröbner basis. The targets \((0,131,733,2071,367,1093)\) modulo 32003 and \((0,283,1301,691,2131,739)\) modulo 65521 both gave **2694**. For a regular semisimple target, passing to the Weyl quotient preserves this fiber length. These separate modular computations check the characteristic-zero specialization derived from the boundary equations.
