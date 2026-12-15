# Polar critical values on singular facets determine degree and all escape totals

## Theorem

Let \(\Phi\) be a Laurent polynomial on a complex torus, with full-dimensional weight polytope \(\Delta\) containing zero in its interior. Suppose the logarithmic gradient \(F=D\Phi\) is dominant. Use the actual character lattice throughout. Assume the singular torus zeros of proper face polynomials are all isolated and all belong to open facets. There is no Morse or factorization hypothesis. Then **all irreducible Springer–Cayley maps in rank three satisfy the hypotheses**. Indeed positivity gives dominance, every edge is a reduced extremal root string, and a repeated component on a two-dimensional face would give a repeated edge factor by Newton multiplication, as in the [deck proof](UNIVERSAL_TORUS_DECK_THEOREM.md). A reduced curve has isolated singularities.

Choose a primitive inward radial parameter \(s\) at each facet, of outward normal \(\nu\) and height \(h\), so that
\[
                      \Phi=s^{-h} S(s,z).
\]
Here \(z\) denotes angular logarithms centered at one singular point on its open orbit. At this point solve only the **unperturbed** tangential critical equations \(S_z=0\) over the formal \(s\)-disk. Count roots tending to the point with multiplicities, giving the local Milnor number \(\mu\) roots over a Puiseux field. Record the orders \(c_j\) of their critical values \(S\), using infinity for zero. Define
\[
      d_P=\sum_{j=1}^\mu\min(c_j,h),\qquad
      e_P=\#\{j:c_j\ge h\}.
\]
Both numbers are integers and can be computed without Puiseux series. In the finite free local critical algebra take the characteristic polynomial of multiplication by \(S\) at argument \(s^h X\). The least \(s\)-order of a coefficient is \(d_P\). Strip that power and reduce at \(s=0\). The degree in \(X\) is \(e_P\). This follows by multiplying the factors over Puiseux series. In particular only finite precision up to \(h\mu\) is required.

Then
\[
             \boxed{\deg F=\operatorname{Vol}(\Delta)-\sum_P d_P}
\]
with normalized volume. The affine nonproper locus is the union of the hyperplanes \(\nu^\perp\) from points with \(e_P>0\). Thus \(F\) is finite exactly when all \(e_P=0\). Moreover the **total character valuation** from the orientation of this facet over its wall is
\[
                 -\nu\sum_{P\text{ on facet}} e_P .
\]
Here a valuation on a normalized inverse branch is taken in its own uniformizer, multiplied by its residue degree. This need not count individual escaping sheets or give the cycle lengths. For the latter, the proof gives a second local prescription with a general tangential parameter.

These are project deductions. Standard inputs include the toric polytope compactification and intersection degree, complete intersections and flatness over regular local bases, formal implicit functions, Puiseux theory and the norm valuation formula. For the Morse case and background see the [face note](FACE_NONDEGENERACY_CLASSIFICATION.md). The local number \(d_P\) includes the whole singular scheme. Replacing a multiple polar by its reduced set need not work.

## Why one may omit the target parameters in the two numbers

Write \(b\) for the angular target. First keep it indeterminate. The equations
\[
          S_z=s^h b
\]
give a finite flat local family over \(s\), of degree \(\mu\), including multiplicities. Indeed the critical locus of the face function at this isolated singular zero is isolated even without the value equation. Any positive-dimensional local critical component would have constant value zero in characteristic zero. Choose monomials mapping to a basis of the special Milnor algebra. They generate successively modulo all powers of \(s\), also with polynomial parameters \(b\), by reduction modulo \(s\) and iteration. There are no relations. Locally at any finite \(b_0\) the derivatives, followed by \(s\) and the parameter differences, are a system of parameters in a regular local ring, hence regular. The finite module on the completed base is free by regularity of the base parameters, with the indicated basis. Equivalently for the polynomial-parameter assertion work modulo each \(s^N\) first. The reductions give polynomial coefficients at each step, and independence follows also after passing to the generic parameter field by the same regular-sequence argument.

On these roots use
\[
           W=S-s^h b\cdot z,\qquad R=sS_s-hS .
\]
The total derivative in a component of \(b\) gives
\[
                    \partial_{b_i} W=-s^h z_i.
\]
Indeed all angular derivatives of \(W\) vanish on the root. This works on a repeated root too, evaluating over an algebraic closure and using multiplicities in the norm. Derivations of the characteristic-zero coefficient field extend uniquely to its algebraic closure and act coefficientwise on Puiseux series. Since \(z_i\to0\), every coefficient of \(W\) through order \(h\) is a complex constant. It follows that the first nonzero \(s\)-coefficient of
\[
               \det(s^h X-W)
\]
in the finite free algebra is a **nonzero constant-coefficient polynomial in \(X\)** independent of \(b\). To see this directly, the roots of order below \(h\) contribute their negative leading coefficients and the others contribute \(X-[s^h]W\). By polynomial dependence at each finite order the same leading polynomial holds after every finite specialization of \(b\), in particular \(b=0\). Its order and degree are exactly \(d_P,e_P\). It also specializes unchanged along any bounded Puiseux arc of \(b\).

For constant \(b\), evaluating on each root gives \(R=(s\,d/ds-h)W\). Thus for a root of order \(c<h\) in \(W\), \(R\) has that same order. For a root of order at least \(h\), \(R\) has order **strictly greater** than \(h\). Along a bounded varying \(b(s)\) the correction \(s^{h+1}b'(s)\cdot z\) still has order greater than \(h\). This proves the same dichotomy along arcs.

## Degree

Take general constant angular and radial targets \(b,y\). Locally the actual equations for the projective system \([1:F]\) are
\[
                  S_z-s^h b=0,\qquad R-s^h y=0.
\]
Their intersection length at the base point is the \(s\)-order of the determinant of multiplication by \(R-s^h y\) on the free angular algebra, by the elementary divisor theorem over a discrete valuation ring. By the dichotomy and the constant leading polynomial this is \(d_P\). In particular this is an integer. On the normal toric compactification all boundary intersections are precisely the singular face zeros, since a supporting normal recovers the face value up to nonzero height. Each lies in a smooth codimension-one orbit chart. The other intersections are actual general torus inverses. Subtract the boundary lengths from the top self-intersection of the polytope divisor to obtain the formula.

## Escape and valuations

By properness any escaping arc with bounded target meets one of these points. Reparametrize by a fractional power of \(s\), so \(b(s)\) is bounded. The radial target \(R/s^h\) can remain bounded only on a high root and must then tend to zero. The degree of the leading polynomial proves \(e_P>0\) in this case.

Conversely fix generic \(b\). On the \(e_P\) high roots the radial target tends to zero. The angular algebra for generic \(b\) is generically reduced. One justification entirely algebraic is to use angular **torus** parameters in the derivative equations, clearing units. On \(s\ne0\) the incidence in \(b\) is a graph and is generically smooth over \(b\), by generic smoothness in characteristic zero. Every punctured formal branch belongs to this smooth locus for general \(b\), as the generic fibers are smooth throughout. The same conclusion follows from the finite local projection of the gradient deformation. No branch can give identically zero radial target for generic \(b\), since a one-dimensional inverse over a general point of a target divisor would force a full-dimensional component over a proper locus. Thus each supplies actual escaping inverses. Closedness gives the full hyperplane.

Over an algebraically closed generic wall field take the normalized local angular branches over \(s\). On a high branch with parameter \(u\) put \(a=\operatorname{ord}_u s\) and \(c=\operatorname{ord}_u(R/s^h)>0\). It gives one transverse inertia cycle of length \(c\), with valuation vector \(-a\nu\) because every angular character is a unit. Every escaping cycle in this orientation arises this way. Summing \(a\) counts precisely the high roots over \(s\). This proves the orientation formula with geometric residue degrees included. It also explains why one must not replace the valuation sum by a count of sheets.

## Consequences for Springer–Cayley lifts

Use the effective torus. If inversion pairing is absent, sum **both** oriented vectors at each wall, setting a missing contribution equal to zero. Take their classes modulo the cocharacter lattice of the lifting torus. These generate the entire ordered translation total by the [rotation theorem](GENERAL_ROTATION_FORMULA.md). If pairing by central twisted inversion is present in rank at least two, use **one** orientation and reduce in \(C/2C\) for the central translation kernel \(C\). The mate involution exchanges orientations and has no divisorial interior inertia. Following a pair cycle once on the chosen representative gives exactly its character valuation as a translation, as in the [paired proof](RHO_TRANSFER.md). This computes the abelian translation and inversion totals for every rank-three highest weight (inversion total zero in the paired convention). With the separate matching-fold hypothesis these totals determine the full ordered group. The local theorem by itself does not establish that hypothesis or the change on Weyl return.

All formulas are local on the actual orbit torus. Passing to a covering lattice changes the heights, angular multiplicities or both. A factor from an isogeny must be counted only once.

## Interior ramification by local lengths

There is a companion formula requiring only the same facet charts. Take a general affine line with angular target \(a y+b\) in each chart, using radial target \(y\) as parameter. Let \(J=\det DF\) in logarithmic coordinates, and at \(P\) put
\[
 t_P=\operatorname{length}\,
 \mathbb C[[s,z]]/
 (s^{rh}J,\ S_z-aR-b s^h).
\]
The vector supplies \(r-1\) equations and the coefficients are general. Then the total interior ramification on that line is
\[
                         r\operatorname{Vol}(\Delta)-\sum_P t_P .
\]
Indeed homogenize \(J\) as a section of the \(r\)-th power of the polytope bundle, and intersect with \(r-1\) general projective equations defining the line under \([1:F]\). All intersections in the torus are ordinary divisorial ramification with multiplicity, by choosing the line transverse and avoiding smaller images. At infinity away from base points only open facets could hit its general direction by dimension. Where the angular direction map on a facet is nondominant it misses that direction. Where dominant, its differential has full rank at all points over a general direction. The leading scaled determinant is then nonzero, since the radial column is a nonzero scalar times the direction vector and the other columns give that differential modulo the direction. This proves proper intersection and leaves exactly the indicated local lengths to subtract. In particular, for a single irreducible divisorial branch with \(q\) simple folds over a general point, divide this answer by \(q\) for the reduced ordered branch degree.

This intersection argument was suggested by an independent internal audit. It needs no simplification of the local polar series. The lengths can usually be taken in algebraic angular coordinates using weighted ordinary derivatives before formally changing to logarithms.
