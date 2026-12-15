# Independent check of the second-window square, graph and pencil deductions

These checks address the stated hypotheses in
[SECOND_SQUARE](A_STRICT_SECOND_SQUARE.md),
[SECOND_GRAPH](A_STRICT_SECOND_GRAPH.md) and
[SECOND_PENCIL](A_STRICT_SECOND_PENCIL.md).
They do not assume that every moving branch has the required
cycle or affine-slope form.

* In the square argument, when two adjacent active slots
  have a third active slot adjacent to neither, evaluating
  the third partial derivative of order one on that pair
  kills all allowed terms. The derivative of the subtracted
  \(cL^d\) is nonzero there. Thus the restricted \(F\)
  is nonzero and proportional to the required power of
  \(L\). This justifies the multiplicity-four step, including
  when the putative factor is complex. In the five-cycle
  \(h,1,2,3,4\), the derivative in slot 2 at
  \((X_3,X_4)=(1,-1)\) sees only \(X_2X_3^4\).
  Indeed the pair \(2,4\) has gap at least two in both
  directions, and the triple \(2,3,4\) has gap three
  at 2. The remaining minimal-support argument then uses
  the absence of axis roots, which follows from the
  adjacent pair restriction.
* For degree four, the neighbor identities give
  \(DE+2a^2=DE+2b^2=Ec_0/D+2ab=3c_0\).
  If \(D^2=c_0\) they force equal entries at 1 and 3
  in both intervening columns. Thus the surviving full
  tensor entry would equal a forbidden one. If all slots
  are active, swapping opposite pairs gives
  \(D=\pm E\) in the remaining case. In real coordinates
  with \(c_0>0\), \(D=-E\) would force \(D^2=-7c_0\).
  The alternative gives \(D^2=5c_0\) and
  \(2a^2=-2c_0\). The positivity is needed only before
  any letter rescaling and follows from the original
  harmonic metric. If slot 4 is omitted, \(Q_{44}=0\)
  gives \(Q_{14}=Q_{34}=Q_{24}=0\) by the given
  neighbor equations. If \(Q_{44}\ne0\), first
  \(Q_{24}=0\), then \(Q_{12}=Q_{32}=0\).
  Both kill the full tensor entry.
* For the graph dimension bound, one can read the coefficient
  of the squarefree monomial after deleting slot \(i\) in a
  directional derivative, restricting the direction to the
  chosen cycle. The covector so obtained has the nonzero
  full-support coefficient in position \(i\), and only
  the successor can have an additional entry by the
  unique gap on that support. These cyclic rows have
  rank at least \(d-1\) even without knowing the numerical
  successor coefficients. Thus essential dimension holds
  under the stated support assumptions.
* In the graph equality argument \(J^tU=SC,\ UJ^t=SC'\)
  imply \(C J^t=J^t C'\). Generic full row rank off
  the hypersurface gives \(C\ne0\) and rank at most
  \(m\). On the hypersurface the target tangent has
  dimension \(m-1\), so \(\ker J^t\) is exactly the normal
  line, and \(C'\) preserves each such line. Density gives
  \(C'=c I\). Even if \(c=0\) the fixed eigenspace of
  \(C\) is proper, yielding the direction lost by
  the top form. At orders before the target, the derivative
  used in the Gauss reduction really does have full degree
  \(d-1\) in residue, since some pure \(Z\) term of
  degree \(d\) remains. This prevents degree loss for
  its normalized divisor.
* In the pencil argument the fixed-translate kernel
  calculation uses \(n_y=-n_0^t d/c\), with \(c\ne0\).
  Consequently the coefficient of the highest power of
  the scalar in the determinant is \(\det d'\ne0\).
  In the variant allowing a transverse component of the
  slope, the extra component of \(B\) must indeed be
  constant in the full-rank case to get the asserted
  determinant directly. This is a stated hypothesis.
  A common polynomial factor of all affine slope entries
  would force a constant direction, excluded by normal
  variation in the fixed translate. Thus the stepwise
  division in the lift occurs in the polynomial ring.

I found no obstruction to these three auxiliary deductions
under their respective hypotheses. The motion into any
particular case requires its own rank, conormal and order
estimates.
