# Independent checks of the second E8 degree

The [review script](tools/check_e8_all_second_review.py)
replaces the three principal numerical tests of the
[3875 calculation](E8_ALL_SECOND.md).

## 1. The E7 face and the boundary count

First form the Gram row using Freudenthal multiplicities
and convolution. A pair of weights contributes its inner
product times both multiplicities to \((DX_i,DX_j)\).
Subtracting products of fundamental characters in descending
weight order expands this row exactly. The routine of
[the volume audit](tools/check_e78_full_volume.py) with
the E7 adjoint as input gives the unit ideal after adjoining
that character. This avoids the tensor Casimir calculation.

A further check uses the trace polynomial of
[Garibaldi, Guralnick and Rains, §9, Table 5](https://arxiv.org/pdf/2312.03101#page=30).
Pull the E7 adjoint back to seven A1 factors. In the trace
letters \(x_i=t_i+t_i^{-1}\) one obtains
\[
 f=\sum_{i=1}^7(x_i^2-1)+
      \sum_{I}\prod_{i\in I}x_i,\qquad
 I\in\{1234,1256,3456,1357,2457,2367,1467\}.
\]
The identity extends to complex tori. We use the polynomial
only. The following zero test is a project deduction.

At a regular E7 point the fundamental characters are local
parameters of the quotient and the Weyl quotient is étale,
so the adjoint is not critical there. This uses the simply
connected torus. A critical point therefore has a root of
value one. Move this root to the first A1 by Weyl symmetry,
giving \(x_1=\pm2\). The orthogonal roots are D6. Fixing
the first letter leaves the restriction
\[
           \chi_{\mathrm{ad},D_6}+3\ \pm 2\chi_{\mathrm{spin},D_6}.
\]
The 126 roots split into the two axial roots, 60 orthogonal
roots and two sets of 32 at axial pairing \(\pm1\).
Projecting either set gives the same D6 half-spin orbit,
by the E7 root model perpendicular to \(e_7+e_8\) with
axis \(e_7-e_8\). Both D6 characters are fundamental, so
the same parameter argument forces a D6 root of value one.
Move it to the second A1 within D6. Allow both lift signs.

For each \(x_1,x_2\in\{2,-2\}\), rational elimination in
the remaining five letters gives
\[
              (f,(x_i^2-4) f_{x_i}\ (3\le i\le7))=(1).
\]
Vanishing torus derivatives imply vanishing of these products.
This excludes singular zeros everywhere. An unstratified
seven-variable elimination was stopped for cost. Only the
five-variable tests and the two Gram proofs enter the result.

One can also count the ridges by stabilizers. The distinguished
E6 ridge has stabilizer \(W(E_6)\times W(A_1)\). Its
barycenter is on the open ray of \(\omega_7\) by averaging
over E6, fixation by \(s_8\) and positive facet height. Its
stabilizer preserves the ridge by relative interior. Thus
there are \(696729600/(51840\cdot2)=6720\) such ridges,
agreeing with the incidence division. The two normals have
last coordinates \((0,1),(1,-1)\), of determinant \(-1\).
The radial linear terms have columns proportional by units
to \((1,2),(2,1)\). No extra lattice or length multiplier
enters. We retain the [80 E6 points](EXCEPTIONAL_DEGREES.md)
and their Hessians as earlier inputs.

## 2. A7 comparison via Jacobi–Trudi

The independent script uses the reversed chain, high block
sizes first, and Jacobi–Trudi determinants modulo 65,537.
Write \(H(u)=(1-xu)^{-r}(1-u)^{-s}\) for the generating
series of complete symmetric functions at the two blocks.
Perturb a pair \(x,x\) to \(xe^v,xe^{-v}\). The first
derivative of each entry is zero and the second has series
\(2xu(1-xu)^{-2}H(u)\). For the other block the factor is
\(2u(1-u)^{-2}\). Replacing one row at a time by the
second derivatives and summing gives the second derivative
of the Schur polynomial directly.

For the stationary polynomial \(R\) remove every root of
the bad product, including \(R'\), by a gcd with its
\(\deg R\)-th power. The remaining roots are simple.
Each over the algebraic closure of the residue field lifts
to a distinct characteristic-zero root by Hensel's lemma.
The nonvanishing tests persist. These are lower bounds,
so losses in reduction are harmless. The prefix search
uses connected restriction and the end-string formula.
It again leaves the two end fundamentals and the all-one
word besides the empty support.

## 3. E7 angular lower bounds via partial alternants

Use \(J=\{1,2,3,5,6,7\}\) in E7 with components A2, A1,
A3. Enumerate the 10,080 cosets \(W_J\backslash W\)
represented by \(w\) with direction \(w^{-1}\omega_4^\vee\).
The script moves this direction and inverse images of the
simple roots together. Changing representatives changes
the determinant sign and signed Levi dimension by the
same sign.

For \(\tau+\rho\) sum the partial alternants on the central
line. Use the exponent \((w(\tau+\rho),\omega_4^\vee)\),
the sign of \(w\) and the product of the three signed Weyl
dimensions after dividing out the Levi denominator.
For two derivatives in one component replace its dimension
by its second moment as in the chain calculation. The
script omits a common nonzero scalar in each component.
First moments vanish by symmetry. This gives four sums
for the numerator and four for the denominator \(\tau=0\).

Take their quotient. The checker tests stationarity,
simplicity, nonzero value, no vanishing denominator and
the three nonzero second derivatives modulo each indicated
factor after substituting \(z=t+t^{-1}\) and clearing.
Each irreducible factor has fewer real roots than its
degree, also proving nontorsion. The orbit lower bounds
are \(30\,240,60\,480,80\,640\) in the order of the table.
This avoids enumerating weights by Demazure operators.

~~~sh
PYTHONPATH=src:tools sage -python tools/check_e8_all_second_review.py
~~~

These verifications support the exact second degree and
the lower bound for the others. No third extremum is claimed.
