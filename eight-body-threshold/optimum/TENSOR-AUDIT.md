# Independent audit of the transverse section and scalar derivatives

**Finding.** The signed coefficients, remainder factors and implicit derivative bounds agree with the equations below. An independent series calculation compared 483,840 projected coefficient pairs over all 56 positive-coordinate cells. All pairs overlapped with both ball radii below \(2^{-72}\). This is a technical audit within the research project. The tests share the source geometry and Arb library. They do not establish priority or external peer review.

## What was recomputed

Run from the top of the research package with the same NumPy and python-flint interpreter as the main calculation.

    python -B optimum/test_audit/series.py --all

The [series audit](test_audit/series.py) independently forms directional derivatives of the physical-center field \(F_i=x_i-\sum_{j\ne i}m_j(x_i-x_j)/\|x_i-x_j\|^3\). For a pair varying as \(a+t b\), put \(u=\|a\|^2\), \(w=a\cdot b\), \(z=\|b\|^2\). From \(pR'+\tfrac32 p'R=0\) with \(p=u+2wt+zt^2\), the coefficients of \(R=p^{-3/2}\) satisfy
\[
 R_0=u^{-3/2},\qquad R_k=-\frac{(2k+1)w R_{k-1}+(k+1)z R_{k-2}}{k u}.
\]
Use \(R_{-1}=0\), multiply by each affine position and opposite mass, and multiply the coefficients by factorials. Polarization recovers the mixed derivatives. In particular
\[
 6T(e_s,e_s,e_j)=T[e_s+e_j]^3-T[e_s-e_j]^3-2T[e_j]^3
\]
for a symmetric third derivative T. The notation \(T[a]^3\) means \(T(a,a,a)\).

The [record](test_audit/series.log) covers every constant, every first derivative, both orders of all second derivatives, and the third derivatives with two s indices. Per slab this gives \(15(1+23+23^2+23)=8640\) checks. The comparison uses the same centers, transverse basis V and affine displacement columns G. The inverse used for projection is recomputed from a different matrix. With \(H=F_x\), the first 14 rows of \([HV\; v\; n]^{-1}\) are B. Row 15 multiplied by \(v^T v\) is w. This follows by multiplication, since \(BHV=I\), \(Bv=Bn=0\), \(wHV=wn=0\) and \(wv=v^Tv\). The two tests evaluate equivalent identities by different operations. Interval overlap is a consistency check. The primary proof still uses the analytic formula and enclosure tests.

## Review of the affine prediction

The reference vectors in [section.py](section.py) are specified as dyadic rationals. Removing the component of the odd direction along n preserves reflection parity. The nonzero two-coordinate minor of \([n\;v]\) implies that the other 14 projected coordinate vectors are a basis of the plane perpendicular to both. A separate numerical change of basis in [model.py](model.py) is reprojected into this plane. Invertibility of \(V^T H V\) certifies the resulting rank. No claim about an exact floating-point eigenbasis is required.

At a center c with reference masses \(m\), freeze
\[
 L=-F_m,\quad B=(V^T H V)^{-1}V^T,\quad w=v^T-v^T H V B.
\]
For the nine parameters \(p=(\Delta m,\Delta s)\) and 14 unknown corrections y, write
\[
 z=(p,y),\qquad x=c+v\Delta s+V([BL, -BHv]p+y).
\]
The matrix G of this affine displacement matches the implementation. The transverse equations are \(BF=0\). Along their exact solution, \(wF=v^TF\) throughout the slab since B and w are held fixed during differentiation. This also explains why no moving-projection derivatives need to be added. The signed first derivative of the stacked equations at the center is \([B;w](HG-[L,0])\). The correction block in the first 14 rows is I. In the final row it is zero. All first-order numerical defects remain in the bound.

For the edge \(d=x_i-x_j\), the force enters row i with \(-m_j\) and row j with \(+m_i\). There are two mixed mass-position contributions to the second derivative. In the selected third derivative the two s variables do not directly alter the masses, so only the remaining index can supply the affine mass derivative. The code uses exactly one such term.

## Review of the enclosures

For one frozen projection row R with planar blocks \(R_i\), define \(P=\|m_j R_i-m_i R_j\|\) and \(W=\|R_i\|+\|R_j\|\). Let \(e\) bound all mass deviations and \(\rho\) bound the edge displacement. The twelve support directions modulo sign are spaced by \(\pi/12\), so the nearest direction gives a projection of magnitude at least \(\cos(\pi/24)\) times the norm. This proves the support radius after division by the cosine. The accepted radius is strictly above all support bounds. The separation \(d_0=\|d\|-\rho\) must be positive.

The [derivative lemma](normal/FOURTH.md) is valid. Its integral follows by the stated tangent substitution and its differentiated product is bounded by Cauchy–Schwarz. Taylor's integral remainder gives the following bounds per edge before multiplying by the lengths of requested position directions.

| Quantity | Retained order in displacement and mass | Error bound |
|---|---|---|
| Force | 2 | \(4P\rho^3/d_0^5+3We\rho^2/d_0^4\) |
| Position derivative | 1 | \(12P\rho^2/d_0^5+6We\rho/d_0^4\) |
| Direct mass derivative at an endpoint | 1 | \(3W\rho^2/d_0^4\) |
| Position Hessian | 1 | \(60P\rho^2/d_0^6+24We\rho/d_0^5\) |
| Position Hessian | 0 | \(24P\rho/d_0^5+6We/d_0^4\) |

The direct mass error is added to each incident mass column. Those columns already include the separate position response. For pure s or y derivatives the position response alone is sufficient.

In [estimate.py](estimate.py) the fixed point map is \(y\mapsto y-BF\). The quadratic image bound divides the ordered quadratic sum by two. Its derivative uses the full sum. Strict componentwise self-inclusion and row sums below one establish a unique solution and invertibility of the transverse linearization. With C the nonnegative majorant called `corr`, the Neumann series bounds the absolute entries of the inverse of the transverse Jacobian by \((I-C)^{-1}\). Arb encloses the latter. Taking entrywise absolute values is safe. The strict checks at acceptance cover all proposed widths independently of how the floating-point proposal was obtained.

For each transverse or scalar row let A denote its center Hessian in z and let \(u\ge|y_s|\) be the verified componentwise bound. The center correction to \(A_{ss}\) is bounded by \(2|A_{s,y}|u+u^T|A_{y,y}|u\). The change in the pure ss term uses the signed cubic and the first-order Hessian remainder from the table. The other change uses the zero-order Hessian remainder times \(2\ell_s h+h^2\) for each edge, with \(\ell_s\) its affine s-column length and \(h=\sum_j\ell_{y_j}u_j\). This is the expansion of the two cross terms and one quadratic term. Finally the transverse inverse bound acts on the first 14 absolute second directional derivatives to enclose \(y_{ss}\). The scalar row also adds \(|(wF)_y|\,|y_{ss}|\). This last term is needed even though the correction derivative vanishes at the center.

The positive gauge and weighted torque tests are consistent with the physical-center field. An exact root of the projected system has residual parallel to n. Its weighted torque vanishes identically for central pair forces. The checked inequality \(c_0^T D_m x>14\), with \(n=Jc_0\), forces the multiplier of n to vanish. The separate [section argument](topology/ARGUMENT.md) handles continuation and gluing.
