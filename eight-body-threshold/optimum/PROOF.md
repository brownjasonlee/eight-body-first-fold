# A sharp radius for the 20 listed starting configurations

This is the review index and the precise specification of the calculation. The [illustrated mathematical argument](paper/output/pdf/threshold.pdf) presents the results together. The three geometric arguments in this directory are meant to be read alongside the computer checks.

## The question answered

Consider collision-free, planar, Newtonian point masses with all masses positive. A central configuration is a shape that can rotate rigidly at constant angular speed. Fixing the gravitational constant and multiplier at one leaves 16 force equations. We count solutions modulo rotation, reflection, simultaneous relabeling and the standard normalization of origin and scale. A singularity means extra degeneracy of the equations after removing rotation. This says nothing about orbital stability.

Start at any labeling of a root in [the 20 starting boxes](../fold/hints.json). The entries are rounded to integers in units of \(10^{-7}\) and are used only as proposals. Define the contrast budget of a continuous path by its **largest** mass ratio minus one along the entire path. The smallest budget permitting a first singularity satisfies

\[
0.006209553249300094054 < \delta_* < 0.006209553249300094055 .
\]

It is attained only with three equal heavy masses and five equal light masses in ratio \(1+\delta_*\), up to relabeling and scale. The two ancestors are 9 and 14. The 20 components through the starts become 19 at this threshold in the specified quotient. The global census at equal masses is unnecessary. This proof does not address components disjoint from every listed start.

## Proof map

1. [Geometric reduction and connected components](topology/ARGUMENT.md) shows why the finite inequalities suffice, including the exact corner root and its uniqueness. This argument uses \(C\) as the contrast budget and \(K_C\) as its associated cube. The manuscript and the other notes index the cube by its **half-width** \(e=C/(2+C)\).
2. [Derivative bounds](normal/FOURTH.md) and [transverse Taylor calculation](TENSOR-AUDIT.md) justify the contraction, implicit derivatives, and scalar bounds in [section.py](section.py), [model.py](model.py) and [estimate.py](estimate.py).
3. [The main checker](certify.py) executes every cell, join, symmetry, root and strict sign test, then covers the other 18 families by [independent-mass subdivisions](../nearby/grid.py). See the [separate review and alternate contraction checks](normal/OTHERS.md).
4. [Geometry beyond the first fold](test_audit/GEOMETRY.md) proves disjoint radial graphs for the two critical sheets of this labeled section through half-width 0.0031. The parameter space here includes common mass scaling. The sheets are not a count of inequivalent shapes.
5. [Target probability](topology/VOLUME.md) and [volume.py](volume.py) derive the volume bounds and eighth-power onset for straight interpolation to independent uniform targets, considering all labelings. The volume test uses the result for the other 18 starts from step 3.

## Details tying the interval arguments to the files

In the fixed section, \(U\) is made from the columns of the orthogonal projector onto \(\{n,v\}^{\perp}\) after deleting two columns with checked nonzero minor. The vector \(v\) need not have length one. A center solve computes \(U^TF=0\) for a point or small interval of parameters. A numerical estimate q proposes a ball. For radius r, let J range over its full derivative in q, A be the proposed inverse and f the residual at the center. The row tests
\[
    |Af|+r|I-AJ|\mathbf 1 < r\mathbf 1
\]
give a strict self-map, contraction, and invertibility. The same reasoning justifies the initial boxes in [portable.py](../fold/portable.py) and [branches.py](../nearby/branches.py), there in a slice with one vertical coordinate deleted. At equal masses the arithmetic and physical centers coincide. The positive horizontal anchor and zero torque supply the omitted force. The initial boxes are tested at \(2^{-76}\) and \(2^{-135}\) and have mutually separated moments of inertia.

For one transverse cell define \(R=(B;w)\) as on page 7 of the manuscript and write \(z=(p,y)\), with widths \(b\). The program uses the exact affine map \(x=c+Gz\), formed with an interval-enclosed linear response at the center. The part of the fixed-point image \(y-BF\) coming from the center and linear term has bound \(|BF_0|+|[0,I]-D(BF)_0|b\). The remainder is the signed projected Hessian evaluated as an absolute quadratic majorant plus the first row in the error table on page 8. The derivative uses the second and third rows. All choices of basis, correction radii, solver seeds and subdividing axes are proposals only. The image bound is strict in each coordinate and the row sums for the 56 primary cells are all below \(1/8\).

A dot product from the last row w gives the same scalar as \(v^TF\) on the graph. With \(D=BF\), \(Y=-D_y^{-1}D_p\), the total derivative is \((wF)_p+(wF)_yY\). Along the s direction let \(u=(e_s,Y_s)\), where \(Y_s\) denotes column s. Then
\[
  y_{ss}=-D_y^{-1}D''[u,u],\quad
  g_{ss}=(wF)''[u,u]+(wF)_y y_{ss}.
\]
The mixed correction terms and residual bounds are detailed in the tensor audit. The absolute inverse bound follows by summing the Neumann series of the nonnegative matrix majorant. Only the final strict comparisons decide whether the proof passes.

The mesh endpoints are the exact rationals \(i/200\). At a common endpoint the soft-coordinate difference from either center is exactly \(1/400\) in absolute value. The containment check thus needs strict comparisons only for the correction coordinates at the join. All off-mesh uses also check strict soft-coordinate membership. Common-face equality follows by the open and closed argument.

## Evidence and limitations

- [Main check](check.log) and [higher precision](high.log) cover all twenty starts. [Volume bounds](volume.log) also recheck the section.
- A [directional power-series calculation](test_audit/series.py) compared [every projected coefficient](test_audit/series.log). A [radial and tangential calculation](normal/audit_others.py) independently checked [all other accepted leaves](normal/others.log). The [five-cell audit](test_audit/window.py) checks the [constants for the two sheets](test_audit/window.log).
- An exploratory evaluation at the symmetry plane required replacing the real-ball power of a zero-containing interval by ordinary multiplication for squaring. The final checker requires finite cubic coefficients. A proposed curvature margin of 0.15 failed in cell 21. The proof uses 0.14, with the consequences retested. The pivot derivative check was strengthened to put the minimizer strictly between 0.117 and 0.118.
- These are internal audits. They share the underlying witnesses and Arb arithmetic. Repetition at a different working precision cannot rule out a shared mathematical or implementation error. No external review, novelty verdict, site submission or formalization is implied.
