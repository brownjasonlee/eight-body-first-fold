# The sharp threshold and the connected components through the listed shapes

This note audits the geometric implications of the [section](../section.py), the [checker](../certify.py) and the [completed run](../check.log). The proof uses the interval bounds for the transverse section and derivatives. It does not require a global census of all solutions at equal or unequal masses.

## Statement and normalization

For positive planar Newtonian point masses define contrast by \(R(m)=\max_i m_i/\min_i m_i-1\). Keep the center of mass at the origin and fix the multiplier at one. A regular solution has no infinitesimal degeneracy beyond the rotation direction. Consider paths of solutions starting at the twenty specified equal-mass shapes with arbitrary labels, and bound the contrast at **every** point along a path.

The least contrast budget permitting loss of regularity is a number \(\delta_*\) with
\[
 0.006209553249300094054 < \delta_* < 0.006209553249300094055.
\]
This budget is attained. Up to a common positive mass factor and relabeling, the only critical pattern at this budget consists of three equal high masses and five equal low masses, in ratio \(1+\delta_*\). The accessible singular configuration is unique up to the same relabelings, scaling, rotation and reflection. It joins shapes 9 and 14. The section proof below establishes the bracket directly, without identifying two numbers merely because their numerical enclosures overlap.

Scaling masses by \(k>0\) and positions by \(k^{1/3}\) preserves the equations and rank. Normalize by \(k=2/(\min m_i+\max m_i)\), a continuous choice even at ties. Write
\[
 e(C)=\frac{C}{2+C},\quad K_C=[1-e(C),1+e(C)]^8,\quad
 M_C=K_C\cap\{\min m_i+\max m_i=2\}.
\]
The normalized mass space of contrast at most C is exactly \(M_C\). It is compact and star-shaped about the all-ones vector. The checker works on the entire larger cube \(B=[1-0.0031,1+0.0031]^8\), sufficient through \(C=62/9969\). Coordinates and labels are zero-based.

## Slice, torque and the scalar function

Use the unweighted vector of sixteen equations
\[
 F_i=x_i-\sum_{j\ne i}m_j\frac{x_i-x_j}{|x_i-x_j|^3}.
\]
Let J rotate each position by a quarter-turn and \(D_m\) repeat each mass twice. Pairwise cancellation gives \((Jx)^TD_m F=0\) identically. The exact dyadic reference \(c_0\) and direction \(a_0\) define
\[
 n=Jc_0,\qquad v=a_0-n\frac{n^Ta_0}{n^T n},\qquad
 x=c_0+s v+Uq,\qquad s=\frac{v^Tx}{v^Tv}.
\]
Here v is **not** rescaled to unit norm. The reflection below makes \(v^Tc_0=0\). The 14 columns of U span \(\{v,n\}^{\perp}\), by the nonzero minor check for the two omitted coordinates. The fixed slice is \(n^Tx=0\).

Solve \(U^TF=0\) transversely, then define \(g(s,m)=v^TF(x(s,m),m)\). The local bases V used by the contraction test span the same space, by projection and invertibility of \(V^TF_x V\). On the transverse graph a row \(v^T-v^THV(V^THV)^{-1}V^T\), using the fixed central H of a cell, yields the same scalar and all its derivatives along the graph. The subtracted term vanishes there identically.

The position bounds imply \(n^TJx=c_0^Tx>14\) and \((Jx)^TD_m n=c_0^TD_m x>14\). At a zero of g the only possible residual is parallel to n. The torque identity forces it to vanish. At such a solution the differentiated identity also removes the same redundant output direction without losing rank. The slice is transverse to rotations. Eliminating the transverse variables by the implicit function theorem leaves scalar Schur complement \(g_s\). Thus a simple zero is regular, and \(g_s=0\) gives a one-dimensional extra kernel in the slice. Nonzero \(g_{ss}\) and a nonzero derivative in an allowed mass direction give an ordinary fold.

## Gluing and identifying the starts

Let P interchange slots 0 and 5, 1 and 6, 3 and 7, fixing 2 and 4. Let T combine P with reflection in the horizontal axis. Then \(Tc_0=c_0\), \(Tn=-n\), \(Tv=-v\). The transverse space is invariant, and \(F(Tx,Pm)=TF(x,m)\).

The 56 closed positive cells have endpoints \(i/200,(i+1)/200\) and all use the same mass cube B. At every internal seam the independently contracted equal-mass point at the common endpoint belongs to both transverse uniqueness domains. For a cell centered at \((s_0,\mu,c)\), the checker evaluates its correction coordinates as
\[
 (V^TV)^{-1}V^T(x-c)-S_0(m-\mu,s-s_0)^T.
\]
Here the parenthesized entries denote the column of eight mass deviations followed by the soft-coordinate deviation. This formula uses \(V^Tv=0\) and the two exact slice constraints on x. The mesh fixes endpoint membership exactly. The strict inequalities on the corrections prove association with the same solution. Mere overlap of two enclosures would be insufficient.

Agreement at this contact extends across the whole seam. The coincidence set is closed by continuity and relatively open by transverse local uniqueness at a coincidence. The common mass cube is connected. The local germs then agree across the seam. At \(s=0\) the same test includes the reflected equal-mass contact in the first cell, so the contact is T-fixed there. Extend the graph by \(x(-s,Pm)=Tx(s,m)\). The identical argument joins the two halves over B. In particular,
\[
 g(-s,Pm)=-g(s,m),\quad g_s(-s,Pm)=g_s(s,m),\quad g_{ss}(-s,Pm)=-g_{ss}(s,m).
\]

At equal masses the contact at zero now satisfies \(g=0\) exactly. Rotating its vertex 0 to the positive horizontal axis gives an exact zero vertical coordinate. The other coordinates are inside the freshly checked radius \(2^{-76}\) uniqueness box for shape 14. At equal masses the centroid correction in that reference system cancels identically. For shape 9, apply the slot order \((0,7,5,6,2,1,3,4)\) to the enclosed root, then rotate by \((a x-b Jx)/\sqrt{a^2+b^2}\) with \(a=c_0^Tx\), \(b=n^Tx\). This makes \(n^Tx_{\rm aligned}=0\) exactly and selects the positive orientation of the slice. Its scalar coordinate lies strictly in cell 41 near 0.2063320155. The transverse containment test identifies this root on the graph. The negative partner is its T-image.

## Existence and uniqueness of the critical corner

For all m in B the verified inequalities are
\[
\begin{array}{rll}
 g_s&<-1/200 &0\le s\le0.06,\\
 g_{ss}&>1/40 &0.06\le s\le0.17,\\
 g_s&>1/200 &0.17\le s\le0.28,\\
 g(0.28,m)&>1/1000. &
\end{array}
\]
Thus there is a unique minimum on the positive half at \(t(m)\in(0.06,0.17)\). It depends smoothly on m. On cell 23, \(0.115\le s\le0.120\), the derivatives \(g_{m_j}\) exceed \(1/100\) for \(j\in H=\{0,1,7\}\) and are below \(-1/100\) otherwise.

For \(d\) in the displayed contrast bracket let \(m(d)\) equal \(1+e(d)\) on H and \(1-e(d)\) elsewhere. Set \(p=0.11765035518923213807\). The [critical tests](../check.log) identify transverse contacts at p for both endpoints and the whole bracket. At the lower endpoint \(g(p,m(d))<0\). At the upper endpoint the minimum is strictly positive by
\[
 g(t(m),m)\ \ge\ g(p,m)-20g_s(p,m)^2>0.
\]
This follows by minimizing the quadratic lower support of curvature \(1/40\) on the middle window. Throughout the bracket \(|g_s(p,m(d))|<10^{-6}\), hence \(|t(m(d))-p|<40\cdot10^{-6}\). This lies within the verified margin of cell 23. Differentiating the minimum in d gives
\[
 e'(d)\left(\sum_{j\in H}g_{m_j}-\sum_{j\notin H}g_{m_j}\right)>0
\]
since \(g_s=0\) there. The minimum consequently vanishes at exactly one \(\delta_*\) in this bracket. This constructs the critical point in the present coordinates using strict tests on opposite sides.

Put \(s_*=t(m(\delta_*))\), \(m^+=m(\delta_*)\), and \(m^-=Pm^+\). For every \(m\in K_{\delta_*}\), integrating the mass derivatives at the fixed \(s_*\) along the segment from \(m^+\) gives
\[
 g(t(m),m)\le g(s_*,m)\le-\tfrac1{100}\|m-m^+\|_1.
\]
Reflection bounds the negative-side maximum from below by \(\|m-m^-\|_1/100\). The two corners are distinct. Strict monotonicity on each of the three intervals cut by the extrema, together with the endpoint signs, now yields three simple zeros except at those corners. At either corner there is one simple zero and one double zero. The curvature and the radial derivative above show a fold. The ordered roots vary continuously through the corners when the double root is repeated. This follows by compactness of the coordinate interval, strict endpoint signs and local uniqueness at the remaining simple root.

## Paths, labels and symmetry at the merger

At equal masses the middle root is 14 and the outer two are the reflected and relabeled copies of 9. One copy of each geometry suffices as a starting representative. Given any labeling, apply a fixed orthogonal map and relabeling to the start and use the same relabeling on the entire mass path. Contrast is invariant. Undo these transformations and common scaling after lifting the path. All other 18 geometries have regular sections throughout B by the [3,125 ppm check](../check.log).

A regular continuation from the same start agrees with this lift modulo rotation until its first singularity. Equality of orbits is closed by compactness of rotations and open by transverse local uniqueness. This argument also handles ties among masses. An endpoint with a regular limiting lift cannot be singular. For a strict subthreshold budget all the lifts are regular. At the critical budget follow the three-high ray \(d\mapsto m(d)\) from equality to the corner. The positive outer root and middle root meet there. This proves attainment, and the two exceptional corners give a single critical pattern and position up to relabeling and reflection.

The fold has trivial mass-preserving positional stabilizer. Indeed, a symmetry at \(m^+\) preserves the whole radial mass path. Near the fold it permutes the two nearby solutions modulo rotation, since all close solutions lie in the transverse graph. Exchanging them would identify the geometries of 9 and 14 back at equality by regular continuation, contradicting their separated moments. Fixing the outer arm forces its permutation to be a symmetry of 9 at equality, where the verified permutation group has order one. An orientation-reversing map fixing each slot up to rotation would force collinearity of 9 at equality. A rotation fixing all positions at the fold is the identity. The same holds at the reflected corner. Thus the fold survives the discrete quotient.

## Connected components in the full solution space

Fix \(0\le C\le62/9969\). Work first with all collision-free solutions over \(M_C\), and then quotient by simultaneous permutations of masses and positions and planar orthogonal maps. This compact group gives a Hausdorff quotient. Let A be the union of the 18 regular graphs and the **whole** zero set on the scalar section over \(M_C\), saturated under this group. Three properties suffice.

1. A is compact. The scalar zero set is closed in the compact parameter domain \([-0.28,0.28]\times M_C\). The graph, regular sections and group actions are continuous. Pair separations are strict on the checked domains.
2. A is relatively open in the full solution space. At a regular point the ordinary implicit function theorem in a transverse slice captures all nearby solutions up to rotation. At any scalar zero, even a singular one, the strict endpoint signs put s in the interior. Nearby positions can be uniquely rotated locally into the slice. Transverse uniqueness there forces every nearby solution onto the same graph, where all zeros were included. This argument uses only relative neighborhoods of the permitted masses, so it applies at boundary corners as well.
3. Saturation makes the image both open and closed in the quotient. Therefore the **entire connected component** of any listed start lies in A. This argument does not require path connectedness of an arbitrary component. It also works before the quotient, with saturation retained. Allowing unrestricted common mass scale adds a connected positive scale factor by the normalization above.

For \(C\le\delta_*\) every point of A is connected to a listed start by following an ordered graph radially to equality. In the quotient each of the 18 regular families has connected image, as does each of the middle and positive outer graphs. The negative graph has the same image as the positive one because the entire mass space is invariant under P. Distinct starting geometries cannot share a regular endpoint. If they did, a fixed matching at that endpoint would persist by regular continuation along the radial segment to equality. At every interior point of the segment the contrast is strictly subthreshold. The only common singular endpoint is that of 9 and 14, and only at the critical budget. The finitely many disjoint compact images, after joining this pair when necessary, are relatively closed and open in A.

Consequently **20 connected components meet the listed starts for \(0\le C<\delta_*\)** in this quotient. **Exactly 19 do so at \(C=\delta_*\)**. The joined component contains a single singular class. Any other components of the full solution space remain outside this claim.
