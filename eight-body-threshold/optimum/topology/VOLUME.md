# Probability of a first fold under independent uniform mass changes

Let the eight **raw** target masses be independent uniforms on \([1-e,1+e]\). Move from equality along \(m(r)=\mathbf1+r(m-\mathbf1)\), \(0\le r\le1\). Let \(p(e)\) be the probability that **at least one** of the twenty listed starts, under **some** labeling, reaches a singularity on this path. A target is counted once regardless of the number of successful labelings. A uniform law on a lower-dimensional normalized slice would require its own volume measure.

Use the [section argument](ARGUMENT.md) and [fold geometry](../test_audit/GEOMETRY.md). Write \(E=0.0031\), \(e_*=\delta_* /(2+\delta_*)\), \(h=e-e_*\). Then \(p(e)=0\) for \(0\le e\le e_*\), since the threshold corners have probability zero. Below assume \(0<h\le E-e_*\).

## From paths to target sets

For the positive side take \(H=\{0,1,7\}\), \(\sigma_j=1\) on H and \(-1\) elsewhere, \(c_e=\mathbf1+e\sigma\), and \(f(m)=\min_{0\le s\le0.28}g(s,m)\). At equality f is strictly negative. Every zero on a straight path has coordinate signs \(\operatorname{sign}(m_j(r)-1)=\sigma_j\), because the deficit sum at that zero is below \(30h<e\). The path derivative at any such zero is strictly positive by the verified mass derivative signs. Thus a positive-side encounter is equivalent to \(f(m)\ge0\) at the target. A reflected encounter is the same test on permuted masses. The other eighteen starts remain regular. Taking all permutations therefore gives precisely the stated event, without a separate factor of two for reflection.

## Bounds by simplexes

Set \(d_j=\sigma_j(c_{e,j}-m_j)\) and \(D=\sum_jd_j\). All deficits are nonnegative. Write \(a_j(s,m)=\sigma_j g_{m_j}(s,m)\), and let \(s_*\) be the minimizer at \(c_{e_*}\). For each fold point \(m_0\), consider the segment from \(c_{e_*}\) to \(m_0\). Two **different** sets of derivative bounds suffice along that segment, with \(y\) denoting a point of it.

- At the fixed coordinate \(s_*\), require \(a_j(s_*,y)\ge\ell_j>0\) and \(\sum_j a_j(s_*,y)\le U\).
- At the fixed coordinate \(t=t(m_0)\), require \(a_j(t,y)\le u_j\) and \(\sum_j a_j(t,y)\ge L>0\).

The second test holds the fold coordinate fixed even as y varies. The first can use a much narrower coordinate window. Then
\[
 \left\{d\ge0:\sum_j u_j d_j\le Lh\right\}
 \subseteq \{f(m)\ge0\}
 \subseteq \left\{d\ge0:\sum_j\ell_j d_j\le Uh\right\}.
\]

To prove this, fix a ray of deficits from the corner. At its unique fold \(m_0\), put \(t=t(m_0)\). Integrate along the mass segment, on which coordinate increments are \(\sigma_j(h-d_j)\). At t the difference is nonpositive, since \(g(t,m_0)=0\) and \(g(t,c_{e_*})\ge0\). At \(s_*\) the reversed roles give a nonnegative difference. Thus
\[
 Lh-\sum_j u_j d_j\le g(t,m_0)-g(t,c_{e_*})\le0,
 \qquad
 0\le g(s_*,m_0)-g(s_*,c_{e_*})\le Uh-\sum_j\ell_j d_j.
\]
These give the lower and upper radial bounds at the fold. The cap fills exactly the ray up to that fold. The argument needs no derivative localization at a target outside the cap. With the five-cell bounds \(\ell_j\ge.01\) and \(U\le8(.13)\), the outer simplex has \(D\le104h<e\). Thus it sits entirely inside the target cube and every coordinate has its required sign relative to one. Distinct high-index sets consequently have disjoint neighborhoods.

## Union over assignments

For a vector b of positive coefficients, sort the entries **separately** within the three high and five low indices in nonincreasing order. Denote these lists by \(b^{(k)}_1\ge\cdots\ge b^{(k)}_k\), \(k=3,5\), and put
\[
 T(b)=\prod_{k\in\{3,5\}}\prod_{i=1}^k\left(\sum_{j=i}^k b^{(k)}_j\right).
\]
Fix the high-index set. Among all assignments within each group, the minimum weighted deficit pairs the largest coefficient with the smallest deficit, by the two-term interchange inequality. Hence in a chamber of ordered deficits \(0\le d^{(k)}_1\le\cdots\le d^{(k)}_k\) the union of the weighted simplexes is precisely the one tested in this opposite order. This statement concerns the bounding simplexes and does not assume the same ordering maximizes the nonlinear f.

Replace each ordered deficit by its increment over the preceding one, starting at zero. This triangular change of variables has unit Jacobian. Its eight coefficients are exactly the tail sums in T. With weighted budget \(Bh\), the chamber volume is \((Bh)^8/(8!\,T(b))\). There are \(\binom83 3!5!=8!\) chambers with disjoint interiors. The target cube has volume \((2e)^8\). Therefore
\[
 \boxed{\displaystyle
 \frac{(Lh/(2e))^8}{T(u)}\le p(e)\le\frac{(Uh/(2e))^8}{T(\ell)}.}
\]

## Verified finite bounds for the raw cube with half-width 0.0031

The [probability checker](../volume.py) computes the two bounds above using its own two refined sections. Its [run record](../volume.log) includes the derivative bounds and the enclosed values of the probability bounds. The full [twenty-start check](../check.log) is also needed to exclude the other eighteen families. The finite result is
\[
 \boxed{6.0\times 10^{-20}<p(0.0031)<7.6\times10^{-20}.}
\]
The lower and upper simplex estimates are approximately \(6.09601\times10^{-20}\) and \(7.57427\times10^{-20}\), respectively. The checker evaluates the probability by interval arithmetic. Rounding for display takes place separately.

Both sections center on the soft coordinate \(p_0=0.11765035518923213807\) and the masses \(m_0^{\rm ref}=c_{e(\bar\delta)}\), where \(\bar\delta\) is the midpoint of the verified contrast bracket and \(e(d)=d/(2+d)\). Since \(e'(d)\le1/2\), each center mass differs from the threshold corner by less than \(10^{-19}\). At any positive-side fold in the target cube,
\[
 |m_{0,j}-m_{0,j}^{\rm ref}|\le |h-d_j|+10^{-19}
 \le\max(h,D)+10^{-19}<147\times10^{-6}.
\]
The last bound uses \(D<30h\) and the verified interval for \(h=E-e_*\). Thus every required segment is in the new mass box of half-width 147 parts per million. Only its intersection with the original cube is needed. Each new soft interval is inside original cell 23. The original section and each new one meet at a common certified transverse contact at \((p_0,m_0^{\rm ref})\). Their domains intersect in convex sets, so transverse local uniqueness and continuity identify the sections throughout these intersections.

The first soft interval has half-width \(5\times10^{-8}\). An additional contact over the entire critical bracket proves \(|g_s(p_0,c_{e_*})|<10^{-9}\). The original curvature lower bound \(1/40\) puts \(|s_*-p_0|<4\times10^{-8}\). For the second interval the checker proves \(|g_s(p_0,y)|<0.00032\) using the first section at its center coordinate and \(g_{ss}>0.24\) throughout the wider interval of half-width \(0.0015\). Since \(0.24(0.0015)>0.00032\), the unique positive stationary coordinate for every relevant mass lies inside the wider interval. In particular this covers \(t(m_0)\).

The narrow section supplies the lower individual bounds \(\ell_j\) and the upper sum U. The wider section supplies the upper individual bounds \(u_j\) and the lower sum L. The checker proves \(30\ell_j>U\) for every j, so the outer simplex already has \(D<30h<e\). Floating-point sorting only proposes an order. Strict interval comparisons certify that order separately for each group and bound.

## Leading term

Put \(a^*_j=\sigma_j g_{m_j}(s_*,c_{e_*})\), \(A_*=\sum_j a^*_j\). The fold deficit bound \(D<30h\) puts every fold and its comparison segment within \(O(h)\) of \(c_{e_*}\). The minimizing coordinate is analytic locally since \(g_{ss}>0\), so the two coordinates used for comparison differ by \(O(h)\) uniformly over all rays. Thus one may take \(\ell_j,u_j=a^*_j+O(h)\) and \(L,U=A_*+O(h)\) for this asymptotic argument. Sorting is Lipschitz in the maximum norm and the limiting coefficients are strictly positive. Squeezing gives
\[
 p(e_*+h)=\frac{1}{T(a^*)}\left(\frac{A_*}{2e_*}\right)^8 h^8+O(h^9)
 \quad(h\downarrow0).
\]
This coefficient is invariant under a common positive rescaling of the reduced equation.
