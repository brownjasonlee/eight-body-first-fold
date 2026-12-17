# The two folds just beyond the critical contrast

This argument uses the labeled scalar section of [the main proof](../PROOF.md) and the inequalities in [certify.py](../certify.py). The [extra check](window.py) evaluates the same five cells and verifies the constants with rational arithmetic. It shares the interval model. Run it as `python -B optimum/test_audit/window.py` from the extracted root. The [record](window.log) displays approximate endpoints, with strict inequalities tested before formatting.

## Quantities and scope

Write \(H=\{0,1,7\}\), \(\sigma_j=1\) on H and \(-1\) elsewhere, \(c_e=\mathbf1+e\sigma\), \(K_e=[1-e,1+e]^8\) and \(E=0.0031\). If \(\delta_*\) denotes the sharp contrast then \(e_*=\delta_* /(2+\delta_*)\). Fix \(e_*<e\le E\), put \(h=e-e_*\), and use the same physical mass units throughout. Let \(t(m)\) be the unique positive stationary point of \(g(s,m)\) on this section. It is the strict minimum on \([0,.28]\). Define \(f(m)=g(t(m),m)\). It is analytic locally and differentiating at the stationary point gives \(f_{m_j}=g_{m_j}(t(m),m)\). Put \(s_*=t(c_{e_*})\). The scalar tests give \(f(c_{e_*})=0\) and
\[
 |s_*-.11765035518923213807|<40\cdot 10^{-6},\qquad .117<s_*<.118 .
\]
This uses the updated pivot derivative bound \(10^{-6}\) and curvature \(1/40\).

## Localization before taking derivatives of the minimum

Let \(a_j(s,m)=\sigma_j g_{m_j}(s,m)\). In cell 23, including \(s_*\), each \(a_j>.0164\) and \(\sum a_j<.484\) for all \(m\in K_E\). For \(m\in K_e\) write \(d_j=\sigma_j(c_{e,j}-m_j)\ge0\) and \(D=\sum_j d_j\). Along the segment from \(c_{e_*}\) to m the change in coordinate j is \(\sigma_j(h-d_j)\). Therefore
\[
 f(m)\le g(s_*,m)<.484h-.0164D .
\]
This upper bound precedes any assertion about signs at \(t(m)\). In particular \(f(m)\ge0\) forces \(D<30h<.000146\) and \(g(s_*,m)<.0000025\).

The five cells covering \([.105,.130]\) certify \(g_{ss}>.14\). If \(t(m)\) were outside this interval, at least .012 of the segment starting at \(s_*\) toward \(t(m)\) would remain in it. The derivative is monotone over the whole segment, by convexity on \([.06,.17]\), and vanishes at its far endpoint. Integrating just over the initial length .012 gives
\[
 g(s_*,m)-f(m)\ \ge\ .14(.012)^2/2>.0000025 ,
\]
a contradiction for \(f(m)\ge0\). Thus \(t(m)\) lies in the five-cell window whenever \(f(m)\ge0\). In that window
\[
 .01<a_j(s,m)<.13,\qquad \sum_j a_j(s,m)>.44 .
\]
At a stationary zero \(f(m)=0\), compare the two masses at the same fixed coordinate \(t=t(m)\). Since \(g(t,c_{e_*})\ge0\), the same segment integral now yields
\[
 0\ge g(t,m)-g(t,c_{e_*})>.44h-.13D .
\]
Consequently **every positive-side fold in \(K_e\) lies in the annulus \(3h<D<30h\)**. Both inequalities are strict for \(h>0\). The lower inequality is specific to zeros, not the full region with positive f.

## Radial graph and reachability

For any \(e'\) between \(e_*\) and E at which \(f(c_{e'})=0\), the derivative along the increasing corner path is \(\sum a_j>.44\). This includes \(e_*\) by the pivot location. Thus \(f(c_e)>0\) for every \(e>e_*\) in the stated range. A later first zero after a positive interval would require a nonpositive derivative there.

For \(\alpha_j\ge0,\ \sum\alpha_j=1\), put \(m_j(D)=c_{e,j}-\sigma_j D\alpha_j\). The segment \(0\le D\le30h\) lies in \(K_e\) since \(30h<.000146<e\). At \(D=30h\) the upper bound gives \(f<0\). At every zero, the radial derivative is \(-\sum\alpha_j a_j<-.01\). Continuity and the strict crossing direction give exactly one zero per ray. Every positive-side zero occurs on one such ray, including rays on faces of the simplex. The implicit function theorem gives a locally analytic radius extending across each face in its affine parameter space. Each ray is recovered uniquely by \(\alpha_j=d_j/D\). Reflection gives the negative-side sheet at \(Pc_e\). The two upper-bound neighborhoods are disjoint. Their centers have \(\ell^1\) separation \(12e\) because \(P H\) is disjoint from H. The derivative signs, strict curvature, and regular transverse solve make each turning zero an ordinary fold.

For any m on the positive sheet, \(D<e\) forces \(\operatorname{sign}(m_j-1)=\sigma_j\). Along the straight segment \(m(r)=\mathbf1+r(m-\mathbf1)\), the derivative of \(f(m(r))\) at any zero is \(\sum_j a_j|m_j-1|>0\). There is therefore no earlier positive-side zero. A negative-side fold would require the opposite sign at every index of H and is impossible on this segment. All three scalar roots remain regular up to the final coalescence, making that fold reachable as a first loss from equality. The contrast also increases along this path. Reflection proves the other side.

These are two graphs for a fixed labeled chart in a fixed mass cube. Common scaling, reflection and permutations can identify points between or within the graphs. A simplex here parametrizes inward directions at a corner, not inequivalent normalized mass ratios. Neither the annulus nor the reachability argument counts disconnected solution families elsewhere in the full system.
