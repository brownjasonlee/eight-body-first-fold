# Audit of regularity for the 18 remaining shapes

**Finding.** All 18 equal-mass witnesses other than 9 and 14 have regular sections throughout \([319/320,321/320]^8\), with all labels retained. This covers paths of contrast at most \(2/319\), strictly beyond the proposed optimum. I found no acceptance or gluing flaw. This statement concerns only continuations of the listed witnesses.

## Replay with a second calculation of the derivatives

Run from the research directory with assertions enabled, python-flint and NumPy.

    python -Bu optimum/normal/audit_others.py

[Source](audit_others.py) · [Run log](others.log) · [Main grid calculation](../../nearby/grid.py)

The [main runner](../certify.py) imports the proof function directly and uses 3,125 ppm. The command-line front end of grid.py has its own narrower limit of 3,000 ppm. The imported computation uses the requested integer radius throughout and checks the actual subdivision. Root data come from [rounded hints](../../fold/portable.py), backed by [verified enclosures](../../nearby/branches.py). Precision here is 192 bits.

The audit reruns the entire 18-shape proof, repeating the root isolation, contact and gluing checks. It adds an independent computation on every accepted box. It shares Arb arithmetic, the initial roots, the basis and predictor, and the grid driver with the main proof. It does not independently reimplement subdivision or solve the other two shapes.

| Shapes | Nodes | Accepted boxes | Maximum depth | Contacts |
|---|---:|---:|---:|---:|
| 2 | 15 | 8 | 3 | 15 |
| 4 | 3 | 2 | 1 | 3 |
| Remaining 16 | 16 | 16 | 0 | 16 |
| Total | 34 | 26 | 3 | 34 |

For an edge vector \(d p\) with \(p\) unit, let \(q\) be its quarter-turn. Write \(u,v\) for the radial and tangential components of a vector increment. The two components of \(g(z)=z/\|z\|^3\) in those fixed coordinates start at \((1/d^2,0)\). Their first differential is \((-2u,v)/d^3\). Their second differential on the repeated increment is \((6u^2-3v^2,-6uv)/d^4\), by direct expansion of \((d+u,v)((d+u)^2+v^2)^{-3/2}\). Polarization gives the entire Hessian. Multiplication by the opposite body's mass adds both mixed derivatives. The audit applies the negative contribution to the first endpoint and positive contribution to the second.

This reassembles the full force, its first derivatives and its signed second derivatives in all 23 variables before computing the left projection afresh. Every projected constant, linear and absolute quadratic entry agreed by interval overlap, including all 206,310 quadratic entries. More importantly, all 390 strict image and contraction row checks succeeded using the independently derived coefficients. For the final directional remainder I used a support bound on the weighted velocity box in place of summing the lengths of its generators.

## Gauge, signs and torque

Use physical equations \(F_i=x_i-\sum_{j\ne i}m_jg(x_i-x_j)\) at unit multiplier. Their torque \(\sum_i m_i x_i\times F_i\) vanishes identically. A solution has zero mass center by summing the weighted equations. The equal-mass root proof deletes the vertical component of body zero, setting that position component to zero. The strict positivity of its horizontal coordinate and zero torque restore the omitted equation at equality. For unequal centers below, the grid uses physical equations directly.

Let \(J\) rotate every point by a quarter-turn. The branch fixes \(n=J\operatorname{mid}(q_0)\) using the enclosed equal root \(q_0\). For \(a=n^Tq_0\) and \(b=n^TJq_0>1\) the rotated point \((bq_0-aJq_0)/\sqrt{a^2+b^2}\) satisfies the common gauge \(n^Tx=0\). Every subsequent contact replaces the same vertical equation by this gauge. The inverse-based row checks on the center cube of radius \(2^{-97}\) force a contraction and an interior solution. The horizontal coordinate of body zero is greater than one there, so again torque restores the omitted equation.

At reference mass \(\mu\), write \(D=\mathrm{diag}(\mu_i I_2)\). The columns of \(V\) are numerically proposed and then projected exactly onto \(n^\perp\) using interval enclosures. With \(H=F_x(c,\mu)\), invertibility of \(V^TDHV\) verifies their full rank. For \(B=(V^TDHV)^{-1}V^TD\), the kernel is the line spanned by \(D^{-1}n\). The check evaluates the torque of this generator using **actual** masses throughout the proposed box and proves it strictly positive. Thus \(BF=0\) implies \(F=0\).

## Uniform contraction

For \(m=\mu+\delta\) the correction solves \(y=y-BF(c+V(S_0\delta+y),m)\). Writing \(L=-F_m\), the constant is \(-BF(c,\mu)\) and the linear part is \(T y+(BL-S_0+TS_0)\delta\) with \(T=I-BHV\). The signed Hessian is projected before taking absolute values. Its image bound has factor \(1/2\), while its differentiated bound has factor one.

For each edge the support of the displacement box in twelve directions modulo sign, divided by \(\cos(\pi/24)\), bounds every displacement norm by \(\rho\). Each direction is within \(\pi/24\) of a test direction modulo sign. Set \(d_* = d-\rho>0\). For a projected row write \(U=\|\mu_j B_i-\mu_i B_j\|\), \(W=\|B_i\|+\|B_j\|\) and \(e\ge\max_i|\delta_i|\). The [derivative bounds](FOURTH.md) give the quadratic truncation remainder
\[
 4U\rho^3/d_*^5+3We\rho^2/d_*^4 .
\]
The derivative in the correction variables has remainder at most
\[
 (12U\rho^2/d_*^5+6We\rho/d_*^4)\|\Delta x_i-\Delta x_j\| .
\]
Here the velocity changes positions only, keeping masses fixed. These estimates follow by Taylor expansion separately for the constant and varying parts of the edge masses.

The map sends each closed correction box strictly inside itself. Its derivative has norm less than one in the weighted maximum norm, as certified by the positive row weights. Hence the solution is locally unique and \(BF_x V\) is nonsingular. The rotation \(Jx\) is a nonzero null vector of \(F_x\) at any such solution. Since \(V\) spans a 15-dimensional subspace on which \(F_x\) is injective, the rotation is transverse to the slice and is the only null direction. This certifies regularity modulo rotations, also at collinear solutions.

## Gluing and path scope

The boxes share one fixed slice per starting shape. The integer parameter ticks are \(2^{-16}\) ppm. Every split halves a positive even half-width and passes its own certified center to both children. Each inherited contact is routed to a containing child, including ties routed to one side. At a leaf the left inverse \((V^TV)^{-1}V^T\) converts contact displacement into correction coordinates after removing \(S_0\delta\). This is exact because the two points satisfy the same linear gauge. The strict inclusion test and uniqueness identify the contact with that leaf's solution.

By induction both child sections realize their shared center. On their connected common face their coincidence set is closed by continuity and open by local uniqueness on the slice. Thus they coincide on the whole face. The pasted section retains every inherited contact. This handles a boundary point that belongs to several leaves, since local uniqueness there applies to any nearby full solution in the same slice. The volume and contact counts are separate consistency checks.

Finally common scaling of all masses by \(k\) scales a solution by \(k^{1/3}\) without changing rank. Choosing \(k=2/(\min m+\max m)\) maps the entire contrast sublevel \(\max m/\min m-1\le2/319\) into the cube above. This is continuous through mass ties. The solution for any other labeling follows by permuting the masses and the positions together. Uniqueness along a path prevents a different continuation from separating from the regular section. This argument does not exclude unrelated solutions away from the 18 germs.

