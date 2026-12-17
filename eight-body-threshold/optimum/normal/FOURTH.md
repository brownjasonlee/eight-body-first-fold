# Sharp bounds for the derivatives of the planar inverse-square force

Let \(g(x)=x/\|x\|^3\) with the Euclidean norm on \(\mathbb R^2\). For every integer \(k\ge 0\), \(x\ne 0\), and arbitrary real planar vectors \(u_j\), we have
\[
 \|D^k g(x)[u_1,\ldots,u_k]\|
 \ \le\ \frac{(k+1)!}{\|x\|^{k+2}}\prod_{j=1}^k\|u_j\|.
\]
Equality holds for purely radial directions. In particular, for \(r=\|x\|\),
\[
 \|D^3g(x)[z,u,v]\|\le \frac{24}{r^5}\|z\|\|u\|\|v\|,\qquad
 \|D^4g(x)[z,z,u,u]\|\le \frac{120}{r^6}\|z\|^2\|u\|^2 .
\]

## Proof

Keep the orthonormal basis \(p=x/r\), \(q\perp p\) fixed while varying \(h\). Set
\(L_\theta(h)=p\cdot h+i\cos\theta\,q\cdot h\).
For \(a>0\) and real \(b\), the substitution \(t=\tan\theta\) gives
\[
 \frac{2}{\pi}\int_0^{\pi/2}\operatorname{Re}\frac{1}{a+i b\cos\theta}\,d\theta
 = \frac{2}{\pi}\int_0^\infty\frac{a\,dt}{a^2(1+t^2)+b^2}
 =\frac{1}{\sqrt{a^2+b^2}} .
\]
With \(a=r+p\cdot h\) and \(b=q\cdot h\) this is exactly the potential \(\phi(x+h)=1/\|x+h\|\) on \(\|h\|<r\). On \(\|h\|\le r/2\) the denominator has modulus at least \(r/2\). The integral can be differentiated at \(h=0\) to any fixed order because the integrand and these derivatives are continuous on a compact set. Consequently
\[
 D^n\phi(x)[u_1,\ldots,u_n]
 =\frac{(-1)^n n!}{r^{n+1}}\frac{2}{\pi}
 \int_0^{\pi/2}\operatorname{Re}\prod_{j=1}^n L_\theta(u_j)\,d\theta .
\]
Each factor has modulus at most \(\|u_j\|\) by orthonormality. Pair \(D^k g\) with any unit vector \(w\). The result is \(-D^{k+1}\phi(x)[u_1,\ldots,u_k,w]\) since \(g=-\nabla\phi\). Taking the supremum over \(w\) proves the vector inequality. Choosing all \(u_j=w=p\) attains the bound.

## Consequence for Taylor enclosures

If \(\|z\|\le \rho<r\) and \(d=r-\rho\), then for \(0\le k\le 3\) the remainder after the first-order expansion of \(D^k g(x+z)\) at \(x\) has multilinear operator norm at most
\[
 \frac{(k+3)!}{2d^{k+4}}\rho^2 .
\]
This follows by integrating the \((k+2)\)nd derivative against \(1-s\) along \(x+sz\) for \(0\le s\le1\). In particular the bound for the linearization error of \(D^2g\) is \(60\rho^2/d^6\). The bound for the quadratic approximation error of \(Dg\) is \(20\rho^3/d^6\), and for the cubic approximation error of \(g\) it is \(5\rho^4/d^6\), by the same integral formula.

