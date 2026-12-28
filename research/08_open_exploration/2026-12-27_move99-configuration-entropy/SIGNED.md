# A signed profile for the same mixed partners

The [pointed flow audit](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/README.md#what-the-averaged-return-proves) distinguishes the two orientations of square packings and explains why return monotonicity alone cannot give an exponential loss. [TILT](TILT.md) controls unsigned counts. Here we perturb the kernel by a **skew** matrix. Its eigenvalues need not be real. A reflected symmetric tilt bounds their moduli, giving a joint constraint on the signed and unsigned counts.

Use the notation, pair law and block of TILT. Write $\Delta_r$ for the number of differences $y_s-x_s=+r$ less the number equal to $-r$ in $J$, using representatives $0,\pm1,\pm2$. Put
$$
 I=i/k,\quad J_2=j/k,\quad X=\Delta_1/k,\quad Y=\Delta_2/k,\quad
 p=2c/w,\quad b=c/(qw),\quad \tau=\tan(\pi/7).
$$
Except for exponentially small **absolute** mass in $k$, this quadruple lies within any fixed positive tolerance of
$$
 X+2Y=0,\qquad
 (I-p)^2+(X/\tau)^2\le b^2,\qquad
 J_2=dt-t(d-ea/c)I .
$$
In particular for each sign separately there are at least $0.095k$ ones of that sign and $0.026k$ twos of that sign, and $|\Delta_1|<0.134k$. This strengthens the simultaneous partner statement in TILT with the **same** $1.949^n$ count, by adding these tests before the subset argument. It applies for any prescribed orientation on each coordinate, by reflecting those axes in the underlying code. A subexponential family of block and orientation choices is allowed under the same $\Delta+\log b_{\rm tests}=o(k_0)$ assumption there. It does not allow the orientation to depend on the sampled pair.

## Signed displacement

Write $S_r$ for the matrix with entries $+1,-1$ on directed differences $+r,-r$ and zeros elsewhere, and $V=cS_1+2tS_2$. At Fourier angle $\theta$ the eigenvalue of $V$ is $2\mathrm i(c\sin\theta+2t\sin2\theta)$ up to convention. At the two zero modes of $Q$ it vanishes since $c=4qt$. Elsewhere it is imaginary and the eigenvalue of $Q$ is positive. Hence every eigenvalue modulus of $Q+zV$ is bounded by the corresponding $Q$ eigenvalue times $1+O(z^2)$ for small real $z$. The estimate tensors on $J$ by simultaneous unitary diagonalization, with absolute values bounding the quadratic form. The resulting mass is at most $\exp(O(kz^2))$ since the original mass is at most one. On each surviving pair its multiplier has log $z(\Delta_1+2\Delta_2)+O(kz^2)$. Taking small fixed $z$ of either sign gives exponential tails for $|X+2Y|$ outside any positive tolerance.

## Disk constraint

Fix real $\alpha,\beta$ with $\alpha^2+\beta^2=1$, and for $z>0$ compare
$$
 Q+z(\alpha A+\beta S_1/\tau)\quad\text{to}\quad Q-zA .
$$
At the zero modes of $Q$ the first eigenvalues have modulus $2qz$, exactly the eigenvalues of the second. On the surviving modes the log ratio of moduli is at most
$$
 (1+\alpha)(2/w)z+O(z^2)
$$
since the skew part is imaginary and the adjacency eigenvalue divided by the $Q$ eigenvalue is at most $2/w$ by TILT. The implied constant is uniform on the circle. Tensor and use the bound on $H(z)$ in TILT. The total mass for the perturbed matrix is bounded above by
$$
 \exp\left(kz\left[(1+\alpha)2/w-m+2\eta+O(z)\right]\right)
$$
for arbitrarily small fixed $\eta>0$ and sufficiently small $z$. For each pair its multiplier has log $kz(\alpha I+\beta X/\tau)/c+O(kz^2)$ and is positive. Thus the excess of $\alpha(I-p)+\beta X/\tau$ above $c(2/w-m)=b$ by any fixed amount has exponentially small mass. Use a finite net on the unit circle for each fixed tolerance, since $I,X$ are bounded. This proves the disk. The affine equation is the slope condition from TILT.

## Constants and scope

On the limiting profile the smaller one-step sign fraction is at least $(p-b/q)/2>0.095$. For $h=t(d-ea/c)$ the smaller two-step sign fraction is at least
$$
 \tfrac12\big(dt-hp-b\sqrt{h^2+\tau^2/4}\big)>0.026
$$
by the disk and $Y=-X/2$. Also $b\tau<0.134$. The margins are strict by the [rational check](checks/fiberstep.py). As with TILT, the conclusion gives simultaneous necessary conditions under equality. It makes no inference that such a profile is impossible.
