# A two-step estimate for arbitrary nonnegative inputs

[PARITY](PARITY.md) rules out the proposed universal scale, and [PADDING](PADDING.md) lets an exceptional set dominate a spectral optimizer. Here we can **start with uniform inputs on the given code**. The stationary law is then normalized by row sums. We use a localized Cauchy–Schwarz bound, so no comparison between a small row and a large eigenvector entry is needed.

Use $B=(1-p)P+pQ-zA$, $0\le z\le p$ for sufficiently small positive $p$, on a genuine code $C$ of length $n$. Write $F=B^{\otimes n}$ on the ambient grid, $k=np$, and extend a nonnegative unit input $a$ by zero off $C$. Put
$$
 \lambda=a^\top F a,\quad L=\log(1/\lambda),\quad
 \nu(x,y)=a_x F_{xy}a_y/\lambda,\quad
 \pi_x=a_x(Fa)_x/\lambda.
$$
Given $x\sim\pi$, draw two independent partners according to $\nu(\cdot\mid x)$. Let $m$ be the expected number of ones (gap-one sites) in a single step and $N$ the expected number of mutual threes between partners.

**Theorem.** With positive absolute constants $c,C_0$,
$$
 c(pm+np^2)-C_0 L\ \le\ N\ \le\ C_0(pm+np^2+L).
$$
The earlier [composition comparison](COMPOSITION.md) only covered Perron inputs and gave no lower estimate from $m$. In particular for $L=o(k)$ a positive mean density of ones forces $N$ of order $k$. In the short-contact regime this estimate alone need not resolve the $np^2$ scale.

## Localized control of shifted rows

Put $v=F^{1/2}a/\sqrt\lambda$. Under the unitary Fourier law of $v$ the expected number of nonconstant positions is at most $C_1(L/p+nz)$. First compare $B$ with $P-zA$. The factorwise eigenvalue ratios on the four modes other than $0,\pm3$ are at least $1+c_1p$ since $P-Q$ is strictly positive there. The remaining ratios are one. At $z=0$ ignore the two zero modes. The product has expectation at most $1/\lambda$ by the exact identity for the comparison on $C$. Jensen controls the four-mode count by $O(L/p)$. To count $\pm3$ at $z>0$, compare with $P-2zA$. The ratio there is two. At all other modes it is at least $1-C_2 z$, so Jensen gives $O(L+nz)$ for those two modes.

Choose a uniform axis $i$ independently of $x$, translate its starting letter to zero, and set
$$
 h_d=\frac{\sum_{y:\ y_i=x_i+d}a_y\prod_{j\ne i} B_{x_j y_j}}{(Fa)_x},
 \qquad Y=\|Bh-\mathbf1\|_\infty .
$$
Thus $B_{0d}h_d$ is the probability of step $d$. For **any** event $E$ on $(i,x)$ we have
$$
 \mathbb E[\mathbf1_E Y]\le C_3\sqrt{\Pr(E)(L/k+z)}. \tag{1}
$$
Indeed fix $i$ and a shift $S$ on it. The absolute change in the row ratio on the event, integrated over $\pi$, is $g^\top(S-I)Fa/\lambda$ for $g_x$ equal to $a_x$ times the sign of the change on the event and zero elsewhere. Entrywise nonnegativity gives $g^\top Fg\le\lambda\Pr(E\mid i)$ by removing the indicator on one endpoint. Since $S$ commutes with $F$, Cauchy–Schwarz gives the bound $\sqrt{\Pr(E\mid i)}\|(S-I)v\|$. Sum over shifts and average over $i$, using the Fourier count. In particular for fixed $\tau>0$,
$$
 \Pr(Y>\tau)+\mathbb E[Y\mathbf1_{Y>\tau}]=O_\tau(L/k+z).
$$
The same argument gives (1) with a constant depending on $r$ for a uniform fixed $r$-set, all prefix shifts, and the corresponding tensor and conditional vector.

## A seven-letter inequality

Put $s_j=h_j+h_{-j}$, $b=B_{01}$ and $t=Q_{02}$. Then $b s_1+pt s_2\le1$, $\mathbb E b s_1=m/n$, and the probability of a mutual three at this site is
$$
 D=2bpt(h_1h_{-2}+h_{-1}h_2)+2(pt)^2 h_2h_{-2}.
$$
For sufficiently small fixed $\tau>0$, on $Y\le\tau$ we claim
$$
 c_4(p b s_1+p^2)\le D\le C_4(p b s_1+p^2).
$$
The column sums imply $\|h\|_1\le 7(1+Y)/(w-2z)$, proving the upper bound. For the lower bound consider the compact limiting family $h\ge0$, $Ph=\mathbf1$. Each such vector consists of the constant $1/w$ and a real sinusoid in modes $\pm3$. If it has two zeros they must be at circular distance two. Indeed both are minima of the sinusoid, consecutive in phase order, and $3^{-1}=\!-2\bmod 7$. Hence $h_1 h_{-2}+h_{-1} h_2$ can vanish only if both $h_1,h_{-1}$ vanish. This forces $h_d=R_{0d}$ by the five-column inverse in [RESET](RESET.md). Near that vector both $h_2,h_{-2}$ are bounded below by a positive constant, giving both terms of the desired bound. Away from that neighborhood on the limiting family the cross sum is strictly positive. Compactness extends the estimate to small $\tau,p$ since $B\to P$ uniformly. The location of the zeros uses the heptagon specifically.

On the bad event we still have $D\le 2pt s_2\le C_5p(1+Y)$. Apply (1) there, losing at most $O(p(L/k+z))$ in the upper estimate per site. In the lower estimate the omitted target costs at most the same order. Multiplying by $n$ would introduce an $O(kz)$ loss, absorbable above since $z\le p$. For the **lower** estimate retain the positive $p^2$ term on the good set and bound the lost $pbs_1$ more carefully as follows.

Under $L/k+z=o(1)$ the good event has probability $1-o(1)$, and $D$ on it contributes at least $c_4p^2$ regardless of $m$. More quantitatively, if $L/k$ is at most a sufficiently small constant and $p$ is small then the good event has probability at least $1/2$. Hence $N\ge c_4np^2/2$ and separately $N\ge c_4pm-C_7(L+np^2)$. Take a convex combination with sufficiently small positive weight on the latter. When $L/k$ exceeds that constant, enlarging the coefficient of $L$ suffices since $pm+np^2\le2k$. This proves the theorem.

## Cardinality scale

For $a=\mathbf1_C/\sqrt M$ with $M=|C|$,
$$
 \sum_x\pi_x^2=\frac{\|F[C,C]a_C\|^2}{M\lambda^2}\le \frac1{M\lambda}
$$
since the restriction is a PSD contraction. Thus $H_2(\pi)\ge\log M-L$ and every set of stationary mass $\gamma$ has at least $\gamma^2 M\lambda$ labels. In particular when $\Delta+L=o(k)$ this excludes the exceptional component of PADDING. A typical start under $\pi$ need not be typical under counting measure.

For $z=0$ the constant mode gives $L\le\Delta$. More generally $L\le\Delta+n\log(w/(w-2z))$. Hence in A of [LOCALIZED](LOCALIZED.md), the uniform input has $N\asymp k$ for every $z=o(p)$ since tilting can only lower absolute short mass. In B take the tilt from RESET with the short-mass witness, giving $L=o(zn)$ even with uniform input, and $m=o(n)$ by restoring $z$ and applying Jensen. Thus $N=o(k)$. In this case the conditional tensor laws and support estimates also transfer, as shown in [ROWBLOCKS](ROWBLOCKS.md).
