# A lower and upper density of one-step differences on every large block

B68 permitted a different middle code for each starting word. Here we use a common matrix on one code and all seven slices of a single nonnegative vector. The [fixed-face method](../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md) identifies the bottom-frequency obstruction. We move the adjacency coefficient in both the majorant and the smoothed matrix, while keeping their difference fixed. This turns approximate frequency concentration into a bound on the derivative of a log moment. A second argument reflects the upper tail across zero tilt.

Write $q=\cos(\pi/7)$, $u=1/(2q)$, $w=1+2u$, $T=7/w$, and let $A,B$ be distance-one and distance-two adjacency. Use
$$
 P=I+uA,\qquad Q=P^2/w=aI+cA+tB,\qquad
 a=(1+2u^2)/w,\quad c=2u/w,\quad t=u^2/w .
$$
The square here is ordinary matrix multiplication. In the [previous notation](PARTNERS.md) $Q=P-tD$, $D=dI+eA-B$, $d=4q-2$, $e=2(1-q)$. This specific $t$ gives a nonnegative Gram representation of the full matrix.

## Uniform weighted tails

For any unit nonnegative vector $f$ supported on a code, give ordered pairs the unnormalized mass
$$
 \mu(x,y)=f_x f_y Q^{\otimes n}(x,y) .
$$
The total is at most one. In **any** prescribed block $J$ of $k$ axes let $i$ count ones and $j$ twos. Define
$$
 \ell=\frac{c(2-1/q)}{w}=0.221917\ldots,\qquad
 h=4c/w-\ell=0.775369\ldots .
$$
For each $\epsilon>0$ the mass outside $[\ell-\epsilon,h+\epsilon]$ for $i/k$ is at most $2\exp(-b_\epsilon k)$ for some $b_\epsilon>0$ independent of the code, dimension and block. The bound is on absolute mass. The proof does not divide by a potentially exponentially small total.

## A differential estimate from seven nonnegative measurements

For $z>0$ sufficiently small put $L=Q-zA$, $R=P-zA=L+tD$. Then $R$ is positive definite and $L$ is completely positive. Indeed $Q$ is the sum of translates of $(u,1,u)(u,1,u)^\top/w$ on three consecutive letters. Also $aI+tB$ has a nonnegative edge decomposition since $a\ge2t$. Their convex combination gives $L$. It is positive definite since $a>2t$.

Let $H(z)$ be the quadratic form at $f$ of $L$ on $J$ and $Q$ off $J$, and put $\psi(z)=-\log H(z)/k$. We have $0<H(z)\le1$ because replacing $L$ by $R$ and exterior $Q$ by $P$ gives identity on the code. Put $E_s$ for the same form with $L$ at site $s\in J$ replaced by $tD$, and $U_s$ for replacement by $A$. They are nonnegative. On the common Fourier basis, use the squared Fourier coefficients times the product eigenvalues of the original form, divided by $H(z)$, as probabilities. Terms of zero exterior eigenvalue may be discarded. Replacing all $L$ by $R$ gives
$$
 \mathbb E\prod_{s\in J}(1+r_s)\le 1/H(z),\qquad
 r_s=\lambda_s(tD)/\lambda_s(L)\ge0 .
$$
The ratios are uniformly bounded by a constant $K$ even as $z\downarrow0$. At frequencies $\pm3$ the numerator vanishes. Elsewhere the denominator is bounded away from zero. Jensen and $\log(1+r)\ge r/(1+K)$ give
$$
 \sum_{s\in J} E_s\le (1+K)k\psi(z) H(z).
$$

Set $m=(2-1/q)/w$. For every $\eta>0$ there are $C_\eta<\infty$ and $z_\eta>0$ such that for nonnegative seven-vectors $v$ and $0\le z\le z_\eta$,
$$
 v^\top A v \ \ge\ (m-\eta)v^\top L v-C_\eta v^\top (tD)v .
$$
To see this first restrict to $\ker D$, with frequencies $0,\pm3$. A nonzero nonnegative vector there has the form $v_b=\alpha(1+r\cos(6\pi b/7+\phi))$ with $\alpha>0$ and $0\le r\le1/q$, since one sampled angle is within $\pi/7$ of $\pi$. Thus $v^\top A v/v^\top Q v=(2-qr^2)/w\ge m$. On the nonnegative unit sphere $v^\top Qv$ is bounded below by its constant mode. For $0<\eta<m$ the desired inequality without the error is strict on the kernel at $z=0$, so it persists in a neighborhood for small $z$. On the compact remainder $v^\top(tD)v$ has a positive minimum. Larger $\eta$ are immediate.

Expand all the **other** factors of the original form as nonnegative outer products. Each contraction of $f$ leaves a nonnegative seven-vector for the displayed inequality, so $U_s\ge(m-\eta)H-C_\eta E_s$. Since $H'=-\sum U_s$,
$$
 \psi'(z)\ge m-\eta-C_\eta(1+K)\psi(z).
$$
The initial value is nonnegative. Integration gives $\psi(z)\ge (m-2\eta)z$ for all sufficiently small positive $z$, uniformly in $k$. But $H(z)=\sum\mu(x,y)(1-z/c)^i$. For $i/k\le\ell-\epsilon$ divide the bound on $H(z)$ by $(1-z/c)^{(\ell-\epsilon)k}$. The log exponent per site is at most $(-\epsilon/c+2\eta)z+O(z^2)$, strictly negative for small fixed $\eta$ and then small fixed $z$.

## Reflection

The Fourier eigenvalues of $Q+zA$ can be negative. For sufficiently small $z>0$ they satisfy, component by component,
$$
 |\lambda(Q+zA)|\le\frac{w+2z}{w-2z}\lambda(Q-zA).
$$
At $\pm3$ the two absolute values coincide. On the surviving modes of adjacency eigenvalue $b$ the largest positive ratio $b/\lambda(Q)=wb/(1+ub)^2$ occurs at $b=2$. Indeed for the other positive eigenvalue $b=2\cos(2\pi/7)$ the comparison reduces to $(2-b)(1-2bu^2)>0$. Negative modes need no increase. Tensor and sum squared Fourier coefficients to obtain
$$
 \sum\mu(x,y)(1+z/c)^i\le ((w+2z)/(w-2z))^k H(z).
$$
The upper-tail log exponent at $h+\epsilon$ is again at most $(-\epsilon/c+2\eta)z+O(z^2)$. This proves both bounds.

## Simultaneous profiles in several prescribed blocks

The slope argument of [BALANCE](BALANCE.md) works on $J$ alone with $Q$ held fixed outside it. For the two-sided displacement use the larger interval in [PARTNERS](PARTNERS.md), since $t=u/(2+2q)$ is strictly below $u/(3-u)$. Except for exponentially small mass,
$$
 j/k=dt-t(d-ea/c)i/k+O(\epsilon)
$$
with arbitrarily small fixed error. At the limiting endpoints of the one-step interval the two-step frequencies range from $0.085225\ldots$ to $0.191500\ldots$. Thus one can require
$$
 0.221k\le i\le0.776k,\qquad
 0.085k\le j\le0.192k,\qquad i+j\ge0.413k
$$
and also require slope accuracy sufficiently small that the entry from the block is at most $1.949^{-k}$. Indeed the negative log per letter is affine on the limiting segment and its minimum there exceeds $\log(1.949)$.

For $f$ uniform in squared mass on a code of size $M=T^n e^{-\Delta}$ let a family of $b$ prescribed blocks include the full block, with minimum size $k_0$ satisfying $\Delta+\log b=o(k_0)$ and $k_0\to\infty$. Discard pairs violating any of these tests. Total discarded mass is at most $e^{-\Omega(k_0)}$ by a union bound. If a fraction $\tau$ of the words have fewer than $1.949^n$ remaining partners, use the strict entry margin on the full block, say $e^{-\xi n}1.949^{-n}$, and the constant mode on this subset to get
$$
 e^{-\Delta}\tau^2\le e^{-\Omega(k_0)}+\tau e^{-\xi n}.
$$
Hence almost every word has at least $1.949^n$ partners **each satisfying all these block tests at once**, with an exponentially small exceptional fraction in $k_0$. No three occurs. This is a different conclusion from PARTNERS, which localizes all twos to one chosen block and uses a larger tilt. Here the twos must occur throughout the tested blocks.

One may designate **one** tested block and additionally require $i/k\le1/2$ and $j/k\ge0.138$ on it. Indeed the Fourier reflection comparison gives $A\preceq(2/w)Q$. Replacing one site by $cA$ counts a one there, so the normalized mean of $i/k$ on any subset is at most $2c/w<1/2$. Markov leaves at least $1-4c/w>0$ of its weighted mass below the cutoff. Apply the preceding subset lower bound with that constant factor before subtracting the discarded mass. The slope then gives the extra bound on twos. This last argument does not impose the extra cutoff on all blocks jointly. [Rational checks](checks/fiberstep.py) use $10^{-4}$ tolerance on both the one-step interval and the affine formula for the two-step proportion.

The result is conditional at the theta rate and supplies no upper improvement by itself. It exploits the seven-point harmonic kernel, makes no spectral-point or complement claim, and allows the pentagon to have mixed contacts at equality.
