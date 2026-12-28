# The distance-three law from fixed counts to a growing number of positions

[LAYERS](LAYERS.md) obtained a Poisson law for a fixed perturbation in case B. [MIXTURE](MIXTURE.md) makes a universal small two-step expectation untenable as an intermediate claim. Instead of comparing two partners through a projection, we test **direct pairs on the same code and input**. We compensate the new distance-three entry by an adjacency change killing the perturbation on precisely the two null modes of $P$. This gives a common law at both ends of the [localized alternative](LOCALIZED.md).

Use [ROWLAW](ROWLAW.md) notation with $L=o(k)$, $k=np\to\infty$, $p\to0$, $0\le z\le p$. Write $A_3$ for distance-three adjacency, $i,j,d$ for the numbers of ones, twos and threes in a pair and $X=i/n$. Define
$$
 h=\cos(2\pi\cdot 2/7)/\cos(2\pi\cdot 3/7)>0,\qquad
 \chi=2(1-h)/w=2R_{03},\qquad
 H(x)=\chi+(h/u)x .
$$
Indeed the eigenvalues of $A_3$ and $A$ at frequency three are $2\cos(4\pi/7)$ and $2\cos(6\pi/7)$. Pair $A_3-hA$ with the row $R_{0,\cdot}$ supported in Fourier modes $0,\pm3$ to verify the second identity.

## Every fixed number of threes

Write $\sigma_d$ as in [ROWBLOCKS](ROWBLOCKS.md), using the original $B,a,\lambda$. In particular $\sigma_0=\nu$. For every fixed integer $d\ge0$ and continuous $\phi$ on $[0,1]$,
$$
 \boxed{\displaystyle
 \int g(x)\phi(X)\,d\sigma_d(x,y)
 =\int g(x)\phi(X) H(X)^d\,d\nu(x,y)+o(1)}
 \tag{1}
$$
uniformly over all real test functions $|g|\le1$ of the **entire starting word**. Here $x$ denotes a word and $X$ a fraction. In particular the layer mass is at least $\chi^d-o(1)$ without any short-contact assumption. For uniform inputs and $\Delta=o(k)$ one may always use $z=0$. The proof requires no limiting distribution of $X$.

For example, for $v\ge0$ fixed, replacing $B$ by $B+vA_3/n$ and renormalizing gives a mixed Poisson description. First reweight $\nu$ by $e^{vH(X)}$ and normalize. Given $X$, sample the number of threes from a Poisson law of mean $vH(X)$. The prediction agrees to $o(1)$ for each fixed count with the start and continuous density tests above. This follows by multiplying (1) by $\binom nd(v/n)^d$ and summing, with the uniform majorant $(C v)^d/d!$ from $\|\sigma_d\|\le(7/(w-2z))^d$. The variable $X$ in this description is still the one-gap fraction. In B it tends to zero and the original Poisson parameter $\chi v$ is recovered.

## Proof by compensation

Fix $s\ge0$ and let $B_s=B-sA/n$. Its energy $\lambda_s$ is between $e^{-O_s(1)}\lambda$ and $\lambda$ because the original neighbor weight $b=B_{01}$ tends to $u>0$. Its weighted Fourier law has expected nonconstant count $o(n)$ by ROWLAW, including the bound $O(L+nz+1)$ at modes $\pm3$.

For bounded real $v\ge0$ form $B_s+v(A_3-hA)/n$. Relative to $B_s$ the eigenvalue ratios are $1+O_v(1/n)$ on the four nonconstant surviving modes. On $\pm3$ the factors are identical, including common zeros. On constants the ratio is $1+2(1-h)v/(n(w-2z-2s/n))$. Thus the product of ratios converges in mean square under the weighted Fourier law of $B_s$ to $e^{\chi v}$ by boundedness and the frequency estimate. This proves
$$
 \frac{(ga)^\top(B_s+v(A_3-hA)/n)^{\otimes n}a}{\lambda}
 = e^{\chi v}\frac{(ga)^\top B_s^{\otimes n}a}{\lambda}+o(1).
$$
Indeed apply Cauchy–Schwarz in the Fourier basis using the square root of $B_s^{\otimes n}$, since the energy at $ga$ is at most $\lambda_s$ by nonnegativity. The error is uniform in $g$.

Expanding by physical threes yields, up to $o(1)$,
$$
 \sum_{d\ge0}\frac{v^d}{d!}
 \int g(x)e^{-(s+hv)X/u}\,d\sigma_d
 =e^{\chi v}\int g(x)e^{-sX/u}\,d\nu .
$$
Use uniform convergence of the adjacency factor $(1-(s+hv)/(nb))^i$ and the factorial majorant, taking nonexistent layers as zero. Set $s=r-hv$ for fixed $r>0$ and $0<v<r/h$. The right side becomes $\int g(x)e^{-rX/u}e^{v H(X)}\,d\nu$. Coefficients at each fixed degree agree up to $o(1)$. Indeed for any sequence of $g$ a subsequence can be chosen along which all bounded coefficients converge simultaneously. The limiting power series coincide on the indicated interval, hence have identical coefficients. This rules out any subsequence with an error bounded away from zero. Linear combinations and uniform approximation by polynomials in $e^{-X/u}$ give (1), including the constant by letting $r$ decrease to zero.

## Growing perturbations

There exists $s_0>0$ such that for every sequence $v\to\infty$, $v\le s_0 k$, the actual tilted probability proportional to
$$
 a_x a_y\, C_{v,1}^{\otimes n}(x,y),\quad
 C_{v,r}=P-zA-rp(P-Q)+(v/n)(A_3-hA)
$$
satisfies, for every fixed $\epsilon>0$,
$$
 \Pr\left(\left|d/v-H(X)\right|>\epsilon\right)\le e^{-\Omega_\epsilon(v)},\qquad
 \Pr\left(\left|j/k-J(X)\right|>\epsilon\right)\le e^{-\Omega_\epsilon(k)}
 \tag{2}
$$
where $J(x)=\mu(1-x)+(1-Q_{01}/u)x$. Both functions are strictly positive on $[0,1]$. Under $L=o(zn)$, $zn\to\infty$ and $z=o(p)$, the one-gap fraction tends to zero for this law, so the counts have limiting proportions $\chi$ and $\mu$ on their respective scales.

**Energy comparison.** Write $Z(v,r)=a^\top C_{v,r}^{\otimes n}a$, $D=P-Q$, $W=A_3-hA$. Uniformly for $1/2\le r\le3/2$, $0\le v\le2s_0 k$, all entries are nonnegative and
$$
 0\preceq C_{v,r}\preceq (1+\chi v/n)P-zA .
$$
At the constant and null modes the upper bound is equality. Elsewhere choose $s_0$ sufficiently small using the fixed strictly positive eigenvalues of $D$ there. Positivity follows from continuity at the surviving modes. Hence $Z(v,r)\le(1+\chi v/n)^n$ by the exact code identity. The Fourier ratios relative to $B$ are $1+O(p)$ on the four nonconstant surviving modes and unchanged on the null modes. On constants they are at least $1+\chi v/n$. Jensen and the separate frequency bounds of ROWLAW give
$$
 n\log(1+\chi v/n)-O(L+v z)\le \log Z(v,r)\le n\log(1+\chi v/n).
 \tag{3}
$$
In fact the four modes cost $O(p L/p)$ and the missing constant gain on $\pm3$ costs $O((v/n)(L+nz))$. In particular these errors are $o(k)$. Removing $z$ increases the weight by at least $e^{czi}$ and obeys the same upper bound, proving the assertion on $X$ under the extra hypotheses.

For the finer $v$ scale a direct comparison is needed. At $r=1$,
$$
 \log\left(Z(v,1)/\lambda\right)=\chi v+o(v)
 \qquad(0<v\le2s_0 k).
 \tag{4}
$$
To verify both directions compare $B$ and $C_{v,1}$ by Jensen under their respective Fourier laws. For $C_{v,1}$ the mean number of nonconstant sites is still $o(n)$. Indeed the normalized upper majorant in (3) controls the four modes with a ratio gap at least $c p$ by taking $s_0$ smaller. Doubling the adjacency subtraction in that majorant gives ratio two on the lifted null modes for $z>0$, losing at most $O(z)$ per site elsewhere. The log deficit in (3) is $o(k)$. The zero-tilt case has no such modes. For either law all nonconstant modes have log ratio $O(v/n)$ in absolute value, whereas the constant log ratio is $(\chi+o(1))v/n$. This proves (4) without requiring $L=o(v)$.

**Profile estimates.** Under the law with $v,1$, multiply $v$ by $1+\alpha$ for small fixed signed $\alpha$. The log likelihood change before normalization is
$$
 d\log(1+\alpha)+i\log(1-\alpha hv/(n(C_{v,1})_{01})).
$$
The log energy change is $\chi\alpha v+o(v)$ by (4). On $d/v\ge H(X)+\epsilon$ choose $\alpha>0$ sufficiently small. The log likelihood change exceeds the log energy change by at least $c_\epsilon v$, using monotonicity in $d$ and Taylor expansion at the bounded threshold. The opposite deviation uses $\alpha<0$. This proves the first bound and in particular an exponentially small tail for $d$ larger than a sufficiently large constant times $k$ by taking a positive fixed $\alpha$ in the same likelihood bound.

Similarly change $r$ from one to $1+\alpha$ at fixed $v$. By (3) the log energy change is $o(k)$. The log likelihood change is
$$
 j\log(1+\alpha)
 +(n-i-j-d)\log(1-\alpha p\mu/(C_{v,1})_{00})
 +i\log(1-\alpha p(u-Q_{01})/(C_{v,1})_{01}).
$$
Outside the discarded $d=O(k)$ upper tail, the expression is monotone in $j$ with the sign of $\alpha$. At $j/k=J(X)\pm\epsilon$ it is $k(\pm\alpha\epsilon+O(\alpha^2)+o(1))$ uniformly. This yields the second bound. The argument at $v=0$ for the two count works directly with $d=0$.

In particular at $v=s_0 k$ under the sparse assumptions, we have real pairs with both twos and threes in numbers proportional to $k$ and $o(n)$ ones, on the same input as the original no-three test. No conclusion here says that these pairs can be spliced or that forcing them changes the capacity bound.

## Two endpoint tests and an operator estimate

In (1) one can replace $g(x)$ by $g(x)g'(y)$ with both functions bounded by one in absolute value. Here the error is uniform over both choices. To see this, let $D$ be the symmetric matrix of the difference, with the factors $a_x a_y/\lambda$ removed. In particular the first term retains its factor $1/\binom nd$. For any $0\le c\le a$ entrywise, $c^\top D c=o(\lambda)$. If its $F$ energy is $o(\lambda)$ this follows from the layer majorant applied to $c$. If the energy is comparable to $\lambda$, normalize $c$ to unit norm and apply (1) with constant test. The new log loss is at most $L+O(1)$. Subsequence selection covers every sequence of such choices. Polarize using the average of two inputs, and split signed functions into positive and negative parts.

More generally let $\lambda_*$ be the largest eigenvalue of $F$ restricted to the code and suppose $-\log\lambda_*=o(k)$. Then
$$
 \|D\|_{\mathrm{op}}=o(\lambda_*).
$$
The same dichotomy applies to **every** nonnegative vector of norm at most one, with reference energy $\lambda_*$ in place of $\lambda$. Polarization and the positive and negative parts of an arbitrary real unit vector finish the proof. This controls signed bilinear tests at the top energy scale. It gives no relative error on exponentially rarer events.
