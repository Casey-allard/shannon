# A uniform six-letter gap with arbitrary exterior

**Theorem.** Let $B$ be a nonempty code with $m$ designated positions on $\{1,\ldots,6\}$ and $d$ ordinary $C_7$ positions. At least one coordinate separates every two different words. Sample $X$ uniformly and observe $Z$ only on the designated positions, reporting each occurrence of 1 or 6 independently with probability $u$. In [PIVOT](PIVOT.md) notation,
$$
 \boxed{g=(m-\mathbb E|Z|)\log(T-1)+H(Z)+d\log T-\log|B|\ \ge\ \gamma m,\qquad
 \gamma=2^{-4000040}.}
$$
The tiny explicit constant is for definiteness. Write $T=7/(1+2u)$, $u=1/(2\cos(\pi/7))$, $p=1/T$, $s=T-1$, and $h,D$ for binary entropy and relative entropy in nats. Use $D(a\Vert b)$ for binary divergence when the arguments are numbers. A pair of different path letters separates if their absolute difference is at least two. We assume nothing about the capacity of the heptagon.

The [fixed Gram argument](PREDICTION.md) cannot simply change the word vectors after seeing earlier reports. Here the vectors stay fixed. We vary the probability law used in Jensen's inequality **on an entire last block of reports**, where the original conditional dependence has a controlled cost. The proof does not need the marginal rigidity estimate.

## 1. Change of observation law

Let $P$ be the joint law of $X,Z$ and $\mu$ product Bernoulli $p$ on $m$ bits. In [PIVOT (1)](PIVOT.md) use the original unit handle on each exterior coordinate with no observation there. This multiplies each word coefficient by $T^{-d/2}$. Hence the log collision bound is $(m+d)\log T-\log|B|$ and subtracting $D(P_Z\Vert\mu)$ gives $g\ge0$. In particular $m=0$ is settled.

For any $Q\ll P$ on the same pairs,
$$
 D(Q_Z\Vert\mu)-D(P_Z\Vert\mu)\ \le\ g+2D(Q\Vert P). \tag{1}
$$
Indeed Jensen under $Q_Z$ gives
$$
 D(Q_Z\Vert\mu)-2D(Q_Z\Vert P_Z)
 =\mathbb E_{Q_Z}\log\frac{P_Z(Z)^2}{\mu(Z)Q_Z(Z)}
 \le\log\sum_z\frac{P_Z(z)^2}{\mu(z)}
 \le (m+d)\log T-\log|B|.
$$
Use data processing. No physical re-encoding is required.

Take $J$ uniformly among subsets of size $j\ge1$ of the $m$ positions, $S=[m]\setminus J$. Use the original observation on $S$. For $i\in J$ set
$$
 r_i=\Pr_P(X_i\in\{1,6\}\mid Z_S),\qquad x_i=u r_i.
$$
Let $\mathbb E_*$ average over $J$, a uniform $i\in J$, and $Z_S$. Write $r,x$ for these random values. Put
$$
 c_j=\frac1j\mathbb E_J\left[\sum_{i\in J}H_P(Z_i\mid Z_S)-H_P(Z_J\mid Z_S)\right]\ge0 .
$$
Given $X,Z_S$, change the endpoint report probabilities on $J$ independently to $v_i=v(r_i)$, leaving interior letters silent. For fixed $J$ the change costs $\sum_{i\in J}\mathbb E[r_i D(v_i\Vert u)]$ in joint divergence. The outside output law is unchanged. Conditional output divergence on $J$ equals the sum of conditional single-site divergences plus conditional total correlation. In (1) discard the new nonnegative correlation and retain the old one. Thus
$$
 \mathbb E_*[D(vr\Vert p)-D(x\Vert p)-2r D(v\Vert u)]
 \le g/j+c_j .
$$
Use $v=u+u(1-u)(x-p)$, which lies strictly between zero and one. For $r>0$, convexity in the first argument and $D''(x\Vert p)\ge4$ give gain at least $4ru(1-u)(x-p)^2$ before the cost. Since $D(v\Vert u)\le(v-u)^2/[u(1-u)]$ by $\log t\le t-1$, we obtain, including $r=0$,
$$
 0.49\,\mathbb E_*[r(x-p)^2]\le g/j+c_j . \tag{2}
$$

## 2. Choosing the block

Suppose $m>0$ and $g<\gamma m$. Cartesian powers preserve this strict inequality since $g$ is additive. We can make $m$ divisible by $2^{4000010}$ with no computation. Write $b_t$ for the mean entropy of a bit conditional on a uniformly chosen set of $m-t$ other reports, averaging over the bit index too. The numbers $b_t$ increase weakly with $t$ by conditioning. The chain rule gives
$$
 c_j=b_j-j^{-1}\sum_{t=1}^j b_t
 =\sum_{t=2}^j\frac{t-1}{j}(b_t-b_{t-1}).
$$
For $j=m/2^\ell$, $10\le\ell<4000010$, the coefficient sum for any fixed $t$ over $j\ge t$ is at most two by a geometric series. Therefore $\sum_j c_j\le2\log2$. Choose one such $j$ with $c_j\le2\log2/4000000$. Now $g/j<2^{-30}$, so
$$
 \tau=\mathbb E_*[r(x-p)^2]<10^{-6}. \tag{3}
$$
The same $j$ will be used throughout. The conditioning keeps almost all other reports. We do not assert independence given every last bit.

## 3. Bounding the endpoint frequency

Let $w=\mathbb E_* r$ be the mean frequency of endpoints, $C=-\log(1-p)$. Partition each path into the three cliques $12,34,56$. Among words in a fixed product of these cliques the exterior projections are distinct and independent, so $|B|\le3^m T^d$. Consequently
$$
 \log(T/3)-\gamma \le D(P_Z\Vert\mu)/m
 \le \mathbb E_* D(x\Vert p)+(\log2)/1024 .
$$
For the upper inequality, the mean cross entropy against $\mu$ is unchanged, while $H(Z)/m=m^{-1}\sum_t b_t\ge b_j-(j/m)\log2$.
Convexity on $[0,p]$ and $[p,u]$ gives
$$
 D(x\Vert p)\le C(1-x/p)+4r|x-p|.
$$
On the first interval use the chord. On the second use $r\ge p/u$ and $(D(u\Vert p)/(u-p)+C/p)u/p<4$. Cauchy–Schwarz gives $\mathbb E_*r|x-p|\le\sqrt\tau$. It follows that
$$
 w\le\frac p u\left(1-\frac{\log(T/3)-\gamma-0.004-(\log 2)/1024}{C}\right)<0.41. \tag{4}
$$

## 4. Conditional entropy contradiction

Every position $i$ needs a test using other reports. Choose $S_i$ uniformly among sets of $m-j$ other positions independently of the words and reports. The estimates below are averaged over these choices, which are revealed to the decoder. The resulting average over all positions is exactly $\mathbb E_*$. Call $i$ active when $u\Pr(X_i\in\{1,6\}\mid Z_{S_i})\ge p/2$. This status is determined by the observed bits and sets.

* At a report, only 1 and 6 occur. Use two singleton cliques.
* At an inactive nonreport, use the two cliques $23,45$. Flag exceptions where an endpoint occurs and use two singleton cliques there instead.
* At an active nonreport use $12,34,56$.

The mean exception probability is at most $\mathbb E_*[r\,\mathbf1_{x<p/2}]\le4\tau/p^2<10^{-4}$. The flag vector costs at most $m h(10^{-4})$ by entropy subadditivity and concavity. The mean fraction of active nonreports is
$$
 \mathbb E_*[(1-x)\mathbf1_{x\ge p/2}]
 \le su w+\frac{\sqrt{2u\tau/p}}{p}
 \le su w+0.007.
$$
Indeed $1-x=sx+(p-x)/p$ and on this event $r\ge p/(2u)$. Given all the reports, sets, flags and clique indices, the remaining words lie in a common product of prefix cliques and have at most $T^d$ choices in the exterior. The index entropy bound therefore gives
$$
 \frac{H(X\mid Z)-d\log T}{m}
 \le \log2+h(10^{-4})+(su w+0.007)\log(3/2).
$$
But $H(Z\mid X)=mw h(u)$ and the definition of $g$ make the left side exactly
$$
 (1-uw)\log s+w h(u)-g/m.
$$
Replacing $g/m$ by $\gamma$ still leaves the latter expression larger than the upper bound by more than $0.018$ for $0\le w\le0.41$. Check the two endpoints by affinity. This contradiction proves the theorem. The [rational checks](checks/terminal.py) verify the numerical margins.

## 5. What this gives on unrestricted codes

Take an arbitrary length-$n$ heptagon code and any block of $k$ coordinates, with any distinguished letter fixed per coordinate (rotate it to zero). Let $A$ be the zero set in that block and $Y$ its [pivot observation](PIVOT.md). With $\Delta=n\log T-\log|C|$, conditioning on $A$ and deleting its forced zeros gives
$$
 \boxed{H(A\mid Y)\ \ge\ \gamma\,\mathbb E(k-|A|)+D(P_Y\Vert\mu_k)-\Delta.} \tag{5}
$$
Indeed each conditional code has $m=k-|A|$ path sites and $d=n-k$ exterior sites. The forced reports contribute $|A|\log T$ to conditional divergence. The divergence chain rule gives (5) exactly as in PIVOT. This uses **only the block reports**. If the choice of cliques also depends on observed exterior bits, simply charging the remaining exterior entropy after that choice by a conditional Bessel bound needs a new justification.

For $\Delta=o(k)$ the expected number of nonzeros is at least $k/4$ eventually. Otherwise the entropy of the block is at most $k(h(1/4)+\log(6)/4)$ by concavity, and each exact block leaves at most $T^{n-k}$ exterior words. This contradicts the size. Thus ambiguity is linear on every such block. If the zero set is decoded exactly, the same estimates give a strict loss of at least $\gamma k/4$ in log size. For the unrestricted case, even a conditional entropy of order $k$ is possible a priori. A matching upper estimate is missing.

The three-clique and two-clique costs are path-specific. The projection inequalities respect both pentagon controls. The proof introduces no new multiplicativity assertion on W32.3 or the Haemers graph. The unrestricted capacity corridor has not changed.
