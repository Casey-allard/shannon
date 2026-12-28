# Charging the center of each observed triple

[HISTORY](HISTORY.md) converts entropy to twos uniformly over all posteriors. That conversion forgets which sites can use the center of a triple. We preserve this event inside the observation test and use earlier guaranteed distances in later tests. The code, kernel, channels, pins and actual draws are unchanged.

## Four thresholds on the same tuple

For $i<j$ let $D_{ij}$ count coordinates at cyclic distance two. Require $D_{ij}\ge n\rho_i$ for every pair of an ordered tuple of codewords. Denote this event by $A$. In either row its weighted count has lower root at least $L_*(R)$, the discrete benchmark of [CLOSURE](CLOSURE.md).

| Rate | $\rho_1$ (4 pairs) | $\rho_2$ (3 pairs) | $\rho_3$ (2 pairs) | $\rho_4$ (1 pair) | Sum of ten thresholds |
|---|---:|---:|---:|---:|---:|
| $R\ge3.25$ | .02293 | .00806 | .00276 | .00101 | .12243 |
| $R=\vartheta(C_7)$, conditional on attainment | .02925 | .01315 | .00615 | .00336 | .17211 |

At theta the first seven pairs each clear 1%. A sum above 0.1 does not imply that every pair clears 1%. [SAVINGS](SAVINGS.md) gives an additional bound when one misses.

## A tangent for partial signs

In a context $(H,F,U)$ of HISTORY call a site full when its component has three letters. On such a site let $a,b$ be the two endpoint probabilities of the posterior, $s=a+b$, and $p=a/s$ when $s>0$. Write $h$ for binary entropy in nats and take $s h(p)=0$ at $s=0$. For $\lambda\ge3$ put
$$
 c=\lambda-\log2-\sqrt{\lambda(\lambda-2\log2)},\qquad d=e^{-1.95\lambda}.
$$
Then
$$
 s h(p)\le 2\lambda ab+c(1-s)+d. \tag{1}
$$

By symmetry take $0\le p\le1/2$. Maximize $s(h(p)+c)-2\lambda s^2p(1-p)$ over the unit interval in $s$. At $s=0$ the claim holds. At $s=1$, for $p\le.025$ use $2p(1-p)\ge1.95p$ and $h(p)-1.95\lambda p\le\log(1+e^{-1.95\lambda})\le d$. For $.025\le p\le.2$, $h(p)\le p(1-\log p)\le p(1+\log40)<4.8p\le 2\lambda p(1-p)$. From $.2$ to $1/2$ use $h(p)\le\log2<.32\lambda$.

An interior maximizer in $s$ gives $(h(p)+c)^2/(8\lambda p(1-p))$. On $0<p<1/2$ its derivative has the sign of
$$
 B(p)-c,\quad B(p)=\frac{2p(1-p)h'(p)}{1-2p}-h(p).
$$
Since $B'(p)=(h'(p)-2(1-2p))/(1-2p)^2>0$, it has no interior maximum there. At $p=1/2$ the value is $c$ by the quadratic for $c$. Boundaries where the optimum leaves the interior are covered by the endpoint cases. This proves (1).

## A bound on actual surprise

For the new pair $X,Y$ at any stage put $D=D(X,Y)$, let $T$ count the full sites and $C_0$ count those full sites where $Y$ uses the center. Write $J=-\log Q(Y\mid H,F,U)$ for actual posterior surprise. Then with probability tending to one,
$$
 J \le \lambda D+c C_0+d T+o(n). \tag{2}
$$

In each context encode words by cylinders on the full sites. An endpoint fixes its sign and a center allows either sign. Nonfull sites have only equal or adjacent letters. The cylinders are disjoint because words in the code must separate. Give a minus sign probability $(1-\epsilon)p+\epsilon/2$ independently at each site, with arbitrary $p$ if $s=0$. The cylinder weights sum to at most one, so by Markov on their ratio to posterior probability, surprise is at most negative log cylinder weight plus $o(n)$ with high probability.

The conditional mean of that negative log is at most $\sum s h(p)-n\log(1-\epsilon)$. Each site cost is bounded by $\log(2/\epsilon)$. Take $\epsilon=1/n$. The pin estimate in HISTORY and Pinsker give expected conditional variance of the per-site mean $O(n^{-1/4}\log^2(2n))$. The same concentration applies to $C_0/n$ and $D/n$, the latter using conditional independence of the two words. Their conditional means are $\sum(1-s)/n$ and $\sum 2ab/n$ on full sites. Thus (1) proves (2). Controlling sampled surprise matters in the joint test of SAVINGS.

## Backward recursion

For target stage $i$ use the $r,g$ tests of HISTORY through histories of length $i-1$. At the last node use
$$
 g_h(y,f)=-\log v_{hf}(y)-c\,\mathbf1_{\rm full\ center}(y,f)-d\,\mathbf1_{\rm full}(f).
$$
At each earlier node of length $k-1$ subtract $\mu_k\mathbf1_{\rm two}(x,y)$ in the **exponent on the right** of (3) of HISTORY, with $\mu_k\ge0$. This adds a credit $\mu_k D$ on applying that test, because the log likelihood of the hidden frame is bounded below by the left test score minus the modified exponent. Thus for $B=\min_x a_\emptyset(x)$, (2) and the posterior identity of HISTORY give
$$
 \lambda D/n \ \ge\ B+\sum_{k<i}\mu_k\rho_k-\log(7/R)-o(1)
 \tag{3}
$$
with high probability. At the last node use $F\mid H,Y$ and the actual $Y$ in both (2) and the score. Each earlier required distance holds with high probability by induction. Removing the penultimate word of any prefix leaves the preceding law, so the result for the newly drawn edge holds for every pair with the same earlier index. The joint likelihood bound and change of measure from HISTORY remain valid.

[history.py](../checks/history.py) verifies strict slack in (3) for the displayed thresholds. [endpoint_dual.txt](../checks/endpoint_dual.txt) uses the earlier row order for histories, with integer units $10^{-8}$. Each prices row gives $\lambda$ in ordinary units followed by the integer prices for earlier stages. Stage one has $r=0$. The general profile uses $\log(7/3.25)$ throughout. The second profile uses $\log(7/\vartheta)$. These are certified slopes and scores, with no claim of optimality.
