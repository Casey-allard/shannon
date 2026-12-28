# Two neighbors of the same exterior

[FOCUS](FOCUS.md) allows many switches individually. The computer science review suggested testing two from one center, keeping their shared randomness. This gives a constraint on any conditionally iid pair with a common confusable center, even without a proposed product transition.

## Information that has to survive

Let $Y,Z$ be conditionally iid codewords given a latent variable. Suppose that, given this variable, their $m$ exterior letters each lie in a specified three-letter path per site. There are $k$ remaining letters. Then
$$
 H(Z\mid Y)\le k\log T+\tfrac32m\log2,\qquad
 I(Y;Z)\ge m(\log T-\tfrac32\log2)-[(m+k)\log T-H(Z)] .
$$
In particular the neighbors must share at least $0.159m-o(m)$ nats when the entropy deficit is $o(m)$.

Each exterior site has probability at most $1/2$ of distance two, since the two endpoint masses $a,b$ contribute $2ab$. For fixed $Y$ all reachable $Z$ at a site lie in the five-letter path centered at the corresponding letter of $Y$. Choose uniformly one of its four edges, independently per site. Each simultaneous choice covers only words with pairwise confusable exteriors, hence at most $T^k$ by separation of the remaining words. The coverage weight $w_Y(Z)$ is a product with factors $1/4$ at distance two and $1/2$ otherwise. Its sum over reachable words is at most $T^k$. Compare the conditional law with the normalized weights by Gibbs' inequality and average to get the claim.

## A direct check at the critical ratio

Label an arbitrary code injectively by a subset of the $7^k$ possible strings. Draw a uniform label $X$ from **all** strings and move by $K_0^{\otimes k}$ of [PRESSURE](PRESSURE.md). Count success if both labels exist and their exteriors are confusable. If $m/k\le0.6227$ and $k>0$, the success probability $p$ is at most $e^{-10^{-6}k}$. For a full labeling this covers the critical ratio $\log7/\log T-1=0.6225898\ldots$. The spectral bound gives stronger decay there. This argument tests the information mechanism independently.

Write $a$ for the first row of $K_0$ and $d=(0,0,.08,.06,-.06,-.08,0)$. Give each site an independent fair sign. Conditional on $X$ and the signs, draw two independent labels $Y,Z$ with independent increments using the same laws $a\pm d$ from $X$. Each single transition has the desired law. Let $E$ be success for both. Jensen gives $\Pr(E)\ge p^2$. Given the latent variables and success, the neighbors remain iid with their exteriors in the required paths. The information estimate applies to the conditional distribution because surviving labels and codewords are in bijection.

Before conditioning, $Y$ is uniform and independent of $Z-Y$, which has product law with one-site probabilities
$$
 r_j=\sum_i(a_i a_{i+j}+d_i d_{i+j}).
$$
Thus $U=-\sum_j\log r_{Z_j-Y_j}$ has mean $kH(r)$ and is a sum of independent terms of range below 1.3. Write $D=2\log(1/p)$. The relative entropy of the conditioned pair from the original pair is at most $D$ by data processing. Apply the variational inequality to $-\lambda(U-kH(r))$ and Hoeffding's bound, then subtract at most $D$ for the conditional relative entropy by the chain rule. This gives
$$
 H(Z\mid Y,E)\ge kH(r)-(1+1/\lambda)D-\lambda k(1.3)^2/8 .
$$
With $\lambda=.003$ and $p\ge e^{-10^{-6}k}$ the loss is below $.001303k$. Yet $H(r)-\log T-.6227(3/2)\log2>.00145$. This contradicts the cover. Using $d=0$ misses even at the critical ratio. [Rational checks](../checks/pressure.py) verify both margins. If starting uniformly on the occupied labels instead, divide the success bound by their density.

The universal information bound needs conditional independence within each path. The [first-separation transport](FOCUS.md) can be sampled twice that way. It supplies no upper estimate on the mutual information of the two outputs. For instance a shared untouched part of the word can carry extensive information.
