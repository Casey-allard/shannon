# Removing low-support Fourier modes in actual independent codes

Every sequence of independent heptagon codes can be replaced by another of the same limiting rate in which all projections on any prescribed sublinear number of coordinates are exactly uniform. The replacement can also have minimum Hamming distance greater than that number. The normalized additive energy is preserved exactly. This supplies a choice of codes for an asymptotic upper-bound argument, and gives a falsifier for a converse based on mandatory short differences or low-order marginals. The new codes need not maximize their finite powers or have constant composition.

## The construction

Let $I\subseteq\mathbb F_7^n$ be independent in $C_7^{\boxtimes n}$, with $M=|I|$. Let $b=b_n\ge1$ satisfy $b=o(n)$. For sufficiently large $n$ put

$$L=\sum_{s=0}^{b}\binom{2n+1}{s}6^s,\qquad
k=\left\lceil 2\log_7 L+\sqrt n\right\rceil,\qquad m=3k.$$

The binomial estimate $\log L=O(b\log(en/b)+\log n)=o(n)$ gives $k=o(n)$, hence $n+4k+1\le2n+1$. All random matrices below have independent uniform entries in $\mathbb F_7$. We use row vectors for words and keys.

First choose $B\in\mathbb F_7^{n\times k}$ such that all nonzero $x$ of weight at most $b$ have $\mathrm{wt}(xB)>b$. For fixed such $x$, $xB$ is uniform. A union bound gives failure probability at most $L^2/7^k=o(1)$. The embedding $\Phi(x)=(x,xB)$ makes every distinct pair of payloads in $\Phi(I)$ differ in more than $b$ coordinates and preserves strong-product independence.

Choose $G\in\mathbb F_7^{k\times(n+k)}$ and $H\in\mathbb F_7^{k\times3k}$ and form

$$J=\{(\Phi(w)+uG,\,uH):w\in I,\ u\in\mathbb F_7^k\}\subseteq\mathbb F_7^{n+4k}.$$

The following conditions hold simultaneously with positive probability.

1. Every set of at most $b$ columns of $K=[G\mid H]$ is independent. For each nonzero relation vector $y$ of weight at most $b$, $Ky$ is uniform in $\mathbb F_7^k$. The union bound is $L/7^k$.
2. Every $u\ne0$ has a header $uH$ with some coordinate outside $\{0,\pm1\}$. Since $uH$ is uniform in $\mathbb F_7^{3k}$, the failure probability is at most $7^k(3/7)^{3k}=(27/49)^k$.
3. Every $u\ne0$ has $\mathrm{wt}(uH)>b$. The failure probability is at most $L7^{-2k}$.

With different keys the headers enforce both independence and Hamming separation. With equal keys the shifted payloads enforce both. On any set of $s\le b$ coordinates the rank of the selected key columns is $s$. For each fixed $w$, therefore, every projected $s$-tuple occurs exactly $7^{k-s}$ times. All these marginals of $J$ are uniform.

For ordered additive energy $E(S)=|\{x+y=z+t:x,y,z,t\in S\}|$, the map on the ambient product $(w,u)\mapsto(\Phi(w)+uG,uH)$ is linear and injective since $H$ is injective on row keys. Consequently

$$|J|=7^k M,\qquad E(J)=7^{3k}E(I),\qquad
\frac{E(J)}{|J|^3}=\frac{E(I)}{M^3}.$$

Taking roots in the respective block lengths preserves limiting rate. The additive-energy exponent per coordinate changes by the factor $n/(n+4k)\to1$. This preserves a fixed asymptotic energy margin; it says less about a sharp finite-threshold test. The active-cone defect can grow, since $1+D_J=(1+D_I)\vartheta^{4k}/7^k$.

## Consequences for the signed quartic route

For $\xi$ on the payload and $\eta$ on the header the unnormalized Fourier transform is

$$\widehat{\mathbf1_J}(\xi,\eta)=7^k\widehat{\mathbf1_{\Phi(I)}}(\xi)\,
 \mathbf1_{\{G\xi+H\eta=0\}}.$$

Consequently every nonzero mode of weight at most $b$ contributes exactly zero to both signed terms $T_{\mathcal A^*}^{(3)}$ and $T_{\mathcal Z}^{(3)}$, irrespective of the centered cubic field. All events detectable as nonuniformity of these projections also disappear. The minimum-distance property removes every anchor pattern involving a pair whose differences are supported in at most $b$ places, including the [three-word motif](CYCLE3_ANCHORED_MOTIF.md). Thus a contradiction for a low-energy theta-rate family can be sought on these replacement codes using only larger supports. A theorem restricted to true finite maximizers requires an independent analysis.

There can still be a unit Fourier amplitude on a fully supported active frequency. To arrange this, append the parity symbol $\sum_i x_i$ to each word of $J$. Before choosing $K$, require all sets of at most $b$ columns of its augmented matrix $[K\mid K\mathbf1]$ to have full rank. For any candidate short relation $(y,c)\ne0$, the vector $y+c\mathbf1$ is nonzero. Otherwise $c\ne0$ would force $y$ to be nonzero in every original coordinate. Its failure probability is still $7^{-k}$ and there are at most $L$ such relations. The additional coordinate preserves all other properties by an injective linear embedding. Now $(1,\ldots,1,-1)$ has normalized indicator coefficient $1$, and each of its entries is in the theta-active alphabet $\{0,\pm1,\pm2\}$. This rules out a uniform per-mode amplitude bound from dispersion and energy alone. It does not estimate its product with the centered cubic field.

For the random linear mask itself, strength proportional to block length would cost a positive rate of key symbols. With dual distance $>b$, the dual code of $K$ packs disjoint Hamming balls of radius $\lfloor b/2\rfloor$. Thus $7^k$ is at least the volume of one such ball. At $b=\delta n$ this is exponential in $n$. The construction above only guarantees a negligible rate cost when $b=o(n)$.

The [finite checker](verify_cycle3_keyed_selection.py) starts with the bundled 10-word square code and uses three key symbols. Its 3,430 distinct words in 14 dimensions have Hamming distance at least three, all 91 two-coordinate marginals exactly uniform, and an active unit spike of weight 14. This finite example checks the mechanism; the rate statement follows from the asymptotic construction.
