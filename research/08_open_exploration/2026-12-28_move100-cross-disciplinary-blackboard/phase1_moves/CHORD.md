# Localized mixed partners with just one permitted chord per site

**Main result.** Take a separated code $C\subset\mathbb Z_7^n$ of size $M$, write $\Delta=n\log T-\log M$ and fix any set $J$ of $k\ge1$ coordinates. At each of these sites choose one of the seven unordered pairs $\{a,a+2\}$ independently and uniformly. Denote this common prescription by $P$. Fix any order with the exterior first. At a marked coordinate predict the more probable endpoint of its chord given the original word's preceding letters, resolving ties consistently. On $C$ join $x,y$ when

1. all separating positions are in $J$ and at every such site the two letters are **exactly the prescribed pair**,
2. at every separation the predictions at the two words are opposite, and
3. the total number of distance-one positions anywhere in the words is greater than
$$
 d=\left\lfloor\frac{10^{-7}k}{\log(en/k)}\right\rfloor.
$$

Call this graph $G_P$. Every edge has a two, has no three, and has a one. In particular, a distance one must precede the first separation. For uniform $X$ on $C$, independent of $P$, we obtain
$$
 \boxed{\quad
 \max\left\{\mathbb E_P\frac{\alpha(G_P)}M,\
 \mathbb E_{P,X}\frac1{1+\deg_{G_P}(X)}\right\}
 \le e^{-0.00009 k}+ e^{\Delta-0.000052 k}.
 \quad} \tag{1}
$$

Consequently if $\Delta\le10^{-5}k$, except for at most $3e^{-10^{-5}k}$ of prescriptions, all but at most $e^{-10^{-5}k}$ of words have at least $e^{10^{-5}k}-1$ such partners, and the maximum avoiding fraction is at most $e^{-10^{-5}k}$. In particular this holds eventually on every prescribed linear block of a theta-rate sequence. The number of ones is then linear. No claim of linearly many twos is made.

[Move 97](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) excludes cheap deletion when all chords are allowed. [Move 99](../../2026-12-27_move99-configuration-entropy/PARTNERS.md) gives much larger counts and controls the number of twos, leaving their endpoints free. Here we prescribe the endpoints and use a different premise from [assignment balance](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md). A word's earlier letters determine a sign for each pair. Along a pure chord pair the two signs cancel at the first difference. The entropy paid for predicting a letter then forces genuinely mixed contacts. This is a necessary condition near theta, not an upper improvement.

## 1. A predictor that works before any deletion

Expose the whole exterior, then the letters of $J$ in any fixed order. Let $q$ denote the conditional law of the next letter given the past in the **original** code. Score the more probable endpoint of the chosen chord $+1$, the other $-1$ and every other letter zero, resolving ties consistently. Write $S$ for the sum of the scores $s_i$.

Reveal the independent chord at the same step as its letter. Conditional on the past,
$$
 \mathbb E s_i=\tfrac17\sum_{a=0}^6 |q_a-q_{a+2}|
 \ge \frac{\log7-H(q)}{9}.
$$
Indeed, decompose $q$ into a mixture of uniform upper level sets. Variation is affine on that nested mixture and the entropy deficit is convex. A proper level set of size $l$ has at least two boundary edges, and $\max_{1\le l<7}(l/2)\log(7/l)=(3/2)\log(7/3)<9/7$.

Use $Z_i=\log(7q_{X_i})-9s_i$. It has conditional mean at most zero, is at most 11 and has conditional second moment at most 200. For the last bound use $\sum q_j\log^2 q_j\le28/e^2<4$, $\log7<2$, and $(a+b)^2\le2a^2+2b^2$ applied twice. If $\lambda=0.0009$, Taylor's formula gives
$$
 \mathbb E[e^{\lambda Z_i}\mid\text{past}]
 \le 1+100e^{11\lambda}\lambda^2\le e^{110\lambda^2}.
$$
Each nonempty exterior fiber is itself a $k$-letter code, so along **every** realized path $\prod q_{X_i}\ge T^{-k}$. Since $\log(7/T)>0.74$, $S<0.06k$ implies $\sum Z_i>0.20k$. Iteration and Markov give
$$
 \Pr_{P,X}(S<0.06k)\le\exp((110\lambda^2-0.20\lambda)k)\le e^{-0.00009 k}. \tag{2}
$$
This argument needs no uniformity of the prefix law on the inside coordinates.

## 2. Excluding avoidance at high score

Fix the prescription. Collapse the two selected letters at each marked site to one symbol and keep all other letters unchanged. Color the collapsed words so distinct strings within Hamming distance $d$ have different colors. Greedy coloring needs at most
$$
 \sum_{j=0}^d\binom nj6^j\le e^{0.000003 k}
$$
colors. For $d>0$ bound the sum by $(6en/d)^d$ using the binomial generating function. For $L=\log(en/k)\ge1$, substituting $10^{-7}k/L$ for $d$ gives a log bound of $10^{-7}k(1+(\log(6\cdot10^7)+\log L)/L)$. At $d=0$ use one color.

Take any independent set in $G_P$ consisting of words with $S\ge0.06k$ and restrict to one color. For each pair choose an exterior separation if possible, otherwise a separation not using its prescribed chord. If neither exists and some separating site has the same prediction at both words, assign it there. The scores cancel at the opposite endpoints. In the remaining case all separations use prescribed chords with opposite predictions. The pair has at most $d$ ones by independence. Its collapsed distance is at most $d$, so the collapsed words must coincide. Thus its original differences are **only** the designated flips. At the first difference the endpoints then have identical past and opposite scores, contradicting opposite predictions. Thus there is always an assignment with cancellation.

Here is the needed bound from [Move 99's cut formulation](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md#a-cut-formulation-independent-of-the-assignment). Set all corrections to zero except the prescribed chord at each marked site, where the score times $\tau=0.002$ is used at its endpoints. At every assigned separation the two corrections sum to zero. The local vectors from that proof therefore give mutually orthogonal whole-word vectors. At a scored occurrence the log of the squared handle gain relative to $1/T$ is at least
$$
 2\tau s_i\,g_2/\sqrt T - C_0\tau^2 s_i^2,
 \qquad g_2=2\cos(\pi/7)-1,\quad
 C_0=2+\frac1{1-\cos(\pi/5)/\cos(\pi/7)} .
$$
The handle perturbation has magnitude below $1/2$. Since $g_2/\sqrt T>0.43$ and $C_0<12$, each high-score word gains at least $0.0000552k$ in log weight. Bessel bounds the size in one color by $T^n e^{-0.0000552k}$. Summing colors gives at most $T^n e^{-0.000052k}$ high-score words in any avoiding set.

The reciprocal-degree sum over high-score vertices obeys this same bound by taking random priorities on the induced high-score graph and keeping local minima. Add the count of low-score words to either estimate and average using (2). This proves (1). Markov first bounds the expected fraction of words of degree below $e^{10^{-5}k}-1$ by $2e^{-0.000032k}$, then bounds the exceptional prescriptions. The claimed common exception bound follows by a union bound with the avoiding estimate.

## Choosing the orbit separately at each site

Prescribe arbitrarily a distance $d_i\in\{2,3\}$ at every marked site before choosing the random chords. Draw uniformly in each orbit. The same conclusion holds with $10^{-6}$ replacing $10^{-5}$ in the deficit, degree and probability assertions. In the graph definition and coloring use the selected orbit at that site. This includes prescriptions using **only threes**. The variation proof is identical because both steps generate seven-cycles. Use corrections $0.0009\,g_3/g_{d_i}$ times the signed score, where $g_3=(1-g_2)2\cos(\pi/7)$. All coefficients are at most $0.0009$, and the linear gain has a common multiplier. Since $g_3/\sqrt T>0.19$, the high-score gain exceeds $0.0000108 k$ before coloring and $0.000007 k$ afterwards. Thus replace $0.000052$ in (1) by $0.000007$ and apply Markov as before. There is no assertion that both distances must occur in one pair.

## Limits

The explicit constants are conservative. The hypothesis is much closer to $T$ than the current lower constructions. The theorem fixes $J$ before drawing $P$ and does not assert simultaneity over all blocks or success for every prescription. Large degree need not mean many distinct sets of separating coordinates. In particular the counting argument has no upper bound on partners attributable to a single two-step change.

For the pentagon the variation step works because $\max_l(l/2)\log(5/l)<1$, the complementary overlap is $2\cos(\pi/5)-1>0$ and the two separated columns have positive definite Gram. The argument therefore applies with adjusted constants, including to the nonlinear keyed pentagon. On the diagonal a flip at the later of the two sites changes the earlier letter by one and the two conditional predictions are opposite. There is no change to a multiplicative spectrum point or to the Haemers example.

## Simultaneous robustness to removing separation sites

For a fixed $P$ and word $x$ each counted partner has a support, the nonempty set of positions where it separates from $x$. For $D\subseteq J$ keep only edges with support disjoint from $D$, obtaining $G_{P,D}$. **Keep the original order and predictor**. If $\Delta\le10^{-6}k$, for either version of the theorem, except with probability $e^{-\Omega(k)}$ over $(P,X)$,
$$
 \min_{|D|\le 10^{-8}k}\deg_{G_{P,D}}(X)\ \ge\ e^{10^{-6}k}-1 .
$$
Thus the removed sites may depend on both the word and the prescription. This gives a linear lower bound on the minimum number of coordinates meeting all the supports, even after discarding fewer than $e^{10^{-6}k}-1$ partners.

Indeed fix $D$, assign separations there first and set those corrections to zero. In the high-score proof the total linear term drops by at most $2(0.002)|D|$ and the quadratic bound is unchanged. The same collapse coloring still works for the remaining pairs. The loss in the exponent is below $10^{-9}k$. The number of removal sets is at most $\exp(3\cdot10^{-7}k)$ by the binomial bound. Markov on the reciprocal degree using the weaker $0.000007$ estimate, followed by the union bound, proves the assertion.

In particular for every fixed $r$, either there are at least $e^{10^{-6}k}-1$ partners using more than $r$ separating sites, or a maximal disjoint family of supports of size at most $r$ has more than $10^{-8}k/r$ members. Otherwise its union would remove all small supports. This does not force exponentially many different supports.
