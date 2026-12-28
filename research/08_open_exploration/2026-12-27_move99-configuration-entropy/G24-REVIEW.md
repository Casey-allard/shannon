# G24 · A hidden block defeats every low-cost selector

[Gemini's assignment](G24.md) led to the count construction below. This version simplifies the backgrounds, uses the checked [G23 guards](G23-REVIEW.md) and replaces the selector proof. Conditioning only on one row does not control predictors reading other rows, and a subblock with one endpoint cannot have endpoints showing both bit values. We handle these issues by coloring dependencies and comparing two conditional draws of the selector.

**B84.** There are uniform separated codes passing all five distribution tests in G24 on which **every** predictor allowed by [SELECTORS (1)](SELECTORS.md) has vanishing average absolute covariance with the flags. Thus the selector conclusion of that note can hold even without small loss. Unlike [B83](G23-REVIEW.md), reading the entire body here costs a diverging number of endpoints per flag. The construction itself pays linear loss in exterior length.

## Construction

Use $k$ independent identical rows. In one row choose a uniform path letter and hence uniform reflected class $C$. Choose one special block uniformly among $M$ blocks, each with three subblocks of even length $m$. Take $M\to\infty$, $M/m\to0$, $t=m/2$. A subblock entry $(a,b)$ means $a$ zeros, $b$ endpoints (letter 1 suffices), and $m-a-b$ interiors. Place uniformly at random. Draw interior letters independently with the symmetric G23 distribution rounded to denominator $m$. Make all randomizations independent unless specified.

With $w_1,w_2,w_3$ the report counts in a block, it fires when
$$
 w_1=t,\qquad w_2\ge t,\qquad w_3\ge t.
$$
$F$ is the OR of the block tests. Let $D=(t+\xi,0)$ with fresh $\xi$ Bernoulli of parameter $u/(2-u)$ rounded within $1/m$ to denominator $m$.

| Block | First | Second | Third |
|---|---|---|---|
| Special, class 1 | $(t,0)$ | $D$ | $D$ |
| Special, class 2 | $(t,2)$ | $D$ | $D$ |
| Special, class 3 | $(t,0)$ | $(t-1,2)$ | $(t-1,2)$ |
| Background A | $(t+1,1)$ | $(t,1)$ | $(t,1)$ |
| Background B | $(t,1)$ | $(t-2,1)$ | $(t-1,2)$ |

Each background independently uses A with probability half, otherwise B with a fair possible swap of its last two entries. No background can fire. At each fixed word the special test succeeds with probability exactly $\pi_C$ of [PRODUCT_FLAGS](PRODUCT_FLAGS.md), since only endpoint reports fluctuate. Write $H_i$ for the set of at most four special endpoints in row $i$. It is empty in class 1.

All input randomizations are rational. Realize them with a uniform labeled list of size $N$ per row. Use dummy draws so each subblock consumes a permutation of $m$ positions and $m+1$ independent uniform indices in $[m]$, besides finite mode choices and the path letter and special location. Thus $\log N=\Theta(Mm\log m)$. Apply the G23 guard construction per row to these labels with $L=\lceil\log N/\log1.08\rceil$ and equal bin sizes $(1-o(1))1.6^L$ up to rounding. The guards separate the labeled draws and identify the latent choices from $X$. They have deterministic silent reports and give exponentially small conditional mark divergence from the reference given any label. Taking products preserves separation and uniformity.

## Verification

The conditional flag law and marginal flag law are exact. On success the unique firing block has the same count law in all classes up to rounding. In class 3 the excess above $t$ conditional on passing each of the last two tests is Bernoulli with probability $u^2/(2u-u^2)$. Positions given counts are uniform. Thus on success the class information beyond the flag is $O(m^{-2})$.

On failure let $Q$ be the background report law. For either possible class the special report law on failure has likelihood ratio bounded by a fixed constant against $Q$. Indeed A covers every failed class 2 triple, and the two B orientations cover every failed class 3 triple, with each requisite count probability bounded below. Within counts both laws are uniform. Inserting the special law uniformly in one of $M$ positions averages $M$ iid bounded mean-one ratios under $Q^{\otimes M}$. The chi-squared divergence is $O(1/M)$. Hence $I(C;U\mid F)=o(1)$ per row and, since $(C,F)$ is exact, the required posterior divergence follows.

Condition on reports, types and counts but average over the randomized interior letters. At each subblock at most two uniformly located silences are endpoints, forcing zero marks. The other silences have independent mark probability $u+O(1/m)$ by G23. Against the rounded product on the silences the likelihood second moment equals $\mathbb E(1-p)^{-|A\cap A'|}$ for rounded mark probability $p$ and two independent copies of the exceptional subset. This is $1+O(1/m)$ since there are $m/2+O(1)$ silences. Changing the reference to $u$ costs $O(1/m)$ more by expanding the expected log ratio on ordinary and exceptional sites separately. Add guard divergence by conditioning on the full label for that term. The per-row cost is $O(M/m)+o(1)$, even retaining $C$ in the conditioning.

Finally, even revealing the special index, its three subblocks hide $(C,F)$ from the marks alone. Given the counts and endpoint outcomes the marked positions in each subblock are exchangeable with count $\mathrm{Bin}(m/2+O(1),p)$. Changing the number of trials by one changes variation by $O(m^{-1/2})$ by unimodality and the binomial maximal atom bound (or Stirling). Other blocks are independent of the pair given the index. The guards add vanishing variation by their conditional divergence. Entropy continuity on the fixed pair alphabet gives $I(C,F;V)=o(1)$ per row. This argument needs no reverse absolute continuity between binomials of different sizes.

The guard contribution per row to $g$ is $L\log(T-1)-\log(\text{bin size})-\log N$ when charging all word entropy there. All remaining terms are $O(Mm)$ by the output alphabet size. Hence
$$
 g=kL\log((T-1)/(1.08\cdot1.6))+O(kMm)=\Theta(kL).
$$
Even redesigning guards while preserving the body law leaves an $\Omega(kMm)$ charge by [JOINT_TILT](JOINT_TILT.md). Each body site is nonzero with probability near half but is an endpoint with probability $O(1/m)$, far below one third conditional on nonzero.

## Why no selector works

Take any $J$ with $H(J\mid U)+H(J\mid X)=o(k)$ and any input sets $A_i(J)$ with $O(k)$ total expected endpoint occurrences. Allow arbitrary bounded scores $g_i(J,U_{A_i(J)})$ of magnitude at most one, including cross-row queries. We average over a uniform row $i$.

**Two transfers.** For a bounded statistic of $J$ and the data of row $i$, redraw $J$ independently given $U$, or independently given $X$, with $o(1)$ change in the average. Indeed given $U$ the word rows are independent so $\sum_i I(X_i;J\mid U)\le H(J\mid U)$, where $X_i$ here denotes the full row. Likewise $\sum_i I(U_i;J\mid X)\le H(J\mid X)$. Apply Pinsker in each case. Fixed signs per row are permitted.

**Fraction queried.** Within each background subblock of the target row count queried positions sharing their observed bit value with at least one endpoint there. Divide by $m$, sum and divide by $M$. This statistic is bounded by three. With $J$ redrawn given $U$, condition also on the types, letter counts and endpoint report counts. Placements within each bit value are exchangeable, so each counted position has probability at least $1/m$ of being an endpoint. Thus the expected statistic is bounded by the expected number of queried background endpoints divided by $M$. The latter normalized count is bounded by six, so both expectations transfer back and the statistic has mean $O(1/M)+o(1)$. Now redraw $J$ given $X$. Each queried background position shares its bit with some endpoint with probability at least $1-u$, since every background subblock has an endpoint. This proves that the expected fraction of the target body queried tends to zero, counting also the one special block at cost $1/M$. This fraction depends only on $J$ and $i$.

**Missing the active endpoints.** On failure and with $J$ redrawn given $U$, the posterior special index probabilities are $O(1/M)$ except on an event of probability $o(1)$. Indeed the normalized likelihoods above have bounded numerators and their mean tends to one under the background product by variance, hence also under the failure law by the chi-squared estimate. Given the index and reports, a coordinate there has probability $O(1/m)$ of being a special endpoint by uniform placement within bit values. Thus the probability of hitting $H_i$ and seeing failure is $o(1)$ by the fraction estimate. Transfer this bounded event back and then to the redraw given $X$. There a hit requires class 2 or 3 and is independent of the flag given $X$, with conditional failure probability at least $1-\pi_3>0$ for these classes. Transferring back proves $\Pr(A_i(J)\cap H_i\ne\varnothing)=o(1)$.

**Cross-row dependence.** To bound $\mathbb E[(F_i-\pi_{C_i})g_i]$, discard hits and rows querying more than $R$ endpoints, at cost $o(1)+O(1/R)$. Fix $X,J$. Among remaining rows draw an edge from $i$ to $j$ when $A_i$ meets $H_j$. There are no loops and outdegree is at most $R$. Every induced subgraph has average undirected degree at most $2R$, so successive deletion and reverse greedy coloring give at most $2R+1$ colors.

For one color reveal the reports outside the union of its $H_i$. All its scores are then known. Under fresh product reports each flag in the color still has mean $\pi_{C_i}$. Under the actual conditional law the sum of the marginal divergences on these disjoint $H_i$, averaged over the revealed data, is at most $D(P_{U\mid X,J}\Vert P_{U\mid X})$ at the fixed $X,J$ by the chain rule and the product reference. This holds even for this data-dependent coloring since all sets were fixed before revealing the remaining reports. Average and sum over colors. Pinsker and Cauchy–Schwarz bound the retained mean residual by $O(\sqrt{(2R+1)H(J\mid X)/k})$. Send $k$ and then $R$ to infinity.

Finally, the posterior law and $H(J\mid U)=o(k)$ give in mean absolute error
$$
 \mathbb E[\pi_{C_i}\mid U,J]=\rho+\lambda(F_i-\rho)+o_{L^1}(1),
 \qquad \lambda=\frac{\mathrm{Var}(\pi_C)}{\rho(1-\rho)}<1.
$$
This follows by the divergence chain rule with the reference class product and Bayes' rule on the one-site pair. Hence the residual above equals $(1-\lambda)\mathbb E[(F_i-\rho)g_i]+o(1)$. Align each row's sign to get vanishing **average absolute** covariance.

## A restriction on the opposite extreme

Gemini also pointed out that many independent rare firings cannot replace the one special block. For exact ORs of disjoint tests within a row, suppose the maximum conditional firing probability at a fixed word tends to zero in probability in both interior classes. Write $p_b$ for those probabilities. The first conditional law gives $\prod(1-p_b)\to1-\pi_c$ there, so $\sum p_b/(1-p_b)\to-\log(1-\pi_c)$. The chance of exactly one firing given success and class tends to
$$
 -(1-\pi_c)\log(1-\pi_c)/\pi_c .
$$
Indeed multiply the sum by the no-fire probability before averaging, which gives a bounded quantity. The two distinct limits contradict the second conditional law, since the count is observable from reports. This applies to the actual corrected laws as well, by the vanishing mean error and positive class frequencies. It leaves open concentrated firings whose location is hard to recover on failure.
