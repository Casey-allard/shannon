# Many supports with opposite decisions from a directed predictor

Fix $J$ of size $k$ in an $n$-letter heptagon code $C$. Reveal the exterior first and use a **uniform random order** on $J$. Independently choose a uniform directed separating pair $(a,b)$ at each marked site, among all 28 possibilities. Use the same order and pairs for all words.

At each history take the conditional law $q$ of this letter under the original uniform code law. Before seeing the pair, choose a **focus** $(f,d)$, $d=2$ or $3$, satisfying
$$
 q_f\ge0.001,\qquad q_{f+d},q_{f-d}\le0.01 q_f . \tag{1}
$$
Use a fixed tie rule based only on the index, current law and revealed history, abstaining only if none exists. It cannot inspect future order or any chord. Predict $a$ if $(a,\mathrm{dist}(a,b))=(f,d)$, and predict $b$ in all other cases. Call the first case active. The default can differ from the more probable endpoint. This is a single binary decision even at abstentions.

**Theorem.** Suppose $k\to\infty$ and $\Delta=n\log T-\log|C|=o(k)$. There exists an absolute $c>0$ such that except with probability $e^{-\Omega(k)}$ over order, prescription and uniform starting word $x$, at least $e^{ck}$ partners $y$ satisfy all the following conditions.

* Every separation is in $J$ and uses exactly the prescribed endpoints. The two histories give **opposite predictions at every separation**. In particular, precisely one history is active there.
* Each pair has at least $ck$ separations and at least $ck/\log(en/k)$ one-step differences anywhere. A one-step difference precedes the first separation.
* The sets of separating sites of any two selected partners differ in at least $ck$ positions.

For the first two conditions the maximum avoiding fraction also has exponentially small expectation. On a linear block both counts are linear. No orbit quota is imposed. In particular this does not assert the same result for [the original most-likely predictor](CHORD.md), a fixed order or all threes.

[Positive corrections](SUPPORTS.md) gained support counts by giving up opposite predictions. [G37](../phase3_audit/G37.md) excludes making every adjacent derivative nonpositive with the stated signed handle. [G38](../phase3_audit/G38.md) and the alternating triples defeat a blanket strengthening of cross contraction. We charge each word for its **expected** adjacent growth before applying a fixed-support comparison. A strong preference over both possible rivals of one orbit pays for this charge. Randomizing the order supplies such preferences even when the code has wide prefixes.

## 1. Enough useful histories

This part works on any separated code. When $j$ letters remain, condition on the current history, leaving a uniform fiber $F$ on those letters. Let $L_j=(\log|F|)/j$, let $\bar H_j$ be the mean entropy of its $j$ one-site marginals and put $D_j=\bar H_j-L_j\ge0$. As in the [terminal entropy argument](../../2026-12-27_move99-configuration-entropy/TERMINAL.md), the difference measures a cost of correlation. We need a pathwise bound.

Call a site good if the letters with marginal probability at least $10^{-6}$ form an independent set. At each bad site merge one adjacent pair of heavy letters. This simultaneous map is injective on the fiber, since coincidence would mean confusability in every coordinate. Each merge loses at least $2\cdot10^{-6}\log 2$ in marginal entropy by monotonicity of $(a+b)h(a/(a+b))$ in both arguments. By subadditivity, $D_j$ is at least this constant times the bad fraction. At a good site (1) is possible. With at most two heavy letters take the largest and an orbit containing no other heavy letter relative to it. With three, rotate them to $0,2,4$. If the middle mass is at least $0.001$, choose the middle and orbit three. Otherwise choose the larger outer mass and orbit two.

At the next step reveal the uniform remaining index $i$ and its letter $X_i$. For $j>1$,
$$
 L_{j-1}-L_j=\frac{-D_j+Z_j}{j-1},
 \qquad Z_j=\bar H_j+\log q_i(X_i).
$$
Conditional on the history $Z_j$ is centered, bounded above by $\log7$ and has uniformly bounded second moment since $\sum q\log^2 q\le28/e^2$. For any fixed $0<\rho<1$ the sum of $Z_j/(j-1)$ from $k$ down through $\lfloor\rho k\rfloor+1$ exceeds one with probability $e^{-\Omega_\rho(k)}$ at most. Indeed the moment generating function of $Z_j$ at $0\le s\le1$ is at most $e^{Cs^2}$ by the upper bound and Taylor's formula. Iterate at $s=\lambda k/(j-1)$ with sufficiently small fixed $\lambda>0$ depending on $\rho$ and use Markov. Thus outside this exception
$$
 \sum_{j>\lfloor\rho k\rfloor} D_j/(j-1)\le \log7+1.
$$
Choose $\rho$ so small that $(10^{-6}\log2)\log(1/\rho)>\log7+2$. Steps where fewer than half the sites are good cost at least $10^{-6}\log 2$ in $D_j$. The remaining steps therefore carry harmonic weight bounded below by a positive constant and number at least $\gamma k$ for some fixed $\gamma>0$. This extremely small constant is only for an asymptotic result.

For the realized letter give score $F_i=2g_d-m_d$ at the focus, $-(g_d+6)$ at either rival, and zero otherwise, including abstentions. Here $u,T,g_d,a_d$ are from [SUPPORTS](SUPPORTS.md) and $m_d=\max(0,a_d/u)$. Since $2g_d-m_d>0.35$ and $g_d<1$, conditional expectation given the index and history is at least $0.21 q_f$ when a focus exists. Thus the conditional expectation **before** the index choice is always nonnegative and at least $0.0001$ on the many steps just identified. The bounded martingale difference inequality gives
$$
 \sum_i F_i\ge\eta k \tag{2}
$$
for some fixed $\eta>0$ outside exponentially small probability over order and word.

## 2. Charge the adjacent entries

Use the dual vectors of [signed components](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md). Independently retain each site with probability $p=1/2$, or use $p=1$ for the unthinned conclusion. Keep the **original** order, conditional laws, decisions and scores. Use $v_l\otimes h$ at letter $l$, adding $\tau d_{ab}\otimes v_a$ at $a$ and $-\tau d_{ba}\otimes v_b$ at $b$ only on a retained, active occurrence. Multiply the entire local vector by
$$
 \exp[-p\tau C_i/(28\sqrt T)],\qquad
 C_i=\begin{cases}m_d&\text{focus letter},\\6&\text{rival},\\0&\text{otherwise}.\end{cases}
$$
Outside $J$ leave the vectors unchanged. The charge is determined by the word and order alone. Take small constant $\tau>0$ below. At a separation the unscaled inner product is zero unless the chord is prescribed, the site retained and the two predictions opposite. In that case its magnitude is $\tau/\sqrt T$.

Conditional on word and order, the expected log amplitude gain against the product handle relative to $T^{-n/2}$ is
$$
 \frac{p\tau}{28\sqrt T}\sum_i F_i+O(\tau^2 k).
$$
Indeed the focus earns the positive correction on two directed pairs, a rival incurs the negative correction on one. The increments are independent given the word and order and are uniformly $O(\tau)$. By (2) and Hoeffding, for some $h_*>0$ independent of sufficiently small $\tau$ and both choices of $p$, the expected fraction of words with amplitude below $T^{-n/2} e^{h_*\tau k}$ is exponentially small.

For adjacent letters the expected absolute local overlap after the charge is at most $u e^{K\tau^2}$, uniformly over **both** histories for an absolute constant $K$. To check the linear term from one endpoint $l$, divide by $u$ and express it in units $p\tau/(28\sqrt T)$. At the focus the sum over the two possible mates equals $a_d/u$. Indeed
$$
 \langle d_{l,l+d}+d_{l,l-d},v_{l+1}\rangle=a_d,
$$
and likewise on the other side by reflection. This follows also by summing the two endpoint contributions in the rotation average in SUPPORTS. At a rival the negative correction contributes at most $\sqrt{10}/u<6$. Thus the charge covers the positive part at each endpoint separately. Local adjacent entries stay positive for small $\tau$. At equal letters the linear part is zero before the charge by orthogonality, so the absolute bound is $e^{K\tau^2}$. These estimates use only a finite set of local choices. They hold even when the two histories are related.

## 3. Few separators cannot pay for the gain

Let $G$ be the Gram of the charged product vectors, $M=|C|$. For any fixed separating set $S\subseteq J$ of size $s$, first condition on the order and on the chords and retention bits on $S$. Nonzero entries for this set use the specified endpoints there. On the complement the expectation of the absolute product is bounded by $e^{K\tau^2 k}u^{\#\mathrm{ones}}$ by independence. The comparison matrix on the right without the exponential has norm at most one by [the opposite-fiber contraction](../phase3_audit/G37.md). The factors on $S$ are at most one in absolute value. Thus for sufficiently small fixed $\tau$ and then sufficiently small fixed $\delta>0$,
$$
 M^{-1}\mathbb E\!\!\sum_{\substack{x,y\in C\\ |\mathrm{Sep}(x,y)|\le\delta k}} |G_{xy}|
 \le e^{K\tau^2 k}\sum_{s\le\delta k}\binom ks
 \le e^{h_*\tau k/2}.
$$
Separations outside $J$ vanish. This is an absolute upper bound even for a subset chosen after seeing the prescription.

Collapse each retained chord and greedily color the resulting strings at Hamming radius $\lfloor\epsilon k/\log(en/k)\rfloor$ as in [CHORD](CHORD.md). For small enough fixed $\epsilon>0$ this costs at most $e^{h_*\tau k/4}$ colors. In one color a nonzero off-diagonal Gram entry must have more ones than the radius. Otherwise the collapsed strings agree, and at the first difference predictions agree, killing the entry.

Take a largest set avoiding the desired pairs with more than $\delta k$ separations and more ones than the radius, requiring all separators retained. Keep just high-amplitude words in its largest high-amplitude color class $U$. Projection onto the handle bounds its Gram sum divided by $M$ below by
$(|U|/M)^2 e^{2h_*\tau k-\Delta}$. Its absolute sum is covered by the few-separator estimate. Take expectations, apply Cauchy–Schwarz, restore the colors and add the low-amplitude fraction. The expected avoiding fraction is exponentially small. In particular a random word lacks a retained partner with exponentially small probability.

Finally use $p=1/2$. Except with exponentially small probability over order, prescription and word, the probability of a successful retention exceeds half. For such a word take a maximal family of qualified partners in the unthinned graph with pairwise support distances at least $\delta k/4$. Any surviving partner requires at least three quarters of one member's support to be retained. This costs at most $e^{-\delta k/8}$ per member by Hoeffding. There are at least $e^{\delta k/8}/2$ members. This proves the theorem.

## Scope

We can replace $0.01$ in (1) by any fixed smaller positive ratio by reducing the two probability thresholds in the heavy-letter argument. The constants then depend on that ratio. The result concerns different prefix histories, and imposes no requirement that the two conditional probabilities come from the same prefix. In particular one must not infer the existence of a rare letter at the active history from its occurrence in a partner with an inactive history.

The heptagon supplies **two** separating orbits. Even a two-letter independent set in the pentagon can meet the only orbit from both its letters. The selection argument does not transfer to the tight diagonal or keyed pentagon products. No complement inequality, multiplicative graph functional or change to the Haemers example is asserted. [Checks](../checks/focus.py) cover the scalar margins and finite local choices. Neither capacity endpoint changes.

## A version forcing different conditional laws

The disagreement of two focus decisions could just reflect a tie. In this version **every separation** must witness genuinely different conditional laws.

Draw two more independent uniform numbers per marked site, shared across histories. Use the first as threshold in $[0.001,0.002]$ for the focus mass and the second in $[0.005,0.01]$ for the odds ratio in (1). Take the first eligible focus in a fixed list. All preceding conclusions hold with this randomized rule, now with the following extra requirement on each selected partner. All its separating sites satisfy
$$
 \operatorname{TV}(q_i(x),q_i(y))\ge c ,
$$
where these are the two **original conditional next-letter distributions**, evaluated along the common order. The constant $c>0$ may decrease. The maximum avoiding fraction still has exponentially small expectation for the strengthened edge test.

First, every good site has an eligible focus even under the strictest thresholds. In the triple case if the middle mass is below $0.002$, the larger outer mass exceeds $0.49$, and $0.002/0.49<0.005$. Thus (2) and the adjacent and amplitude estimates apply uniformly conditional on all the thresholds, which are independent of the order, input, retention and chords.

Call a site fragile for $x$ if some conditional law within total variation $\xi$ of its current one could change the focus. This is a local test on the simplex. The mass threshold must be within $\xi$ of a candidate mass to change its mass test. If the two laws both pass the mass test, each of the two ratios differs by at most $(1000+10^6)\xi$, since both denominators are at least $0.001$. Thus the probability of fragility is at most $2\cdot10^{10}\xi$ by a union bound over the 14 candidates and their tests, using the threshold interval lengths. This bound already covers **all** alternative laws at once, by the distances to the thresholds. Given the word and order these events are independent across sites.

For both choices of retention probability let the expected avoiding fraction before this strengthening be at most $e^{-b k}$ for a common $b>0$ and all large $k$. This estimate is uniform conditional on the thresholds. Choose small $\alpha>0$ with $h(\alpha)+\alpha\log 7<b/2$, where $h$ is binary entropy in nats, then take $2\cdot10^{10}\xi<\alpha/2$. The expected fraction of words with more than $\alpha k$ fragile sites is exponentially small. Color every other word by its set of fragile sites and its letters there. This costs at most $e^{bk/2}$ colors. Within one color the words coincide on every fragile site, so every separation with opposite predictions must have variation exceeding $\xi$. Thus any set avoiding the strengthened edges, within one color, avoids the original edges. Sum the old bound over colors and restore the exceptional words. The strengthened avoiding fraction is still exponentially small in expectation. The retention proof applies without changing the laws, thresholds or colors.

Consequently, for a typical order there cannot be a subset of relative size $e^{-o(k)}$ whose conditional probability sequences all lie in one ball of radius $\delta\xi k/8$ under summed total variation. Its diameter would be too small for a single required pair. This concerns the distributions of the original code even when the subset is chosen after the order.

### A first-separation requirement on confusable histories

Fix the order and all choices for the strengthened graph without retention. For each word $x$ and site $i$, count its neighbors whose **first** separation from $x$ occurs at $i$. Except with exponentially small joint probability over the choices and $x$, at least $c'k$ different sites have counts above $e^{c'k}$ for some constant $c'>0$. Every such neighbor has a confusable prefix up to but excluding $i$, yet the two next-letter laws differ in total variation by at least $\xi$ there.

To see this, let $e^{-b' k}$ bound the expected maximum avoiding fraction in this graph. For each word failing the count assertion, record the set of sites with count above $e^{c'k}$ and its letters on this set. This costs at most $e^{(h(c')+c'\log7)k}$ colors. In a color the first separation cannot be at a recorded site, so the induced maximum degree is at most $ke^{c'k}$. Greedy thinning and summation bound the expected failing fraction by
$$
 (1+ke^{c'k})\exp[(h(c')+c'\log7-b')k].
$$
Take $c'$ small. This first-separation conclusion is more local than just requiring a large distance between whole sequences of predictions. It does not say that the neighbor prefixes have large probability mass or that the same pair is counted at different first sites.

### Transport of a positive fraction of the law

The count alone might reuse tiny exceptional groups. The avoiding estimate rules this out in aggregate. For typical choices, at a linear number of sites there is a symmetric coupling of uniform codewords $X,Y$ such that

* off the diagonal all mass uses strengthened edges with **first** separation at that site,
* the off-diagonal probability is bounded below by a constant,
* conditional on $X=x$ each individual off-diagonal destination has probability at most $e^{-a k}$ for a constant $a>0$.

In particular at each such site $H(Y\mid X)=\Omega(k)$. Projecting both words to the prefix **including** the next letter preserves the moved mass and the two marginals. The entropy estimate refers to full words.

Indeed by Markov assume the maximum avoiding fraction is at most $e^{-b'k/2}$. In each first-separation graph separately take a maximal edge set of maximum degree at most $D=\lceil e^{ak}\rceil$. Record at each word the sites where its degree reaches $D$. If at least half the words had at most $ak$ recorded sites, color those words by recorded sites and letters there. Inside any such color a common edge cannot first separate at a recorded site. At its first separation both ends are unsaturated, so the edge was selected by maximality. Hence the within-color degree is at most $kD$. Taking $a>0$ with $h(a)+a\log7+a<b'/2$ contradicts the avoiding bound for large $k$. Thus the total number of saturated incidences exceeds $akM/2$. At least $ak/4$ sites each have at least $aM/4$ saturated words. On each, move along each selected edge with probability $1/D$ and keep the remaining probability on the diagonal. The transition matrix is symmetric and stochastic. This proves all three assertions.

One can also look at the graph of the actual next-letter occurrences $(u,l)$ with their original masses. Join two if their prefixes are confusable, the letters form the prescribed chord, the decisions disagree and the next-letter laws are separated in total variation by at least $\xi$. The projection just constructed is a fractional matching with positive mass and vertex capacities given by the law, counting each unordered edge once at half the directed moved mass. This is a necessary condition on the same cuts as [FACTOR](FACTOR.md). No assertion is made that this coupling agrees with an optimizing Gram or that matching mass alone creates a positive log deficit.

## Why the marked cuts alone cannot prove a loss

The [correlated control in SPLIT](SPLIT.md#correlated-side-information-can-erase-the-gain) has zero loss on one cut. In fact a linear block of zero-loss cuts can pass even the strengthened test above.

Encode a uniform label $j$ by a seven-letter exterior. At the position for edge $(l,l+1)$ write 0 for $j=l$, 2 for $j=l+1$, and 1 otherwise. Append a marked copy of $j$ and repeat this eight-site code independently $k$ times. This is separated. Reveal all exterior sites first. Each unrevealed factor has prefix graph $\overline{C_7}$ on the labels. A revealed factor has edgeless graph. Each marked step has [log loss](TRANSPORT.md) $\log T-\log 7+\log(7/T)=0$ in every marked order by product additivity for independent factors. The full code has rate only $7^{1/8}$.

Choose distance two first in the focus tie list. Each conditional letter is deterministic. At every site prescribed a two where the starting label is a chord endpoint, it can switch to the other endpoint. All those switches have opposite decisions, variation one and four exterior ones per switch. The count of available switches is binomial with parameters $k,1/7$ under the joint law. Any subset is possible. On having at least $k/14$ switches, one can pack exponentially many sets at linear weight and mutual distance by greedy removal of small Hamming balls. For example discard weights below one quarter of the switch count and use balls of radius one eighth of that count.

For the avoiding estimate, partition the words into the cubes of possible switches by fixing the available sites and the other labels. A family avoiding pairs with at least $k/56$ switches has diameter less than $k/56$ within a cube. Fix one of its members and bound by the corresponding ball, an exponentially small fraction when the dimension is at least $k/14$. Average and add the small-cube tail. Hence the first-separation transport conclusion holds as well. The cost of this code is in the exterior. Any argument charging a positive deficit solely to the marked cuts from these transport requirements would fail on the example. One must account for the cost of producing the earlier histories or exploit an obligation in multiple orders.
