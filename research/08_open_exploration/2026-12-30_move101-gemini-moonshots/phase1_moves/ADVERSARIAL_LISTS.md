# Block-Test List-Size Tradeoff on Finite Separated Codes

## Setup and Statement

Fix $q \in \{5, 7\}$ and $m = 3$, and set $D = q/m$. Let $\Theta = \Theta(C_q)$ and $T = \vartheta(C_q)$ denote the Shannon capacity and Lovász theta number of the cycle $C_q$, and let $\alpha_k = \alpha(C_q^{\boxtimes k})$ be the maximum size of a separated code in $\mathbb{Z}_q^k$. By Fekete's lemma, $\lim_{k\to\infty} \alpha_k^{1/k} = \Theta$. We use only the elementary bounds $\alpha_1(C_7) = 3 \le \Theta(C_7) \le T(C_7) < 7$ and $\alpha_2(C_5)^{1/2} = \sqrt{5} \le \Theta(C_5) \le T(C_5) = \sqrt{5}$, so $D < \Theta \le T < q$ in both cases.

Define the critical split $\lambda = \log_m(T/D) \in (0, 1)$, so $q^\lambda D^{1-\lambda} = D m^\lambda = T$. For each $n \ge 1$, set $\ell = \lfloor \lambda n \rfloor$, $t = n - \ell$, and $b = \lfloor \sqrt{n} \rfloor$. Partition the $t$ prefix coordinates into $s = \lfloor t/b \rfloor$ full blocks of length $b$ and a possible shorter last block of length $r_0 = t - sb \in \{0, \dots, b-1\}$.

A prefix block test $S = S_1 \times \dots \times S_s \times S_{\mathrm{last}} \subset \mathbb{Z}_q^t$ consists of arbitrary subsets $S_r \subset \mathbb{Z}_q^b$ of size $m^b$ for $1 \le r \le s$, together with an arbitrary subset $S_{\mathrm{last}} \subset \mathbb{Z}_q^{r_0}$ of size $m^{r_0}$ when $r_0 > 0$. For fixed $L \ge 1$ and $\eta \ge 0$, an adversary prescribes before the code is chosen a family $\mathcal{A}$ of at most $Q_n(\eta) = q^\ell D^t e^{\eta n + o(n)}$ pairs $(S, y)$ with $S$ a prefix block test and $y \in \mathbb{Z}_q^\ell$, where the $e^{o(n)}$ term allows any subexponential budget multiplier including at $\eta = 0$. Define
$$
V_n(L, \eta) = \min_{\mathcal{A}} \max\Big\{ |C| \ \Big|\ C \subset \mathbb{Z}_q^n \text{ separated},\ |C \cap (S \times \{y\})| \le L \text{ for all } (S, y) \in \mathcal{A} \Big\}.
$$

**Theorem.** For every fixed integer $L \ge 1$, every real $\eta \ge 0$, and any subexponential budget multiplier $e^{o(n)}$ (including $\eta = 0$),
$$
\lim_{n\to\infty} V_n(L, \eta)^{1/n} = \min\!\Big(\Theta,\ \max\big(q^\lambda,\ T e^{-\eta/L}\big)\Big).
$$

---

## Elementary Lemmas

### Occupancy Moment Bound

**Lemma 1.** Let $Z_1, \dots, Z_N$ be independent Bernoulli random variables with $p_i = \mathbb{E}[Z_i]$, let $X = \sum_{i=1}^N Z_i$, and let $\mu = \mathbb{E}[X]$. For every integer $k \ge 1$,
$$
\mathbb{E}\!\left[\binom{X}{k}\right] \le \frac{\mu^k}{k!}.
$$

*Proof.* Writing $\binom{X}{k} = \sum_{1 \le i_1 < \dots < i_k \le N} Z_{i_1} \cdots Z_{i_k}$ and taking expectations by independence gives
$$
\mathbb{E}\!\left[\binom{X}{k}\right] = \sum_{1 \le i_1 < \dots < i_k \le N} p_{i_1} \cdots p_{i_k} \le \frac{1}{k!} \left(\sum_{i=1}^N p_i\right)^k = \frac{\mu^k}{k!}. \quad \square
$$

### Block $k$-Subset Covering

**Lemma 2.** Fix integers $k \ge 1$ and $2k \le M_0 \le N$. For any set $U$ of size $N$, there exists a family $\mathcal{F}(U)$ of $M_0$-subsets of $U$ covering every $k$-subset of $U$ with
$$
|\mathcal{F}(U)| \le \left\lceil \left(\frac{N}{M_0 - k}\right)^k (k \log N + 1) \right\rceil.
$$

*Proof.* A uniform $M_0$-subset of $U$ contains a fixed $k$-subset with probability $p = \prod_{i=0}^{k-1} \frac{M_0 - i}{N - i} \ge ((M_0 - k)/N)^k$. Drawing $G = \lceil p^{-1}(k \log N + 1) \rceil$ independent uniform $M_0$-subsets leaves the expected number of uncovered $k$-subsets at most $N^k e^{-pG} \le e^{-1} < 1$, so a covering family of size $G$ exists. $\square$

### Random Prefix Tree Moment Bound

**Lemma 3.** Fix an attainable rate $R \in (D, \Theta)$ realized by a separated base code $B_0 \subset \mathbb{Z}_q^d$ of size $R^d$, and fix an integer $k \ge 1$. For all sufficiently large $n$, there is a random separated prefix code $A \subset \mathbb{Z}_q^t$ of deterministic size $|A| = R^t e^{-O(\sqrt{n})}$ such that for every fixed prefix block test $S$,
$$
\mathbb{E}\big[|A \cap S|^k\big] \le \big(|A| D^{-t}\big)^k e^{O(\sqrt{n})}.
$$

*Proof.* Form a separated block code $B_1 \subset \mathbb{Z}_q^b$ as the $\lfloor b/d \rfloor$-fold Cartesian product of $B_0$ padded with zeros, so $B = |B_1| = R^b e^{-O(1)}$ and $B D^{-b} \ge 1$ for large $n$. Build a random depth-$s$ tree over $\mathbb{Z}_q^b$ by assigning each node $v$ at depth $r - 1$ ($1 \le r \le s$) an independent uniform shift $U_v \in \mathbb{Z}_q^b$ and branching to $B_1 + U_v$. Pad the final $r_0 < b$ coordinates of every leaf with zeros to obtain $A \subset \mathbb{Z}_q^t$. Distinct leaves share a parent at their first differing block, so $A$ is separated and $|A| = B^s = R^t e^{-O(\sqrt{n})}$.

Fix a prefix block test $S = S_1 \times \dots \times S_s \times S_{\mathrm{last}}$. Ignoring the pad can only increase the count, so $|A \cap S|^k$ is at most the number of ordered $k$-tuples of root-to-leaf paths $(P_1, \dots, P_k)$ with repetitions allowed whose leaves all lie in $S_1 \times \dots \times S_s$. Group these $k$-tuples by their branching history $(\pi_0, \dots, \pi_s)$, where $\pi_r$ is the partition of $\{1, \dots, k\}$ by path equality through depth $r$. Since $\pi_r$ refines $\pi_{r-1}$, there are at most $k - 1$ split levels where $|\pi_r| > |\pi_{r-1}|$. Choosing the split levels and refinements yields at most $(s+1)^k k^{k^2} = e^{o(n)}$ histories.

Condition level by level for a fixed history. At a nonsplit level $r$ with $j = |\pi_{r-1}| \le k$ distinct parents, independence across parents gives an expected factor $(B D^{-b})^j \le (B D^{-b})^k$ since $B D^{-b} \ge 1$. At each of the at most $k - 1$ split levels, the number of child tuples is at most $B^{|\pi_r|} \le B^k = (B D^{-b})^k D^{bk}$, losing at most $D^{bk}$. Multiplying over $s$ levels, converting $D^{-sb}$ to $D^{-t} D^{r_0}$ at a further loss of $D^{r_0 k} \le D^{bk}$ on the short pad, and summing over the $e^{o(n)}$ histories gives
$$
\mathbb{E}\big[|A \cap S|^k\big] \le e^{o(n)} (B D^{-b})^{sk} D^{(k-1)bk} = \big(|A| D^{-t}\big)^k D^{r_0 k + (k-1)bk} e^{o(n)} = \big(|A| D^{-t}\big)^k e^{O(\sqrt{n})}. \quad \square
$$

---

## Lower Bound

### Floor $q^\lambda$ via Suffix $3$-Coloring

We have $\lambda<1/3$ by the [interval check](../checks/list_crossing.py) for seven and $(3/\sqrt5)^3<3$ for five. Hence $3^\ell\le 2^t$ since $3<2^2$. Because $C_q$ is properly $3$-colorable, taking the $\ell$-fold product yields a proper $3^\ell$-coloring of $C_q^{\boxtimes \ell}$. Injectively mapping the $3^\ell$ colors into the separated prefix code $\{0, 2\}^t \subset \mathbb{Z}_q^t$ of size $2^t$ produces a separated code $C = \{(\tau(y), y) \mid y \in \mathbb{Z}_q^\ell\}$ of size $q^\ell$ with $|C \cap (S \times \{y\})| \le 1 \le L$ for every $(S, y)$. Thus $\liminf_{n\to\infty} V_n(L, \eta)^{1/n} \ge q^\lambda$.

### Rate $\min(\Theta, T e^{-\eta/L})$ via Averaged Moments and Deletion

If $T e^{-\eta/L}\le q^\lambda$, the floor suffices. Otherwise fix any target rate $q^\lambda < R_{\mathrm{tar}} < \min(\Theta, T e^{-\eta/L})$ and choose an attainable rate $R \in (\max(D, R_{\mathrm{tar}}), \Theta)$. Let $A \subset \mathbb{Z}_q^t$ be the random prefix tree from Lemma 3 with $k = L + 1$, and let $E \subset \mathbb{Z}_q^\ell$ be a separated suffix code of size $R^\ell e^{-o(n)}$. Given $A$, draw independent uniform shifts $U_x \in \mathbb{Z}_q^\ell$ for $x \in A$ to form $C_0 = \{(x, y) \mid x \in A,\ y \in E + U_x\}$ of size $R^n e^{-o(n)}$. Set $M = \lfloor R_{\mathrm{tar}}^n \rfloor$ and thin $C_0$ to $C_1$ by retaining each word independently with probability $p_{\mathrm{keep}} = M/|C_0|$.

No simultaneous control over all $S$ is needed. Fix any adversary family $\mathcal{A}$ with $|\mathcal{A}| \le q^\ell D^t e^{\eta n + o(n)}$ and any $(S, y) \in \mathcal{A}$. Conditioned on $A$, the hit count $N_1(S, y)$ is a sum of $|A \cap S|$ independent Bernoulli indicators of mean $M q^{-\ell}/|A|$. Applying Lemma 1 conditionally and then taking expectation over $A$ via Lemma 3 (matching the [tuple estimate](TUPLE_LISTS.md)) yields
$$
\mathbb{E}\!\left[\binom{N_1(S, y)}{k}\right] \le \frac{1}{k!} \left(\frac{M q^{-\ell}}{|A|}\right)^k \mathbb{E}\big[|A \cap S|^k\big] \le \left(M D^{-t} q^{-\ell}\right)^{L+1} e^{O(\sqrt{n})}.
$$
Summing over $\mathcal{A}$ and using $q^\ell D^t = T^n e^{o(n)}$ gives
$$
\sum_{(S, y) \in \mathcal{A}} \mathbb{E}\!\left[\binom{N_1(S, y)}{k}\right] \le M \left(\frac{R_{\mathrm{tar}}}{T e^{-\eta/L}}\right)^{Ln} e^{o(n)} = o(M),
$$
which holds for any subexponential budget multiplier including at $\eta = 0$. Deleting one word from each bad $k$-tuple leaves a separated code $C \subset C_1$ with expected size at least $3M/4$ for large $n$. Letting $R_{\mathrm{tar}} \uparrow \min(\Theta, T e^{-\eta/L})$ and combining with the $q^\lambda$ floor establishes the lower bound.

---

## Upper Bound

Every separated code satisfies $|C| \le \alpha_n$, so $\limsup_{n\to\infty} V_n(L, \eta)^{1/n} \le \Theta$. When $\eta = 0$ we have $T e^{-0/L} = T \ge \Theta$, so this upper bound is already sharp.

Now assume $\eta > 0$, set $h_* = \min\big(q,\ m e^{\eta/(L(1-\lambda))}\big) > m$, and pick $h \in (m, h_*)$, giving strict slack $(h/m)^{L(1-\lambda)} < e^\eta$. For each full block $r \in \{1, \dots, s\}$, partition $\mathbb{Z}_q^b$ into $P_b = \lceil q^b/\lfloor h^b\rfloor \rceil$ cells $U_{r, i}$ of size at most $h^b$. Pad any cell of size at most $m^b$ to a single $m^b$-subset, and apply Lemma 2 with $k = L + 1$ and $M_0 = m^b$ to every larger cell to obtain a covering family $\mathcal{F}(U_{r, i})$ of size at most $e^{o(b)}(h/m)^{b(L+1)}$. Covering all k-subsets also covers every smaller projection by extension. Partition $\mathbb{Z}_q^{r_0}$ into $P_{\mathrm{last}} = \lceil D^{r_0} \rceil$ pieces padded to size $m^{r_0}$.

Let $\mathcal{A}$ be the set of all pairs $(S_1 \times \dots \times S_s \times S_{\mathrm{last}}, y)$ formed by choosing $y \in \mathbb{Z}_q^\ell$, a padded piece $S_{\mathrm{last}}$, and for each $r$ a cell $U_{r, i_r}$ and set $S_r \in \mathcal{F}(U_{r, i_r})$. Since $(q/h)^b (h/m)^{b(L+1)} = D^b (h/m)^{bL}$, we have
$$
|\mathcal{A}| \le q^\ell \lceil D^{r_0} \rceil \left(P_b e^{o(b)} \left(\frac{h}{m}\right)^{b(L+1)}\right)^s = q^\ell D^t \left(\frac{h}{m}\right)^{Lt} e^{o(n)}.
$$
By the strict slack $(h/m)^{L(1-\lambda)} < e^\eta$, we have $|\mathcal{A}| \le Q_n(\eta)$ for all large $n$, absorbing any subexponential budget multiplier. Any code $C$ with $|C \cap (S \times \{y\})| \le L$ for all $(S, y) \in \mathcal{A}$ can contain at most $L$ words per product cell $U_{1, i_1} \times \dots \times U_{s, i_s} \times W_{\mathrm{last}}$ and suffix $y$, because $k = L + 1$ such words would have projections of size at most $k$ in every full block and thus lie in a single $(S, y) \in \mathcal{A}$. Hence
$$
|C| \le L q^\ell \lceil D^{r_0} \rceil P_b^s = \left(q^\lambda \left(\frac{q}{h}\right)^{1-\lambda}\right)^n e^{o(n)}.
$$
Taking $n$-th roots and letting $h \uparrow h_*$ yields $\limsup_{n\to\infty} V_n(L, \eta)^{1/n} \le \max(q^\lambda, T e^{-\eta/L})$, completing the proof. $\square$


## Consequences and limits

The flat interval in $\eta$ ends at $L\log(T/\Theta)$ because
$q^\lambda<\Theta$. This identity alone does not determine its endpoint.
At zero excess the theorem includes any prescribed family of
$D^t e^{o(n)}$ ordinary triple products tested at every suffix.
Unlike [B178](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/JOINT_COLORS.md),
we allow exponential maximum incidence and quantify the loss for
positive excess, but require a common product decomposition. The
minimizing family in the proof uses arbitrary subsets within full
blocks. The upper bound does not transfer to single-letter products.
