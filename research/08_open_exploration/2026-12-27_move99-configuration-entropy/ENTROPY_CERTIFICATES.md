# One-sided certificates of unbounded width

[The previous proof](CERTIFICATES.md) bounded the number of random silent literals so that a search tree had bounded depth. Here we charge only the entropy of which silences the observer selects at a fixed word. A single selected set may be arbitrarily large. Unselected terms need no bounds.

Use the same escape hypothesis, sampled sets and random row as in [SUCCESS](SUCCESS.md). For each row fix a family of conjunctions of required reports and silences, and let $E_i$ be the event that **any** term is satisfied. Use either the decision $B_i=F_i$, class $c=2$, probability $p=(1-u)^2$ and $a=2$, or $B_i=1-F_i$, class $c=3$, probability $p=1-(2u-u^2)^2$ and $a=1$. In both cases $p<u^a$.

Suppose $\Pr(E_i,B_i=0)=o(1)$. At $U$ choose a satisfied term or abstain by any deterministic rule. Let $S_i(U)$ be its required silent positions, using a separate null for abstention. Put $D_i=S_i(U)$ in class $c$ and null otherwise. Assume

* $\sum_i H(D_i\mid X)=O(k)$ in expectation over sampled sets.
* On a uniform non-null record, except for an event of unconditional probability $o(1)$, at most $a$ of the **required reports** in the chosen term are endpoints of the actual word.

Then the probability that the observer chooses a term is $o(1)$. In particular a certificate can use unboundedly many random silences across the family and arbitrarily many forced literals. The observer can ignore every term with an expensive description. Only the silent set of the chosen term enters the entropy. The false-positive assumption still concerns the union because the observer may choose differently on a redraw.

## 1. Truncated incidence

Suppose the observer chooses a term with positive limiting probability on a subsequence. The conditional class law given $U$ and the false-positive condition imply that the non-null probability is bounded below, since the class $c$ has positive conditional probability at the indicated decision.

Let $s_j$ count records containing site $j$. Choose $b\to\infty$ slowly enough that $b(g_++\Delta_*)=o(k)$, where $\Delta_*=\mathbb E D(P_{V\mid U,C}\Vert R_U)=o(k)$ by [THINNING](THINNING.md). Sample the rows independently with probability $1/b$, independently of the data. Reveal the sampled records as $L$, conditioning on the sampled indices. The entropy cost given $X$ is $O(k/b)$ by hypothesis. Given $U$ each record needs at most a binary choice, so this cost is also $O(k/b)$.

The recorded union consists of silences. [G26 (3)](G26-REVIEW.md) therefore bounds its expected size by $O(k/b)$ **without any count of endpoint occurrences**. Its inclusion probabilities yield
$$
 \mathbb E\sum_j\min(s_j,b)=O(k).
$$
In particular the set $H_D=\{j:s_j>b\}$ has expected size $O(k/b)$. Define
$$
 H_X=\{j:\Pr(j\in H_D\mid X)>b^{-1/2}\}.
$$
Its expected size is $O(k/\sqrt b)$. The product law given $X$ from [PRODUCT_FLAGS](PRODUCT_FLAGS.md) remains accurate in row average after conditioning also on $U_{H_X}$ because the extra entropy is $o(k)$. Thus at a typical class $c$ word row and these retained reports the conditional probability of $B_i=1$ is $p+o(1)$, and that of $E_i,B_i=0$ is $o(1)$. Here the errors tend to zero in probability. This uses the corrected law followed by removing its negligible edit probability.

## 2. Transferring heavy positions

With probability $1-o(1)$ no recorded silent endpoint in a uniform row lies in $H_D\setminus H_X$. To see this, fix $0<\delta<1$. The probability of a record whose conditional atom at the word is below $\delta$ is at most $O(1)/\log(1/\delta)$ by the entropy hypothesis. There are at most $1/\delta$ remaining candidates at that word. A non-null candidate with $h$ silent endpoints has probability at most $(1-u)^h$ by independence given $X$. Thus such candidates use at most
$$
 \delta^{-1}\log(\delta)/\log(1-u)
$$
endpoint occurrences in total. For each outside $H_X$ the conditional chance of inclusion in $H_D$ is at most $b^{-1/2}$. Take the union bound over candidates before learning the actual record, let $b$ grow, then send $\delta$ to zero.

## 3. Marks and the redraw

On a positive fraction of rows the record is non-null with at most a fixed number $l$ of sites outside $H_D$, by the truncated incidence bound. Given $U,C$ these sets are known. Independent ideal thinning marks all their light sites with probability at least $u^l$. Their reuse is at most $b$, so the sum of conditional marginal divergences is at most $b\Delta_*=o(k)$ by the product chain rule. Pinsker transfers positive probability to the true marks. Only now discard atypical word contexts, the exceptions in step 2 and exceptions to the reporting-endpoint hypothesis.

Every marked site is an interior. Therefore all required silent endpoints of the selected term lie in $H_X$. Keep $X,U_{H_X}$ and redraw all other reports independently at that word. All required silences persist, and all required reports hold together with probability at least $u^a$. Thus on surviving contexts the probability of $E_i$ is at least $u^a$. But it is at most $p+o(1)$ there by step 1, a contradiction.

The result leaves open observers whose choices have growing conditional entropy or whose selected terms require more random reports. In particular it does not turn the approximate class 1 success law into a union of certificates with negligible false positives.
