# One-sided evidence with arbitrary overlap

[DISJOINT_OR](DISJOINT_OR.md) preserves firing patterns by changing disjoint tests separately. Here tests can share inputs arbitrarily, and they only have to certify *some* decisions. We use the order of discovery of a certificate, its conditional probability at the actual word and the incidence count of its silent positions.

## Claim

Take the same small-loss setting as [SUCCESS](SUCCESS.md). For a uniform row $i$, fix a family of conjunctions of required reports ($U_j=1$) and required silences ($U_j=0$). The family may depend on the sampled sets. Let $E_i$ be the event that at least one conjunction holds. Write $B_i$ for the decision to be certified. Use either row of this table.

| $B_i$ | Class $c$ used in the proof | $p=P(B_i=1\mid C_i=c)$ in the limit | Maximum required reports $a$ |
|---|---|---|---|
| $F_i$ | 2 | $(1-u)^2$ | 2 |
| $1-F_i$ | 3 | $1-(2u-u^2)^2$ | 1 |

Assume each test uses at most $a$ required reports and at most a fixed $r$ required silences. Then
$$
 \Pr(E_i,\ B_i=0)=o(1)\quad\Longrightarrow\quad \Pr(E_i)=o(1).
$$
This holds even with unbounded numbers of tests per row. In particular no positive fraction of true decisions has such certificates, even allowing vanishing total false positives.

**Extension.** It suffices that in class $c$ on all but a vanishing fraction of word rows, every conjunction compatible with the word uses at most $a$ reporting **endpoints** and at most $r$ silent **endpoints**. This means occurrences of letters 1 or 6 where the conjunction requests the indicated bit. Forced bits may be arbitrarily numerous. A compatible conjunction is one with positive probability at the word. We prove this version.

## 1. What the word can predict

Suppose the event has positive probability along a subsequence. Since it is observable from $U$, the [posterior law](PRODUCT_FLAGS.md) implies $\Pr(C_i=c,E_i)$ is bounded below. Indeed $q_c^f$ is positive for the indicated flag value $f$. Fix $q$ strictly between $p$ and $u^a$.

At each word build a finite collection of candidate positions for each class $c$ row satisfying the endpoint condition. The procedure branches by fixing up to $r$ endpoint positions to silence. At a node delete incompatible terms and all fixed literals from the rest. Stop if the conditional probability of $E_i$ is at least $q$ or no terms remain. Otherwise each remaining term has a negative literal, since a term requiring only reports has probability at least $u^a$.

There is a constant-size set of remaining negative positions hitting every term. To prove this, take a maximal collection of $M$ terms with disjoint negative sets. Draw an edge from a term to any term whose negatives intersect its positives. Outdegree is at most $a$, so greedy deletion and coloring give an independent subcollection of size at least $M/(2a+1)$. Expose only the negatives of this subcollection. Their tests use disjoint bits. Choose the first term whose negatives hold. Its positives have not been exposed. Therefore
$$
 \Pr(E_i\mid\text{node},X)\ \ge\
 u^a\left[1-\big(1-(1-u)^r\big)^{M/(2a+1)}\right].
$$
Since $q<u^a$, $M$ is bounded. The union of the negative sets in the maximal collection is a hitting set of size at most $rM$.

Branch on each position of this hitting set separately, fixing it to silence. The union $L_i(X)$ of all hitting sets down to depth $r$ has bounded size. Given any satisfied term, one can follow a branch using only its own negative positions until a node of probability at least $q$ is reached. The term remains compatible and loses one negative at every step.

## 2. Heavy positions on the word side

Take $b\to\infty$ slowly, as specified below. Let $H_X$ be all positions in more than $\sqrt b$ of the sets $L_i(X)$, taking the sets empty on irrelevant rows. There are $O(k/\sqrt b)$ such positions. Revealing their reports given $X$ therefore costs $o(k)$. The first conditional product law gives
$$
 \mathbb E\left[\mathbf1_{\{C_i=c\}}\left|\Pr(B_i=1\mid X,U_{H_X})-p\right|\right]=o(1).
$$
This follows by conditioning the corrected divergence and paying the extra entropy, then transferring the errors. The mean conditional false-positive probability is also $o(1)$.

Consequently on typical class $c$ word rows **no branch using only heavy positions** can reach a node of probability at least $q$. Given $X$, any such node conditions on a heavy-bit event of probability at least $(1-u)^r$. The excess of its conditional probability of $E_i$ over $p$ is at most the mean absolute bias error plus the false-positive probability at that word, divided by $(1-u)^r$. This bound is simultaneous over the nodes. Every satisfied term must therefore use at least one silent endpoint of $L_i(X)$ outside $H_X$.

## 3. The first observable certificate

At a good class $c$ word row with $E_i$ true, record the silent positions of the first satisfied term in a fixed order. Else record null. Here good means the endpoint condition is met, with no further trimming required. Write $D$ for the records. We have $H(D\mid U,C)=o(k)$ by the sparse erasure mask, and $H(D_i\mid U)\le\log2$ at each row.

Also $H(D_i\mid X)$ is bounded uniformly. At fixed $X$ consider the first still feasible term, skipping those already contradicted by fixed or previously exposed bits. Read all its remaining endpoint literals. Given the history, it succeeds with probability at least $(1-u)^{a+r}$. After failure continue with the next feasible term. The expected number of read bits is at most $(a+r)/(1-u)^{a+r}$. Given the word the bit transcript is prefix-free and determines the first successful term or exhaustion, proving the entropy bound. This handles an arbitrarily large space of possible indices.

Choose $b$ slowly enough that $b[g_++\Delta+I(C;V\mid U)+H(D\mid U,C)]=o(k)$. Independently sample rows at rate $1/b$ and use their records as in [SUCCESS `2](SUCCESS.md#2-sampling-rows-pays-for-their-union). The two conditional entropy costs of the sample are $O(k/b)$ by the individual bounds. Expected recorded endpoint occurrences in the sample are at most $rk/b$. Hence if $s_j$ counts records using site $j$,
$$
 \mathbb E\sum_j\min(s_j,b)=O(k).
$$
In particular the observed heavy set $H_D=\{j:s_j>b\}$ has expected size $O(k/b)$. The expected number of rows whose $L_i(X)$ meets $H_D\setminus H_X$ is at most $\sqrt b\,\mathbb E|H_D|=o(k)$.

## 4. The contradiction

On a positive fraction of non-null rows the number of recorded sites outside $H_D$ is bounded by a fixed constant, by the same truncated sum. Under independent thinning there is a positive chance that **all** these sites are marked. The same is true under the actual marks. Given $U,C,D$ the row subsets have reuse at most $b$, so the sum of their marginal divergences is at most $b[\Delta+I(C;V\mid U)+H(D\mid U,C)]=o(k)$. Use Pinsker as in SUCCESS.

But every marked site is an interior letter. On typical rows step 2 requires a recorded silent endpoint of $L_i(X)$ outside $H_X$. It would have to be in $H_D\setminus H_X$, contradicting step 3. This proves the claim.

The thresholds on the number of required reports come from $p<u^a$. A class 2 success term needing three reports can have probability $u^3<p$ without requiring any silence at all. For the reverse decision two required reports already cross this limit.
