# A decision tree can force a strict excess at 1%

[SATURATION](SATURATION.md) examines a particular sequence of random draws. A different source of weight is available before making any of those draws. Force all five words to agree on a transcript, then run [ADAPTIVE](ADAPTIVE.md) **inside** the resulting fiber. The sites of agreement can depend on the earlier answers. This captures delayed separation without any hypothesis on the order in which the code was constructed.

## A bound uniform in the query rule

Let $C$ be a sequence of separated codes of length $n$, size $M=R_n^n$ with $R_n\to R\ge3.315$. As usual this is conditional on attainability. Write $Z_{.01}$ for the five-word weighted count with every pair required to have at least $.01n$ twos. Put
$$
 w=7^{-5}\sum W,\quad A=K(0)^{10},\qquad
 \gamma=\tfrac14\log(A/w)=1.2782297593\ldots,\qquad L_*(R)=R^4w .
$$
For the uniform word $X$, read $k\le .03n$ distinct coordinates one by one, choosing each from the answers already seen. The rule may know the whole code. Let $p_y$ be the probability of answer string $y$ and $H_5(Y)=-\tfrac14\log\sum_y p_y^5$. Then
$$
 \boxed{\log\frac{Z_{.01}(C)}{L_*(R_n)^n}
 \ge 4\max\{0,\gamma k-H_5(Y)\}-o(n).} \tag{1}
$$
The vanishing error per site is uniform over all rules and depths. In particular at saturation every such transcript has fifth-order Rényi entropy at least $\gamma k-o(n)$. Its Shannon entropy is at least as large. This conclusion holds inside every subcode with $o(n)$ log size loss since the normalized count can increase by at most $(M/M')^5$.

### Proof

The transcript determines the sites and their letters. Deleting the queried sites within a cell preserves separation and size. For $p_y\ge e^{-1.28 k}$ its new rate has log at least
$$
 \frac{n\log R_n-1.28k}{n-k}\ \ge\ \log 3.306-o(1).
$$
The [interval replay](../checks/adaptive.py) checks the ADAPTIVE proof at limiting rate at least 3.306 with thresholds $.0274,.0116,.01031,.01031$. The smallest suffices since $.97\cdot .01031>.01$. Using just the old 1% statement after deleting coordinates would lose distance. The estimate is uniform over the retained cells by taking a subsequence attaining any alleged fixed shortfall and then a convergent subsequence of rates.

Count only tuples in a common retained cell. Each has factor $A^k$ on deleted sites. The normalization of its suffix count contributes $p_y$. Thus the total divided by $M^4 w^n$ is at least
$$
 e^{-o(n)}(A/w)^k\sum_{p_y\ge e^{-1.28k}}p_y^5.
$$
The omitted sum is at most $e^{-4(1.28)k}$ since $\sum p_y=1$. Along any subsequence with $\gamma k-H_5(Y)$ positive and linear this omission is exponentially negligible. Otherwise use the unconditional ADAPTIVE bound on the original length. This proves (1).

### At the scale of one path

An ordinary translated tree or a [tree with changing coordinate order](SHUFFLED.md) reveals an entire block of $d$ letters at each step using the previous answers. With $B$ choices per block and $k$ a multiple of $d$, all $B^{k/d}$ transcripts have equal probability. Thus $H_5(Y)=k\log R_n$. For $k/n\to .03$ at hypothetical theta rate, (1) yields a gain above **.00947 nats per site**. This is a lower bound, without a claim of optimality. It survives passing to any subcode of relative size $e^{-o(n)}$ by the same transcript support bound.

[The eight frame tests](TREE_LAWS.md) can all pass on these examples. The gain in (1) counts configurations that the original successive sampler can miss. It does not imply that every code admits an advantageous order or that a larger weighted count contradicts theta attainment.
