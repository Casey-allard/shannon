# A single suboptimal code passes every hard score through 94 percent

[Quarter turn](QUARTER_TURN.md) excluded a fictitious table by rank. [G175](../G175.md) challenged the usefulness of hard rank and score on actual codes. Instead of assuming uniform projected marginals or testing a prescribed split as in [strict records](RECORD.md), assign a separate distinguishing site to each pair of branches. No site is reserved by more than two branches. This is important for cuts chosen after seeing the whole construction.

Let $C$ be a separated code of size M. For a nonempty set I of k sites define
$$
 L_I=\#\{(x,y)\in C^2:x_{I^c},y_{I^c}\text{ confusable including equality}\}/M .
$$
The hard table $Q_I$ is obtained by counting these ordered pairs at their I-labels and dividing by the total count. Its score against the hard kernel is $1/L_I$, since only identical words survive. Its rank is at most $7^{n-k}$ by factoring through the remaining strings. All tables come from the same law, so contraction consistency holds automatically.

There are arbitrarily long codes of limiting rate $367^{1/5}<3.258$ such that **simultaneously for every** $1\le k\le0.94 n$ and every I of size k,
$$
 L_I\ge T^k(1.001)^{0.05 k}.
$$
Thus even the upper target on hard scores is beaten with exponential slack for linear cuts. This does not cover all sizes through n, nor the relabeling test or the PSD version. In particular $L_{[n]}=M$.

## Construction

Take $r=\lceil \ell^{1/3}\rceil$, $N=5\ell$, $n=N+r-1$. Reserve a distinct physical coordinate for each unordered pair of r branches. At their common coordinate the two branches prescribe 0 and 2 in index order. All other branches treat it as ordinary data. Each branch has N data sites. Independently permute $\ell$ copies of the [367-word witness](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json) onto these sites by a uniform bijection. The union is separated, with $M=r367^\ell$.

For a block with j sites in I the minimum count of ordered pairs compatible on the other sites, including identical pairs, is respectively
$$
 (367,3703,10331,24689,57721,134689).
$$
The [integer checker](../checks/guard_score.py) verifies all 32 masks. After division by 367 each entry is at least
$T^j(1.001)^{80j(5-j)-19j}$.
For branch b write $k_b$ for the number of marked data sites and $F_b=\sum j(5-j)$ over its blocks. Counting just same-branch pairs and taking the geometric mean yields
$$
 \log_{1.001}(L_I/T^k)\ge
 r^{-1}\sum_b[80F_b-19k_b-(k-k_b)\log_{1.001}T].
$$

## Uniformity against all choices of I

The total guard loss in sites is at most $2k$. Each marked position shares its block with four others, whence $\mathbb EF_b=4k_b(N-k_b)/(N-1)$. Uniformly up to $0.94n$, the expected sum of $80F_b-19k_b$ is at least $(0.2-o(1))(r-2)k$ since $320(1-0.94)-19=0.2$.

Reveal the marked positions without replacement within each branch, using at most rk exposures. Two choices at the next exposure can be matched by transposing their positions in the remaining completion. This changes F by at most eight, since the increments of $j(5-j)$ are $4,2,0,-2,-4$. The conditional expectation martingale for the sum has increments bounded by 640. A lower deviation $0.05rk$ thus has probability at most $\exp(-c rk)$ for a fixed positive c by bounded differences. Summing over at most $n^k$ choices per k tends to zero since $r/\log n\to\infty$. The guard loss is at most $2k\log_{1.001} T=o(rk)$, proving the claim. This existence argument makes no numerical claim about small lengths.
