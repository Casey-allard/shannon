# An obstruction to global parity, with arbitrary reuse

[THINNING (3)](THINNING.md) rules out prediction from boundedly many bits. A long parity can evade every such test. [G23](G23-REVIEW.md) even realizes the conditional mark constraints on a separated code. The missing assumption is small physical projection loss. We use [the forced-gate inequality](GATE_COST.md) to recover information about the parity from a sparse random sample.

## Theorem

Suppose $g_+=o(m)$ in [RESAMPLING](RESAMPLING.md). Use the smaller random block of size $k$ in [PRODUCT_FLAGS](PRODUCT_FLAGS.md), with outside reports $U$, flags $F_i=F_i(U)$ and reflected path classes $C_i$. All entropies here condition on the sampled sets and include averaging over them. In particular $g_+=o(k)$.

For each choice of sets, take a fixed catalog on disjoint outside positions. Each gate tests one silence, one empty pair, or whether at least one of two pairs is empty. Take any affine binary map of these gate values, that is, a parity with an optional constant for each flag. Each row may read arbitrarily many gates and each gate may be reused by arbitrarily many rows.

**The expected Hamming error cannot be $o(k)$.** This includes the circuits of B79 and G23, since negating a gate only changes the constant. Using only one-site gates excludes arbitrary affine binary maps of the original reports, since a silence just complements a bit. The restriction to a common disjoint catalog matters. We do not assert the result for arbitrary Boolean circuits.

## 1. A limited amount of randomness at a fixed word

Suppose the parities $P_i$ have $o(k)$ expected errors. Remove repeated gates within a row modulo two. From the word-side law in PRODUCT_FLAGS and the negligible corrections,
$$
 \sum_i \mathbb E\left|\Pr(P_i=1\mid X)-\pi_{C_i}\right|=o(k).
$$
Every reference bias $|1-2\pi_c|$ is positive. Let $J(X)$ be the set of good rows whose absolute parity bias given $X$ is at least half the smallest such bias. The expected bad count is $o(k)$, hence $H(J)=o(k)$ by subadditivity.

Given $X$ the disjoint gate values are independent. Every variable gate takes both outcomes with probability at least $(1-u)^4$. Absolute parity bias is the product of absolute gate biases. Hence each good row contains at most a fixed number $A$ of variable gates. Its number of forced gates could still be arbitrarily large.

## 2. Gates shared by many rows

Let $V$ be the actual complementary marks, $R$ the ideal independent thinning of silent positions, and $\Delta=\mathbb E D(P_{V\mid U}\Vert R)=o(k)$ by THINNING. Choose integers $B\to\infty$ slowly enough that
$$
 B[g_++H(J)+\Delta]=o(k).
$$
Given $J$, call a gate heavy if it occurs in more than $B$ good rows. Let $D$ record all heavy values. Its indices are determined by $J$. Since at most $Ak/B$ of them can be variable at any word,
$$
 H(D\mid X,J)\le(Ak/B)\log2=o(k).
$$
The unconditional entropy of $D$ need not be small. Nevertheless, for $Z=(V,J,D)$ we have
$$
 I(F,C;Z)=o(k). \tag{1}
$$
Indeed
$$
 I(F;Z\mid C)\le I(F;X,V\mid C)+H(D\mid X,J),\qquad
 I(C;Z\mid F)\le I(C;U,V\mid F)+H(J).
$$
Here $D$ is determined by $U,J$, and $C,J$ by $X$. The first terms are $o(k)$ by the two conditional laws used in THINNING (with $V$ independent of reports given $X$). Apply its connected-support argument to $Z$ in place of $V$. In particular $\sum_i I(F_i;Z)=o(k)$ by the sublinear total correlation of the flags.

## 3. The remaining empty pairs are sparse

For each of the remaining gates, color its occurrences among good rows with distinct indices from 1 to $B$, using the order of the rows. Within a color the gates are disjoint. At each color apply GATE_COST (1) with side variable $J$, full observations including the path reports, and the original word law. Sum over colors and average over sampled sets. By concavity and homogeneity of $\Phi$ the total expected forced and variable occurrence counts $N,M$ satisfy
$$
 0.0004N\le B[g_++H(J)]+\Phi(N,M),\qquad M\le Ak.
$$
It follows that $N=O(k)$ with a constant independent of $B$. This is why one must sum the entropy charges before estimating them.

For a good row $i$ let $S_i$ denote the set of its light empty pairs, indexed individually even inside a four-site gate, and its light silent singletons. On bad rows take the empty set and ignore the prediction. Each fired gate contributes at most two pairs, so $\sum_i\mathbb E|S_i|\le2(N+M)$. In particular $|S_i|$ is tight for a uniform row. The parity predictor is a bounded function of $S_i,J,D$. The identities of the pairs matter.

## 4. Inverting a sparse random sample

Let $a_i(S,J,D)$ be any real function bounded by one, zero on bad rows. For fixed $0<t\le u^2$ retain pairs with both positions marked and then independently subsample at rate $t/u^2$. For a singleton retain its mark at rate $t/u$. Under $R$ given $U,J$ this gives an independent $t$-thinning $S_i(t)$ of $S_i$ within each row. Under the actual marks, the test uses only $Z$ and independent coins. Therefore by (1), Pinsker and the flag marginal convergence, for every fixed nonnegative integer $l$,
$$
 \frac1k\sum_i\mathbb E[(F_i-\rho)a_i(S_i(t),J,D)
                      \mathbf1_{\{|S_i(t)|=l\}}]=o(1) \tag{2}
$$
under the actual marks, where $\rho=\sum_c\pi_c/3$.

This still holds under ideal marks. The conditional divergence given $U,J$ is at most $\Delta+H(J)$ by the chain rule. At fixed $J$ the light supports reuse each bit at most $B$ times, so the sum of the conditional divergences on these supports is at most $B$ times the full one by the product reference chain rule in THINNING. The mean change of expectation is $o(1)$ by Pinsker. Both $D$ and $F$ are known given $U,J$.

For ideal marks the left side of (2) is
$$
 t^l\sum_{n\ge l} a_{k,n}(1-t)^{n-l},
$$
where $a_{k,n}$ sums the signed contributions for rows of size $n$ over all $l$-subsets with the factor $1/k$. Thus $|a_{k,n}|\le\binom nl$. From any subsequence extract simultaneous coefficient limits at all fixed $n$. The binomial majorant gives locally uniform convergence for $|1-t|<1$. By (2) the limiting analytic function vanishes on an interval, so every coefficient vanishes. In particular $a_{k,l}\to0$. This coefficient is precisely the original correlation at size $l$ with **no thinning**. Sum first over bounded sizes and then use tightness to conclude
$$
 k^{-1}\sum_i\mathbb E[(F_i-\rho)a_i(S_i,J,D)]=o(1).
$$
Taking $a_i$ equal to the proposed parity on good rows yields the positive limit $\rho(1-\rho)$ instead. This contradiction proves the theorem.

The proof needs neither a uniform bound on the input length nor an inverse operator of bounded norm on all subsets. It uses tightness supplied by physical separation. The remaining issue is to derive comparable control when many random gates can cancel or interact nonlinearly within a single prediction.
