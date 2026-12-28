# Why bounded simultaneous firings are impossible

[OCCUPANCY](OCCUPANCY.md) requires a dominant test for many class 3 words, but allows broad tests. [SUCCESS](SUCCESS.md) forbids a fixed controlling location when the decoder finds it on success and can also rank the successful patterns. Here we allow several tests to fire, with no single distinguished location. The final obstruction uses a second real root of the heptagon cubic.

## Claim

In the same small-loss setting approximate each $F_i$ by the OR of any number of Boolean tests on disjoint supports **within the row**, with vanishing mean error. Fix the tests given the sampled sets. There is no reuse restriction across rows. Suppose each test accepts at most a fixed $r$ different counts of silent positions in its support. It may distinguish arbitrarily among the patterns at those counts. Let $N$ count the tests firing in a uniform row. Then for every fixed $R$,
$$
 \liminf\Pr(N>R\mid C=3)>0 . \tag{1}
$$
This is a necessary condition on a hypothetical family. In particular **arbitrary bounded-width disjoint tests cannot work**, even in unbounded numbers. If their width is bounded by $b$, each possible firing at a fixed word has probability at least $(1-u)^b$. Independence and the class 3 success probability bounded away from one force a bounded number of possible firings on typical class 3 words, contradicting (1). The same proof applies when only the number of random endpoint inputs per possible test is bounded, provided the acceptance count hypothesis holds.

## 1. Reduction to a finite list at the word

Suppose (1) fails on a subsequence, taking $R\ge1$. At each class 3 word row sort the conditional firing probabilities $p_j$ in decreasing order, padding with zeros. On average, the probability of **any** fire after the first $R$ vanishes. Indeed if the sum past $R$ is at least $\epsilon$, greedily make $R+1$ groups each of sum at least $\delta=\epsilon/(R+1)$. After the first $R$ groups, their last entries together cost at most the sum of the $R$ largest entries. The rest of those groups cost less than $R\delta$. This leaves enough for the last group. The same estimate works at each earlier step. Independence gives probability at least $(1-e^{-\delta})^{R+1}$ of more than $R$ fires. This proves the assertion by first taking the limit and then $\epsilon\downarrow0$.

The possible single-test probabilities form a set whose only possible accumulation point is zero. For $b$ endpoint inputs there are finitely many truth tables after fixing deterministic bits, and the binomial atom bound of SUCCESS gives $p_j\le rC_0/\sqrt b$ for $b>0$. Include zero to form a compact set. The top $R$ probabilities thus have
$$
 1-\prod_{j\le R}(1-p_j)\to\pi_3
$$
in probability. There are only finitely many possible limiting tuples attaining this value. Otherwise take a convergent sequence of distinct such tuples. The positive entries in the limit must eventually be identical to their limits. The remaining entries must then all be zero by strict increase of the OR probability below one. This contradicts distinctness.

If there are no such tuples, compactness already contradicts convergence. Otherwise choose a fixed positive threshold below every nonzero entry in those tuples. Retain the top $R$ tests at or above it. The omitted probability of any firing tends to zero in mean by compactness and the tail argument. All retained tests have a uniformly bounded number $b_0$ of endpoint inputs. The retained list depends on $X$.

## 2. Record the fired tests

Record only in class 3, only on true successes agreeing with the OR, and erase the whole row if an omitted test fired. The record $D_i$ lists the identities of all firing tests, their silent subsets and the ranks of their silence counts in their respective increasing lists, starting at one. Otherwise record a null symbol.

We have $H(D\mid U,C)=o(k)$ since the decoder given $U,C$ needs only a sparse erasure mask. Also $H(D_i\mid U)\le\log2$ since an individual record is either null or the complete observable list. Given $X$ there are at most $Rb_0$ random bits in the retained tests plus one erasure decision, so $H(D_i\mid X)=O(1)$.

Use the sampling proof of [SUCCESS `2](SUCCESS.md#2-sampling-rows-pays-for-their-union) with these records. For clarity, choose $B\to\infty$ slowly enough that
$$
 B(g_++\Delta+I(C;V\mid U)+H(D\mid U,C))=o(k).
$$
For the sampled list $L$ both conditional entropy costs are $O(k/B)$ by the **individual** entropy bounds above. Each sampled recorded row uses at most $Rb_0$ endpoints. The same conditional tilt estimate gives $\mathbb E\sum_j\min(s_j,B)=O(k)$, where $s_j$ is the number of records containing site $j$ among their silences.

Freeze the reports on sites which at the word are endpoints of more than $B$ retained tests across rows. There are at most $kRb_0/B$ such sites. As in SUCCESS the conditional probability of the flag given $X$ and these reports is still close to $\pi_3$ on average in class 3. The retained OR has the same convergence, since the discrepancy probability vanishes. On every site that is an unfrozen endpoint we have $s_j\le B$. We need no bound on the degree of fixed interiors.

## 3. Maximal rank and the conjugate root

For a non-null record sum the positive ranks of its firing tests. This sum is at most $Rr$. Pass to a subsequence with limiting frequencies and take the largest sum with positive mass. There is such a sum since non-null mass tends to $\pi_3/3$. As in [SUCCESS `3](SUCCESS.md#3-mark-and-resample), on a positive portion of this event every recorded silence with $s_j\le B$ is marked. The required conditional KL uses $H(D\mid U,C)$, and the marked subsets are known given $U,C,D$. Thus every unfrozen endpoint in any firing test currently reports.

At typical contexts given the word and frozen reports, the fresh conditional probability of a higher recorded sum, or of an omitted fire or flag error in class 3, tends to zero by averaging. Discard the exceptional contexts. Every assignment of the remaining endpoint reports of the retained tests has conditional probability at least $(1-u)^{Rb_0}$. Therefore no such assignment can raise the sum of ranks of the retained fires. Otherwise its fresh probability would exceed the combined exceptional probability.

By disjointness an inactive retained test cannot become active while leaving the other patterns fixed. Each active test must reject every other pattern of its unfrozen endpoints, since that change would add at least one silence and strictly increase its rank. Consequently the failure probability of the retained OR has the form
$$
 \prod_{j\text{ firing}}(1-u^{l_j}),\qquad 0\le l_j\le b_0 .
$$
Here $l_j$ counts unfrozen endpoint inputs in that test. Only finitely many products occur, so one must equal
$$
 1-\pi_3=1-(2u-u^2)^2=(1-u)^2/u.
$$

This is impossible. The cubic $x^3-2x^2-x+1$ of $u$ is irreducible over the rationals by the rational root test and has a root $w\in(-1,0)$. Any such equality persists under $u\mapsto w$. Every factor $1-w^{l_j}$ is nonnegative, while $(1-w)^2/w<0$. The same obstruction in class 2 uses $1-\pi_2=2u-u^2$. This proves (1).

The finite product step matters. Conjugating a sequence of approximate equalities with growing degrees would be unjustified. Neither this proof nor [OCCUPANCY](OCCUPANCY.md) excludes an unbounded tail of simultaneous firings mixed with a dominant broad test.
