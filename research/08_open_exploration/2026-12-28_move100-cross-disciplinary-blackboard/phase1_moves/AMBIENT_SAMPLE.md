# An observable that distinguishes genuine codes from flat samples

[Box sampling](BOX_SAMPLING.md) can be detected by a test giving maximal weight to both letters of each containing edge. Remove the boxes entirely. Even a uniform random sample passes **every preassigned family** of $\exp(\exp(o(n)))$ nonnegative scalar tests with mean one and maximum at most $T^n$, yet its largest separated subset has root size at most **2.854** with high probability. This includes the capped product tests in all linear bases. The conclusion is about extraction from a sample, never an upper bound on unrestricted capacity.

Here is the distinction for actual codes. A deterministic family of at most $\exp(O(n^2\cdot2.8535^n))$ sets, each of size at most $6.02^n+O(n\cdot2.8535^n)$, contains **every** separated code in at least one member. So any construction above 3 must have more than $3^n$ words in one of these sets. A sample can pass all the tests just listed and have fewer than $2.854^n$ in every one. This is a joint condition on the actual arrangement of the words.

## Explicit constants from Move 99

Use [weighted encoding](../../2026-12-27_move99-configuration-entropy/COUNTING.md) with a sharper short-distance estimate retaining $u^j$. With $d=32/125$, $h$ binary entropy in nats, and $T=7/(1+2u)$, we have
$$
 T\exp(h(d)+d\log(2u))<6.02,\qquad
 Tu^d<2.8535,\qquad 6.02T/7<2.854.
$$
These need no floating-point assumptions. For example $0.5549581<u<0.5549582$ by the unique root in $(1/2,1)$ of $u^3-2u^2-u+1=0$. In the first two comparisons raise to power 125, use the upper endpoint for numerator powers of $u$ and the lower endpoint in $1+2u$.

For $|U|>6.02^n$, the average row sum of $P^{\otimes n}$ restricted to $U$ is at least $|U|/T^n$ by PSD and the constant mode. Distances at most $dn$ contribute at most $(n+1)\exp(n[h(d)+d\log(2u)])$ per row by binomial counting and monotonicity up to $d$. Thus for all large $n$ some vertex has at least $|U|/(2(Tu^d)^n)$ distinct confusable neighbors in $U$, since each remaining positive entry is at most $u^{dn}$.

Start with the whole space. Select a maximum-degree vertex in the remaining induced graph with fixed tie breaking. Delete it. If it belongs to the code, record it and delete its neighbors as well. Stop at size at most $6.02^n$. Each recorded step shrinks the current size by a factor at most $1-1/(2(Tu^d)^n)$. There are $O(n\cdot2.8535^n)$ recorded vertices. The unordered record determines the entire run by replay. Each container is the union of the record and the final remaining set. Counting records proves the assertion. No independence condition is imposed on the final remaining set.

## Sampling and a matched test

Include each word independently with probability $M/7^n$, where $M=n^4(1+\log(2N))T^n$ and $N$ is the total number of tests including a constant, or the total dimension for a fixed PSD library with mean identity and operator norm at most $T^n$. Assume $\log\log(2N)=o(n)$. The same [matrix Chernoff estimate](BOX_SAMPLING.md) gives relative cardinality error and operator error $O(1/n)$ with high probability. Arbitrary products of mean-one nonnegative factors capped at $T$ in all invertible linear bases are included by taking products of the one-site polytope vertices. In particular the sample has at most $e^{o(n)}$ points per binary box, by the last test in the linear mixing argument of Box Sampling.

For any one container the mean number sampled is at most $(6.02 T/7)^n e^{o(n)}$. The binomial bound $(e\mu/t)^t$ for mean $\mu$ and threshold $t=2.854^n$ gives probability $\exp(-\Omega(n\cdot2.854^n))$. This beats the number of records. This also checks why a simultaneous concentration argument cannot simply be extended to arbitrary tests of the sample chosen after observing it.

For a direct comparison one can thin as in Box Sampling to get vanishing off-diagonal endpoint sums, keeping root $T$ and the same container obstruction. Conversely a real separated code of size $3^n$ exists, so the test distinguishes some constructions unconditionally, without assuming theta equality. The numerical constants use the heptagon kernel and do not transfer to keyed pentagons or Haemers graphs.
