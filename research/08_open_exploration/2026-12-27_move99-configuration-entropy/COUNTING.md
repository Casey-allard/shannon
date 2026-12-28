# How many near-optimal configurations can there be?

**Written theorem.** Put $T=7/(1+2u)$ with $u=1/(2\cos(\pi/7))$. For a nonempty set $S$ in the $n$th strong power of the heptagon write
$$
K_s=(I+sA)^{\otimes n},\qquad D_s(S)=\max_{x\in S}\sum_{y\in S}K_s(x,y)
$$
where $A$ is the cycle adjacency matrix. The diagonal contributes one. Fix $u<s\le1$, $M=T^{n+o(n)}$ and $B=e^{o(n)}\ge1$. Then
$$
\log\left(1+\#\{S:|S|=M,\ D_s(S)\le B\}\right)=o(nM).
$$
This includes **all codes** at that size. In contrast there are $\exp((\log(7/T)+o(1))nM)$ unrestricted sets of size $M$. The entropy here counts configurations, distinct from the entropy of a random word of one code.

The [older greedy fingerprint](../../01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/gen21_wild2_report.md#L18) counts steps at high degree but lacks a small final set. The [short-shell objection](../2026-12-18_pan-math-synthesis/wave1/LEDGER.md#L87) permits very large sets avoiding short conflicts. We keep **long** conflicts. Their $u$-weight gives an unconditional lower bound on a large candidate set, while their $s$-weight limits how many of them a solution can tolerate. B53's deletion of mixed pairs is unnecessary.

## A weighted encoding lemma

Use a finite vertex set $V$ with reference probability $\mu$ of full support, and a nonnegative symmetric kernel $K$ with arbitrary diagonal. Suppose every $U$ with $\mu(U)=x>x_0$ has a vertex $v\in U$ with
$$
\sum_{w\in U\setminus\{v\}}\mu(w) K(v,w)\ge a x^p
$$
for fixed $p\ge1$. Fix tie breaking and choose a maximizing vertex. Start at $U=V$ with zero loads. Given a target set $S$ of off-diagonal row sums at most $B$ in $K$:

1. If $\mu(U)\le x_0$, finish. Otherwise remove the chosen vertex $v$.
2. If $v\in S$, record it and add $K(v,w)$ to every remaining load at $w$. Remove vertices whose loads now exceed $B$.
3. Repeat. A remaining member of $S$ can never be removed by the load test, by symmetry and nonnegativity.

The unordered set of recorded vertices determines the final $U$ by replaying membership in the record. Its union with $U$ contains $S$. If each entry added is at most $L$, the number of records per set is at most
$$
O_p\left((1+\log(1/x_0))\,\frac{B+L}{a}\,x_0^{1-p}\right).
$$
Indeed, during a range of masses $(y,2y]$ starting at most at $2y$, a recorded step adds weighted load at least $a y^p$. The total added there, counting loads even on subsequently removed vertices, is at most $2y(B+L)$. Sum over dyadic ranges from $x_0$ to one. For exact independence use $B=0$. For a restricted kernel, use its own entry bound $L$.

## Applying the lemma just above the endpoint

Use uniform $\mu$ on $N=7^n$ points. Fix arbitrarily small $\eta>0$ with $Te^\eta<7$. Choose $0<\delta<1/2$ so $h(\delta)+\delta\log 2<\eta$, where $h$ is binary entropy in nats. For any $U$ of cardinality greater than $(Te^\eta)^n$,
$$
\mathbf1_U^T K_u\mathbf1_U\ge |U|^2/T^n
$$
by the constant mode and positive semidefiniteness. Each row with Hamming distance at most $\delta n$ contributes at most $\sum_{j\le\delta n}\binom nj 2^j\le e^{n(h(\delta)+\delta\log2)}$. Thus eventually at least half the displayed lower bound remains on longer pairs.

Apply the lemma using the **long part of $K_u$**. Take $x_0=(Te^\eta/7)^n$, $a=1/(2T^n)$, $p=1$, $L=u^{\delta n}$ and off-diagonal budget $B(u/s)^{\delta n}$ since $D_s(S)\le B$. The record length is at most
$$
O(n T^n [B(u/s)^{\delta n}+u^{\delta n}])=M e^{-\Omega(n)}.
$$
The logarithm of the number of records is $o(M)$ since each recorded vertex takes $O(n)$ bits. Within each resulting container choose $M$ vertices from at most $(Te^\eta)^n+o(M)$ possibilities. The log count is at most $(\eta+o(1))nM$ by the binomial estimate. Let $\eta$ decrease to zero. This proves the claim. For a subexponential **average** row bound one may discard the fraction at most $1/n$ above $n$ times the average, encode those exceptions in $o(nM)$ nats and apply the same estimate.

The argument still works for $s=s_n\downarrow u$ if $n\log(s_n/u)$ dominates $\log n+\log B+|\log(M/T^n)|$ by a factor tending to infinity. At $s=u$ it cannot work. For $M=\lfloor T^n\rfloor$ the average row of a uniform random $M$-set has expectation at most two. Even the maximum row is usually at most $n+1$. Conditional on a given vertex being selected, joint inclusion of $j$ other vertices has probability at most $((M-1)/(N-1))^j$. For the off-diagonal row $Z$, expand its exponential moment as a product of terms $1+\mathbf1_{y\in S}(e^{\lambda K_u(x,y)}-1)$. Use the joint bound and $e^{\lambda w}-1\le w(e^\lambda-1)$ on $0\le w\le1$ to get $\mathbb E e^{\lambda Z}\le\exp(e^\lambda-1)$ for $\lambda>0$. Taking $\lambda=\log n$ gives a tail at most $(e/n)^n$ per vertex. A union bound over $7^n$ vertices suffices. The log count of passing sets is $(\log(7/T)+o(1))nM$.

## Localized consequence for actual codes

Let $C$ be any code of size $M=T^{n+o(n)}$. Pick any linear-size block $J$ of $k$ coordinates. Replace each word $x$ by $x+e_x$, where $e_x$ is an independently chosen uniform binary vector on $J$ and zero elsewhere. The boxes for distinct source words are disjoint by independence, so the resulting set identifies every choice. Hence for fixed $s>u$ the probability that the new set has $D_s\le e^{o(n)}$ is
$$
\exp(-k M\log 2+o(nM)).
$$
The upper bound follows by counting and the all-zero choice gives the lower bound. For all $J$ simultaneously the count of successful reassignments is still $\exp(o(nM))$. The same bound holds for a subexponential average row.

More generally, along any successful sequence of block reassignments, every distribution supported on the successful arrays has joint entropy $o(nM)$. If its individual row masks have mean entropy at least $ck$ for constant $c>0$, their total correlation (sum of marginal entropies minus joint entropy) is at least $ckM-o(nM)$. A common random shift for every word meets this correlation requirement. High marginal entropy alone is insufficient.

**Scope.** A proof that every hypothetical theta-rate code forces a positive constant times $nM$ joint entropy of successful arrays would give a contradiction. Independent switchability has not been established. A code with only a few successful reassignments is consistent with this theorem. The [pentagon control](README.md#controls) requires an argument specific to $C_7$ before any assertion that such freedom must exist.
