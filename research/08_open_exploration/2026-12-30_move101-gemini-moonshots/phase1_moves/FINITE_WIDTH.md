# Two-Sided Finite Exponent Bounds for Ternary Branching Programs

Use the state model and wagers of [WIDTH](WIDTH.md).

## Repeated suffixes

In the two-phase lower bound on $\mathbb{Z}_q^n$, replacing $2$-element edges by $m$-element subsets with $m \ge 3$ breaks the distinct-suffix property of Phase 1. Because a $3$-element subset of $\mathbb{Z}_7$ is not a clique in $C_7$, two distinct codewords in the filtered set $C_t$ can be non-adjacent in some coordinate $i < t$ and therefore share the same length-$(n-t)$ suffix. Treating the suffixes of $C_t$ as a plain set undercounts $C_t$ and invalidates the unweighted subtree step.

The repair assigns each length-$(n-t)$ suffix $y \in \mathbb{Z}_q^{n-t}$ its integer multiplicity $w(y) \in \mathbb{Z}_{\ge 0}$, defined as the number of words in $C_t$ ending in $y$. Every positive weight satisfies $w(y) \ge 1$, so both the base case of the $m$-ary subtree induction and the leaf-pruning step go through without any loss.

## Weighted $m$-ary Subtree Lemma

Let $q \ge 2$ and $2 \le m \le q$ be integers, and set $a_m = \log m / \log q \in (0, 1]$. Let $w$ be a nonnegative integer-valued weight function on $\mathbb{Z}_q^\ell$ with total weight $W = \sum_{y \in \mathbb{Z}_q^\ell} w(y)$. For every integer $K \ge 1$, there exists a rooted $m$-ary subtree $\mathcal{T}'$ of the $q$-ary trie $\mathbb{Z}_q^\ell$ with at most $K$ leaves such that
$$
\sum_{y \in \mathcal{T}'} w(y) \ge \min\!\left(K, W^{a_m}\right).
$$

We first construct an $m$-ary subtree $\mathcal{T}$ without the leaf cap satisfying $\sum_{y \in \mathcal{T}} w(y) \ge W^{a_m}$, by induction on $\ell$. For $\ell = 0$, the claim is trivial when $W = 0$ and follows from $W \ge W^{a_m}$ when $W \ge 1$ because $W$ is a positive integer and $a_m \le 1$. For $\ell \ge 1$, order the $q$ child subtrees by decreasing total weight $W_1 \ge W_2 \ge \dots \ge W_q \ge 0$ with $\sum_{r=1}^q W_r = W$. Retaining the $m$ heaviest children and applying the induction hypothesis to each gives an $m$-ary subtree $\mathcal{T}$ of weight at least $\sum_{r=1}^m W_r^{a_m}$. Normalizing $p_r = W_r / W$ for $W > 0$, the decreasing probability vector $(p_1, \dots, p_q)$ is a convex combination of the uniform initial segments $u^{(k)} = (k^{-1}, \dots, k^{-1}, 0, \dots, 0)$ for $1 \le k \le q$ with weights $k(p_k - p_{k+1})$ and $p_{q+1} = 0$. Concavity of $p \mapsto \sum_{r=1}^m p_r^{a_m}$ reduces the inequality $\sum_{r=1}^m p_r^{a_m} \ge 1$ to the extreme points $u^{(k)}$, where it gives $k^{1 - a_m} \ge 1$ for $1 \le k \le m$ and $m k^{-a_m} \ge m q^{-a_m} = 1$ for $m < k \le q$.

Now drop all zero-weight leaves from $\mathcal{T}$. If at most $K$ leaves remain, set $\mathcal{T}' = \mathcal{T}$, which achieves weight at least $W^{a_m}$. If more than $K$ leaves remain, retain the $K$ heaviest leaves and their ancestors to form $\mathcal{T}'$. Because every retained leaf has integer multiplicity $w(y) \ge 1$, the resulting $m$-ary subtree has at most $K$ leaves and total weight at least $K$. In both cases the bound holds.

## Lower Bound for Any Finite Code

Let $1 < D \le q/m$ and $0 \le \gamma < \log m$. Let $C \subseteq \mathbb{Z}_q^n$ be any finite code of size $M = R^n$ with uniform input $X \sim \mathrm{Unif}(C)$, not necessarily separated. Fix an integer $t \in \{0, \dots, n\}$.

In Phase 1, covering depths $0 \le i < t$, use a single state. At each depth $i < t$, choose an $m$-element subset $A_i \subset \mathbb{Z}_q$, bet $D$ on $A_i$ and $(q - mD)/(q - m) \ge 0$ on $\mathbb{Z}_q \setminus A_i$, and loop all transitions back to the single state. Averaging over independent uniform $m$-subsets $A_0, \dots, A_{t-1}$ gives $\mathbb{E}[|C_t|] = M (m/q)^t$ for $C_t = \{x \in C \mid x_i \in A_i \text{ for all } i < t\}$. Fix a deterministic choice with $|C_t| \ge \lceil M (m/q)^t \rceil$.

In Phase 2, covering depths $t \le i < n$, let $w(y)$ be the multiplicity of each length-$(n-t)$ suffix $y$ in $C_t$, so $\sum_y w(y) = |C_t|$. Set
$$
K = \left\lfloor \exp\!\left(\frac{\gamma t}{1 - \gamma/\log m}\right) \right\rfloor \ge 1.
$$
Apply the weighted $m$-ary subtree lemma to $w$ on $\mathbb{Z}_q^{n-t}$ with leaf cap $K$ to obtain an $m$-ary subtree $\mathcal{T}'$ with at most $K$ leaves and total weight at least $\min(K, |C_t|^{a_m})$. At every internal node of $\mathcal{T}'$, bet $D$ on its active children (at most $m$ letters) and distribute the remaining wager mass nonnegatively on the other letters. Route all departures to any active state at the next depth so that no sink state is needed.

To verify the state budget $\lceil e^{\gamma i} \rceil$ at depth $i = t + j$ with $0 \le j \le n - t$, note that $\mathcal{T}'$ has at most $\min(m^j, K)$ active nodes at suffix depth $j$. By definition of $K$, $\log K \le \gamma(t + \log_m K)$, so $K \le e^{\gamma(t + \log_m K)}$. For $j \ge \log_m K$, we have $\min(m^j, K) = K \le e^{\gamma(t + j)}$. For $0 \le j < \log_m K$, since $\gamma < \log m$ implies $m e^{-\gamma} > 1$,
$$
m^j e^{-\gamma(t + j)} = (m e^{-\gamma})^j e^{-\gamma t} < (m e^{-\gamma})^{\log_m K} e^{-\gamma t} = K e^{-\gamma(t + \log_m K)} \le 1,
$$
so $\min(m^j, K) = m^j < e^{\gamma(t + j)}$. Thus the rule is feasible at every depth.

Every word in $C_t$ whose suffix lies in $\mathcal{T}'$ receives wager $D$ at all $n$ steps, giving
$$
V_n(\mathrm{Unif}(C)) \ge \frac{D^n}{M} \min\!\left(K, |C_t|^{a_m}\right).
$$
Equating $\gamma t / (1 - \gamma/\log m)$ and $a_m(\log M - t \log(q/m))$ cancels $a_m$ via $a_m \log(q/m) = (1 - a_m)\log m$ and yields
$$
t^* = \left\lfloor \frac{1 - \gamma/\log m}{\gamma + \log(q/m)} \log M \right\rfloor.
$$
Whenever $R \le (q/m) e^\gamma$, we have $0 \le t^* \le n$ and $n^{-1} \log \min(K, |C_{t^*}|^{a_m}) = \frac{\gamma}{\gamma + \log(q/m)} \log R - O(1/n)$. When $R > (q/m) e^\gamma$, the right-hand side below is nonpositive while $V_n \ge 1$ holds trivially. For the heptagon at $D=3$, $m=2$ and $\gamma=\log(T/3)$ this gives positive exponential gain below $3^{1+\gamma/\log(7/2)}=3.27683199\ldots$. This conclusion needs no random ordering of the input code.

Therefore for every sequence of finite codes with $|C_n|^{1/n} \to R$,
$$
\liminf_{n \to \infty} \frac{1}{n} \log V_n(\mathrm{Unif}(C_n)) \ge \left(\log D - \frac{\log(q/m)}{\gamma + \log(q/m)} \log R\right)_+.
$$
This lower bound is strictly positive for all
$$
R < R_{\mathrm{no\text{-}go}}^{(q, m)}(D, \gamma) = D^{1 + \gamma/\log(q/m)}.
$$

## Two-Sided Finite Exponent Bounds for Separated Codes

Let $\mathcal{S}_n$ denote the family of all separated codes in $C_q^{\boxtimes n}$, and define
$$
\eta_q(D, \gamma) = \liminf_{n \to \infty} \min_{C \in \mathcal{S}_n} \frac{1}{n} \log V_n(\mathrm{Unif}(C)).
$$

For the upper bound, let $B \subseteq \mathbb{Z}_q^d$ be any separated base code of size $R^d$ with $R \le \Theta(C_q)$. By the WIDTH translated-tree construction, almost surely there is a realization whose length-$jd$ path sets $C^{(j)} \in \mathcal{S}_{jd}$ satisfy
$$
\limsup_{j \to \infty} \frac{1}{jd} \log V_{jd}\!\left(\mathrm{Unif}(C^{(j)})\right) \le (\log D + \gamma - \log R)_+.
$$
For an arbitrary length $n = jd + r$ with $0 \le r < d$, pad each word of $C^{(j)}$ with $r$ fixed zeros to form $C_n = C^{(j)} \times \{0\}^r \in \mathcal{S}_n$. Because each padded coordinate multiplies any wager product by at most $D$, we have $V_n(\mathrm{Unif}(C_n)) \le D^r V_{jd}(\mathrm{Unif}(C^{(j)}))$. Dividing logs by $n$, letting $n \to \infty$, and then taking $R \uparrow \Theta(C_q)$ yields
$$
\eta_q(D, \gamma) \le \limsup_{n \to \infty} \min_{C \in \mathcal{S}_n} \frac{1}{n} \log V_n(\mathrm{Unif}(C)) \le (\log D + \gamma - \log \Theta(C_q))_+.
$$

For the lower bound, supermultiplicativity gives $|C| \le \alpha(C_q^{\boxtimes n}) \le \Theta(C_q)^n$ for every $C \in \mathcal{S}_n$. Substituting $R \le \Theta(C_q)$ into the codewise lower bound gives, for every integer $m \ge 2$ with $1 < D \le q/m$ and every $0 \le \gamma < \log m$,
$$
\left(\log D - \frac{\log(q/m)}{\gamma + \log(q/m)} \log \Theta(C_q)\right)_+ \le \eta_q(D, \gamma) \le (\log D + \gamma - \log \Theta(C_q))_+.
$$

At the exact vertex value $D = q/m$, the lower-bound threshold $R_{\mathrm{no\text{-}go}}^{(q, m)}(q/m, \gamma) = (q/m) e^\gamma$ matches the upper-bound threshold $D e^\gamma$ for every $0 \le \gamma < \log m$, and the two-sided bound simplifies to
$$
\frac{\log(q/m)}{\gamma + \log(q/m)} \big(\log(q/m) + \gamma - \log \Theta(C_q)\big)_+ \le \eta_q(q/m, \gamma) \le \big(\log(q/m) + \gamma - \log \Theta(C_q)\big)_+.
$$
In particular, $\eta_q(q/m, \gamma) = 0$ if and only if $\gamma \le \log(\Theta(C_q) m / q)$.

## Specialization to $C_7$ and Equivalence with Programs Accepting Three Letters per State

Set $q = 7$, $m = 3$, $D = 7/3$, $T = \vartheta(C_7) \approx 3.31767$, and $\gamma = \log(T/D) = \log(3T/7) \approx 0.351964 < \log 3$. Since $\log(7/3) + \gamma = \log T$, the two-sided bound becomes
$$
\frac{\log(7/3)}{\log T} \log\frac{T}{\Theta(C_7)} \le \eta_7(7/3, \log(3T/7)) \le \log\frac{T}{\Theta(C_7)},
$$
where the lower-bound prefactor is $\log(7/3)/\log T \approx 0.706516 > 0$.

At $D = 7/3$ on $\mathbb{Z}_7$, the wager polytope $\{f \in [0, 7/3]^7 \mid \sum_{a \in \mathbb{Z}_7} f(a) = 7\}$ has as its extreme points exactly the $\binom{7}{3} = 35$ vectors $(7/3)\mathbf{1}_S$ with $|S| = 3$. Because no path visits any depth-state pair $(i, s)$ twice, the expected payoff is separately linear in each local wager vector and therefore attains its maximum at a vertex rule. Such a rule is a deterministic layered program $P$ of width at most $\lceil e^{\gamma i} \rceil$ at depth $i$ with three active letters per state (their target states may coincide), accepting a word $x \in \mathbb{Z}_7^n$ when every transition follows an active letter.

Let $H(P, C)$ be the number of codewords in $C$ accepted by $P$. Each accepted codeword contributes $(7/3)^n$ and each rejected codeword contributes $0$, so
$$
V_n(\mathrm{Unif}(C)) = \max_P \frac{H(P, C)}{|C| (3/7)^n},
$$
where $|C|(3/7)^n$ is the uniform hit count. Combining this identity with the two-sided bound proves that $\Theta(C_7) = \vartheta(C_7)$ holds if and only if
$$
\liminf_{n \to \infty} \min_{C \in \mathcal{S}_n} \frac{1}{n} \log \max_P \frac{H(P, C)}{|C|(3/7)^n} = 0,
$$
meaning that there exist arbitrarily long separated codes on which the worst deterministic program accepting three letters per state of width $\lceil e^{\gamma i} \rceil$ achieves only subexponential excess over the uniform hit count.

## Calibration on $C_5$

On $C_5$, the exact capacity is $\Theta(C_5) = \vartheta(C_5) = \sqrt{5} \approx 2.23607$.

For $m = 2$, we have $q/m = 5/2 > \sqrt{5}$, so $D = 5/2$ already exceeds capacity at $\gamma = 0$. For any $1 < D < \sqrt{5}$ with $\gamma = \log(\sqrt{5}/D) \in (0, \log 2)$ (requiring $D > \sqrt{5}/2$), the ratio $\log D / \log(5/2)$ is strictly less than $1$, so
$$
R_{\mathrm{no\text{-}go}}^{(5, 2)}(D, \log(\sqrt{5}/D)) = D^{1 + \log(\sqrt{5}/D)/\log(5/2)} < \sqrt{5}.
$$
At $D = 2$ and $\gamma = \log(\sqrt{5}/2) \approx 0.11157$, this gives $R_{\mathrm{no\text{-}go}}^{(5, 2)} \approx 2.17613 < \sqrt{5}$, ruling out $\alpha(C_5) = 2$ while remaining strictly below the capacity achieved by $\alpha(C_5^{\boxtimes 2}) = 5$.

For $m = 3$, the vertex value $D = 5/3 \approx 1.66667$ lies strictly below $\sqrt{5}$. For every $0 \le \gamma < \log 3$, the exact-vertex two-sided bound reads
$$
\frac{\log(5/3)}{\gamma + \log(5/3)} \big(\log(5/3) + \gamma - \log\sqrt{5}\big)_+ \le \eta_5(5/3, \gamma) \le \big(\log(5/3) + \gamma - \log\sqrt{5}\big)_+,
$$
so both bounds vanish simultaneously at the critical width $\gamma_c = \log(3/\sqrt{5}) \approx 0.29389 < \log 3$. At $\gamma = \gamma_c$, the threshold $R_{\mathrm{no\text{-}go}}^{(5, 3)}(5/3, \gamma_c) = \sqrt{5}$ matches $\Theta(C_5)$ exactly, confirming that every code of rate $R < \sqrt{5}$ has positive exponent while the translated tree on $\alpha(C_5^{\boxtimes 2}) = 5$ achieves exponent $0$.
