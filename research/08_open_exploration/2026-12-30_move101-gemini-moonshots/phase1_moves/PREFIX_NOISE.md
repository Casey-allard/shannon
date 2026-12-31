# Simultaneous Rényi divergence bounds for translated tree codes

[Walk gain](WALK_GAIN.md) left a test using adaptive changes to a noisy
observation. We can evaluate its best asymptotic guarantee. Even
after optimizing over the entire observation channel, that test has
zero guaranteed linear payoff at the original parameters. The proof
constructs actual separated codes and also handles correlated noise.

[Peak masks](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PEAK_MASKS.md)
had a common list size at each prefix. Here noise probabilities can
differ at every word. Dividing by the largest prefix likelihood
along each noise path controls all orders in one construction.
The output approximation problem is related to
[Rényi resolvability](https://arxiv.org/abs/1707.00810).
We need both zero-error separation and an estimate valid for
every noise in a prescribed family.

Let $D_r(a\Vert b)=(r-1)^{-1}\log\sum a^r b^{1-r}$ with the usual
limits of relative entropy at one and log maximum likelihood ratio
at infinity. We use $H_r$ for Rényi entropy with the same endpoints.

Let $C \subseteq \mathbb{Z}_7^d$ be a base code of block length $d \ge 1$ and size $B = |C| \ge 1$. For an integer depth $m \ge 1$ and total length $n = dm$, form a random depth-$m$ tree code $\mathcal{T} \subseteq \mathbb{Z}_7^n$ of size $B^m$ by the following rule. Start with $\mathcal{T}_0 = \{\varepsilon\} \subseteq \mathbb{Z}_7^0$, and for each $t = 0, \dots, m-1$ and each prefix $x \in \mathcal{T}_t$, draw an independent uniform shift $S_x \sim \mathrm{Unif}(\mathbb{Z}_7^d)$ and set the children of $x$ in $\mathcal{T}_{t+1}$ to be $\{(x, c + S_x) : c \in C\}$. Let $\mathcal{T} = \mathcal{T}_m$ be the set of leaves, $u_{\mathcal{T}} = \mathrm{Unif}(\mathcal{T})$, and $U = \mathrm{Unif}(\mathbb{Z}_7^n)$. If $C$ is separated in $C_7^{\boxtimes d}$, then $\mathcal{T}$ is separated in $C_7^{\boxtimes n}$ by the first block where two paths differ.

All logarithms are natural. For a noise law $q$ on $\mathbb{Z}_7^n$, let $p_q = u_{\mathcal{T}} * q$ be the output distribution of $X + Z$ for $(X, Z) \sim u_{\mathcal{T}} \otimes q$, and let $q_{:td}$ be the marginal of $q$ on the first $td$ coordinates (with $q_{:0}(\varepsilon) = 1$). Define the prefix-maximum functional
$$
M_q(z) := \max_{0 \le t \le m} \left(\frac{7^d}{B}\right)^t q_{:td}(z_{:td}), \qquad z \in \mathbb{Z}_7^n,
$$
and for $r \in (1, \infty)$ set
$$
Z_r(q) := \mathbb{E}_{Z \sim q}\bigl[M_q(Z)^{r-1}\bigr], \qquad
L_r(\mathcal{T}, q) := \sup_{V} \left\{ D(p_V \| U) - \frac{r}{r-1} D(V \| u_{\mathcal{T}} \otimes q) \right\},
$$
where $V$ ranges over joint laws of $(X', Z')$ with first marginal $u_{\mathcal T}$ on $\mathcal{T} \times \mathbb{Z}_7^n$ and $p_V$ is the law of $X' + Z'$. Define the endpoints $L_1(\mathcal{T}, q) := D(p_q \| U)$ and $L_\infty(\mathcal{T}, q) := \sup_V \{D(p_V \| U) - D(V \| u_{\mathcal{T}} \otimes q)\}$.

---

## Theorem

Let $\mathcal{Q}$ be any predeclared family of $N = |\mathcal{Q}| \ge 1$ (possibly correlated) probability distributions on $\mathbb{Z}_7^n$, and set
$$
F := \frac{1}{2}(m+1)^2 B \log(2 m N 7^n) \le \frac{1}{2}(m+1)^2 7^d \log(2 m N 7^n).
$$
With probability at least $1/2$, the random tree code $\mathcal{T}$ satisfies simultaneously for every $q \in \mathcal{Q}$ and every $r \in (1, \infty)$:
$$
\frac{1}{r-1}\log Z_r(q) - \log(m+1)
\;\le\; L_r(\mathcal{T}, q)
\;\le\; D_r(p_q \| U)
\;\le\; \frac{1}{r-1}\log Z_r(q) + \log F.
$$
At the endpoints $r = 1$ and $r = \infty$, simultaneously for every $q \in \mathcal{Q}$ we have
$$
\mathbb{E}_q[\log M_q] - \log(m+1)
\;\le\; D(p_q \| U)
\;\le\; \mathbb{E}_q[\log M_q] + \log F,
$$
$$
\log \max_{z \in \mathrm{supp}(q)} M_q(z) - \log(m+1)
\;\le\; L_\infty(\mathcal{T}, q)
\;\le\; D_\infty(p_q \| U)
\;\le\; \log \max_{z \in \mathrm{supp}(q)} M_q(z) + \log F.
$$

### Remark (Prefix Rényi entropy)
For $r \in (1, \infty)$, let $H_r(q_{:td}) = \frac{1}{1-r}\log \sum_u q_{:td}(u)^r$. Since $\max_{0 \le t \le m} a_t^{r-1} \le \sum_{t=0}^m a_t^{r-1} \le (m+1)\max_{0 \le t \le m} a_t^{r-1}$ for $a_t \ge 0$,
$$
\max_{0 \le t \le m}\bigl(td\log 7 - t\log B - H_r(q_{:td})\bigr)
\;\le\; \frac{1}{r-1}\log Z_r(q)
\;\le\; \max_{0 \le t \le m}\bigl(td\log 7 - t\log B - H_r(q_{:td})\bigr) + \frac{\log(m+1)}{r-1}.
$$
At $r = \infty$, $\log \max_{z \in \mathrm{supp}(q)} M_q(z) = \max_{0 \le t \le m}\bigl(td\log 7 - t\log B - H_\infty(q_{:td})\bigr)$ with no additional gap.

---

## Proof

### 1. Subprobability normalization and conditional Bernstein

For each $q \in \mathcal{Q}$, note that $M_q(z) \ge 1$ (from $t = 0$) and define the subprobability weight
$$
w_q(z) := \frac{q(z)}{M_q(z)}, \qquad z \in \mathbb{Z}_7^n.
$$
For every depth $0 \le t \le m$ and every prefix $u \in \mathbb{Z}_7^{td}$, its prefix marginal $w_{q, :td}(u) := \sum_{v \in \mathbb{Z}_7^{(m-t)d}} w_q(u, v)$ satisfies
$$
w_{q, :td}(u)
= \sum_{v \in \mathbb{Z}_7^{(m-t)d}} \frac{q(u, v)}{M_q(u, v)}
\le \sum_{v \in \mathbb{Z}_7^{(m-t)d}} \frac{q(u, v)}{(7^d/B)^t q_{:td}(u)}
= \left(\frac{B}{7^d}\right)^t
$$
(with the bound trivial if $q_{:td}(u) = 0$).

Fix $q \in \mathcal{Q}$ and $y \in \mathbb{Z}_7^n$. For $0 \le t \le m$, define
$$
W_t(y) := \left(\frac{7^d}{B}\right)^t \sum_{x \in \mathcal{T}_t} w_{q, :td}(y_{:td} - x),
$$
so $W_0(y) = w_{q, :0}(\varepsilon) \le 1$ and $W_m(y) = 7^n (u_{\mathcal{T}} * w_q)(y)$. Let $\mathcal{F}_t$ be the $\sigma$-algebra generated by the tree shifts at depths strictly less than $t$. Then $W_{t+1}(y) = \sum_{x \in \mathcal{T}_t} A_x$, where
$$
A_x := \left(\frac{7^d}{B}\right)^{t+1} \sum_{c \in C} w_{q, :(t+1)d}\bigl(y_{:(t+1)d} - (x, c + S_x)\bigr)
$$
are conditionally independent given $\mathcal{F}_t$. For each parent the following estimates hold.
- **Conditional mean.** Since $y_{td:(t+1)d} - (c + S_x) \sim \mathrm{Unif}(\mathbb{Z}_7^d)$ for each $c \in C$,
  $$
  \mathbb{E}[A_x \mid \mathcal{F}_t]
  = \left(\frac{7^d}{B}\right)^{t+1} \cdot B \cdot 7^{-d} \sum_{u' \in \mathbb{Z}_7^d} w_{q, :(t+1)d}(y_{:td} - x, u')
  = \left(\frac{7^d}{B}\right)^t w_{q, :td}(y_{:td} - x),
  $$
  so $\mathbb{E}[W_{t+1}(y) \mid \mathcal{F}_t] = W_t(y)$.
- **Boundedness and variance.** Each of the $B$ terms in $A_x$ is at most $(7^d/B)^{t+1} \cdot (B/7^d)^{t+1} = 1$, hence $0 \le A_x \le B$ and
  $$
  \sum_{x \in \mathcal{T}_t} \mathrm{Var}(A_x \mid \mathcal{F}_t)
  \le \sum_{x \in \mathcal{T}_t} \mathbb{E}[A_x^2 \mid \mathcal{F}_t]
  \le B \sum_{x \in \mathcal{T}_t} \mathbb{E}[A_x \mid \mathcal{F}_t]
  = B W_t(y).
  $$

For completeness, a centered variable bounded in absolute value by B
with variance v has log moment generating function at most
$v a^2/(2(1-aB/3))$ for $0<a<3/B$ by the exponential series
and $j!\ge2\cdot3^{j-2}$ for $j\ge2$. Sum this bound conditionally
and apply exponential Markov with
$a=b/(1+bB/3)$, $b=\sqrt{2\lambda/(B W_t(y))}$.
If $W_t(y)=0$ the next sum is zero almost surely.

Set $\lambda := \log(2 m N 7^n)$. By Bernstein's inequality conditioned on $\mathcal{F}_t$,
$$
\Pr\left(W_{t+1}(y) - W_t(y) \ge \sqrt{2 B W_t(y) \lambda} + \frac{B \lambda}{3} \,\middle|\, \mathcal{F}_t\right) \le e^{-\lambda}.
$$
Whenever the complementary event holds, using $\frac{1}{3} < \frac{1}{2}$ gives
$$
W_{t+1}(y) \le W_t(y) + \sqrt{2 B W_t(y) \lambda} + \frac{B \lambda}{2} = \left(\sqrt{W_t(y)} + \sqrt{\frac{B\lambda}{2}}\right)^2,
$$
and thus $\sqrt{W_{t+1}(y)} \le \sqrt{W_t(y)} + \sqrt{B\lambda/2}$.

By a union bound over all $t \in \{0, \dots, m-1\}$, $q \in \mathcal{Q}$, and $y \in \mathbb{Z}_7^n$, all events hold simultaneously with probability at least $1 - m N 7^n e^{-\lambda} = 1/2$. On this event, telescoping from $t = 0$ to $m$ yields
$$
\sqrt{W_m(y)} \le 1 + m\sqrt{\frac{B\lambda}{2}} \le (m+1)\sqrt{\frac{B\lambda}{2}},
$$
since $B \ge 1$ and $\lambda \ge \log 14 > 2$. Squaring gives
$$
W_m(y) = 7^n (u_{\mathcal{T}} * w_q)(y) \le \frac{1}{2}(m+1)^2 B \log(2 m N 7^n) = F
$$
simultaneously for all $q \in \mathcal{Q}$ and $y \in \mathbb{Z}_7^n$.

---

### 2. Upper bound on $D_r(p_q \| U)$ via pointwise Hölder

Condition on the good event above and fix $q \in \mathcal{Q}$ and $r \in (1, \infty)$. Writing $q(z) = w_q(z)^{(r-1)/r} \bigl(q(z) M_q(z)^{r-1}\bigr)^{1/r}$ and applying Hölder's inequality with exponents $\frac{r}{r-1}$ and $r$ to the average over $x \in \mathcal{T}$:
$$
p_q(y)
\le \left(\frac{1}{B^m} \sum_{x \in \mathcal{T}} w_q(y-x)\right)^{(r-1)/r}
    \left(\frac{1}{B^m} \sum_{x \in \mathcal{T}} q(y-x) M_q(y-x)^{r-1}\right)^{1/r}.
$$
Raising both sides to the $r$-th power and multiplying by $7^{n(r-1)}$,
$$
\frac{p_q(y)^r}{U(y)^{r-1}}
= 7^{n(r-1)} p_q(y)^r
\le W_m(y)^{r-1} \left(\frac{1}{B^m} \sum_{x \in \mathcal{T}} q(y-x) M_q(y-x)^{r-1}\right)
\le F^{r-1} \left(\frac{1}{B^m} \sum_{x \in \mathcal{T}} q(y-x) M_q(y-x)^{r-1}\right).
$$
Summing over $y \in \mathbb{Z}_7^n$ gives
$$
\sum_{y \in \mathbb{Z}_7^n} \frac{p_q(y)^r}{U(y)^{r-1}} \le F^{r-1} \mathbb{E}_q\bigl[M_q^{r-1}\bigr] = F^{r-1} Z_r(q).
$$
Taking $\frac{1}{r-1}\log(\cdot)$ yields
$$
D_r(p_q \| U) \le \frac{1}{r-1}\log Z_r(q) + \log F.
$$
Letting $r \to 1^+$ and $r \to \infty$ (on the finite space $\mathbb{Z}_7^n$) gives the $r = 1$ and $r = \infty$ upper bounds.

---

### 3. Variational ordering $L_r(\mathcal{T}, q) \le D_r(p_q \| U)$

For any $r \in (1, \infty)$ and any trial joint law $V$ on $\mathcal{T} \times \mathbb{Z}_7^n$ with output law $p_V$, data processing gives $D(p_V \| p_q) \le D(V \| u_{\mathcal{T}} \otimes q)$. By Jensen's inequality,
$$
D(p_V \| U) - \frac{r}{r-1} D(V \| u_{\mathcal{T}} \otimes q)
\le D(p_V \| U) - \frac{r}{r-1} D(p_V \| p_q)
= \frac{1}{r-1} \sum_{y} p_V(y) \log \frac{p_q(y)^r}{p_V(y) U(y)^{r-1}}
\le \frac{1}{r-1} \log \sum_y \frac{p_q(y)^r}{U(y)^{r-1}}
= D_r(p_q \| U).
$$
Taking the supremum over $V$ yields $L_r(\mathcal{T}, q) \le D_r(p_q \| U)$. Similarly, for $r = \infty$, $D(p_V \| U) - D(V \| u_{\mathcal{T}} \otimes q) \le D(p_V \| U) - D(p_V \| p_q) = \mathbb{E}_{p_V}[\log(p_q / U)] \le D_\infty(p_q \| U)$.

---

### 4. Lower bound on $L_r(\mathcal{T}, q)$

This bound holds deterministically for every depth-$m$ tree $\mathcal{T}$ with $|\mathcal{T}_t| = B^t$. Fix $q \in \mathcal{Q}$ and $r \in (1, \infty)$, and define the tilted noise law
$$
q'(z) := \frac{q(z) M_q(z)^{r-1}}{Z_r(q)}, \qquad z \in \mathbb{Z}_7^n.
$$
Take the trial law $V = u_{\mathcal{T}} \otimes q'$, with output distribution $p_{q'} = u_{\mathcal{T}} * q'$. Then
$$
D(V \| u_{\mathcal{T}} \otimes q) = D(q' \| q) = (r-1)\mathbb{E}_{q'}[\log M_q] - \log Z_r(q).
$$
Define the test function $\Phi : \mathbb{Z}_7^n \to [1, \infty)$ by
$$
\Phi(y) := \max_{0 \le t \le m} \max_{x \in \mathcal{T}_t} h_t(x, y), \qquad h_t(x, y) := \left(\frac{7^d}{B}\right)^t q_{:td}(y_{:td} - x).
$$
1. **Pointwise domination.** For every leaf $x \in \mathcal{T}$ and every $z \in \mathbb{Z}_7^n$, each prefix $x_{:td}$ lies in $\mathcal{T}_t$, so
   $$
   \Phi(x + z) \ge \max_{0 \le t \le m} h_t(x_{:td}, x + z) = M_q(z).
   $$
   Hence $\mathbb{E}_{p_{q'}}[\log \Phi] = \mathbb{E}_{X \sim u_{\mathcal{T}}, Z' \sim q'}[\log \Phi(X + Z')] \ge \mathbb{E}_{q'}[\log M_q]$.
2. **$L^r(U)$ moment bound.** Bounding the maximum by the sum over levels and prefixes,
   $$
   \mathbb{E}_U[\Phi^r] \le \sum_{t=0}^m \sum_{x \in \mathcal{T}_t} \mathbb{E}_U\bigl[h_t(x, \cdot)^r\bigr].
   $$
   For each $t$ and $x \in \mathcal{T}_t$, since $Y_{:td} - x \sim \mathrm{Unif}(\mathbb{Z}_7^{td})$ under $Y \sim U$,
   $$
   \mathbb{E}_U\bigl[h_t(x, \cdot)^r\bigr]
   = 7^{-td} \sum_{u \in \mathbb{Z}_7^{td}} \left(\frac{7^d}{B}\right)^{tr} q_{:td}(u)^r
   = B^{-t} \mathbb{E}_{Z \sim q}\left[\left(\left(\frac{7^d}{B}\right)^t q_{:td}(Z_{:td})\right)^{r-1}\right]
   \le B^{-t} Z_r(q).
   $$
   Summing over $|\mathcal{T}_t| = B^t$ prefixes and $m+1$ levels gives $\mathbb{E}_U[\Phi^r] \le (m+1) Z_r(q)$.

By the Donsker–Varadhan variational inequality applied to $r \log \Phi$,
$$
D(p_{q'} \| U)
\ge \mathbb{E}_{p_{q'}}[r \log \Phi] - \log \mathbb{E}_U[\Phi^r]
\ge r \mathbb{E}_{q'}[\log M_q] - \log Z_r(q) - \log(m+1).
$$
Subtracting $\frac{r}{r-1} D(q' \| q) = r \mathbb{E}_{q'}[\log M_q] - \frac{r}{r-1}\log Z_r(q)$, the $\mathbb{E}_{q'}[\log M_q]$ terms cancel identically:
$$
L_r(\mathcal{T}, q)
\ge D(p_{q'} \| U) - \frac{r}{r-1} D(q' \| q)
\ge \frac{1}{r-1}\log Z_r(q) - \log(m+1).
$$

Finally, we obtain the endpoint bounds.
- At $r = 1$, testing $D(p_q \| U)$ directly against $\log \Phi$ (with $\mathbb{E}_U[\Phi] \le m+1$) gives $D(p_q \| U) \ge \mathbb{E}_q[\log M_q] - \log(m+1)$.
- At $r = \infty$, since $\frac{r}{r-1} > 1$ and $D(V \| u_{\mathcal{T}} \otimes q) \ge 0$, we have $L_\infty(\mathcal{T}, q) \ge L_r(\mathcal{T}, q)$ for all $r > 1$. Letting $r \to \infty$ gives $L_\infty(\mathcal{T}, q) \ge \log \max_{z \in \mathrm{supp}(q)} M_q(z) - \log(m+1)$. $\square$

## All independent noises on one tree

Allow a different law at every site. One tree works for the entire
continuum of products and all orders, increasing the upper bound
by only a constant after using a grid of size $\exp(O(n\log n))$.
Round each letter probability upward using the grid
$7^{-2n}\exp(j/n)$ starting at $j=0$ and ending at the first
point at least one. Use its first point also for zeros. Renormalize
each marginal. The normalizer is at most $e^{1/n}+7^{1-2n}$.
This gives at most $(2+2n^2\log7)^{7n}$ possible products.

For a word containing no letter of original probability below
$7^{-2n}$ the ratio of rounded to original probability on any
prefix is between $e^{-2}$ and e, since
$n7^{1-2n}\le1$. Thus $w_q$ there is at most $e^3$ times its
rounded counterpart. On all other words $w_q\le7^{-2n}$.
Consequently $W_m(y)\le e^3 F+7^{-n}$ everywhere for all
products at once. Use this bound in pointwise Hölder. Extra
predeclared correlated laws can be included by adjoining them
to the grid.

For example write $R=B^{1/d}$. For **every** collection of
one-site weights $0\le f_i\le1$ with $\sum_a f_i(a)\le7/R$,
the same tree satisfies
$$
 \sum_{x\in\mathcal T}\prod_i f_i(x_i)\le e^3 F+7^{-n}.
$$
Increase the weights to equality in each sum, and take
$q_i(z)=(R/7) f_i(-z)$. Then $M_q=1$ and the left side for
the increased weights is exactly the output density at zero.
In particular this works for two arbitrary letters of weight
one and a third of weight $7/T-2$ when $R\le T$.
For any law p supported on the leaves this gives the simultaneous
entropy constraints
$$
 H(p)\le \sum_i \mathbb E_p[-\log f_i(X_i)]+\log(e^3 F+7^{-n})
$$
by the finite log-sum inequality.

## Exact asymptotic tradeoff for a memoryless channel

Put $S_r=7\exp(-H_r(q_0))$ for a single-letter law $q_0$ and
$q=q_0^{\otimes n}$. For arbitrary input p define $L_r(p,q)$
as above with first marginal p, and $J(p)$ as the maximum
conditional entropy of a second word given the first in a
coupling of p with itself supported on confusable pairs including
equality. For every $1\le r\le\infty$,
$$
 \boxed{\inf_{n,p}\frac{L_r(p,q)+J(p)}{n}
 =\inf_{n,C}\frac{D_r(u_C*q\Vert U)}{n}
 =\max\{0,\log(S_r/\Theta(C_7))\}.}
$$
The second infimum uses nonempty separated codes.

Indeed $L_r\ge0$ by the reference channel. For finite r use
independent noise with probabilities proportional to $q(z)^r$.
The output entropy is at most the input entropy plus the new
noise entropy. Substitution gives
$L_r(p,q)\ge n\log S_r-H(p)$, also at one by direct addition
of entropies and at infinity by a deterministic mode of q.
By [the clock construction](WALK_GAIN.md#4-the-exact-price-of-a-two-step-construction)
there is a separated set of expected size at least
$\exp(H(p)-J(p))$. Thus any trial law gives the finite guarantee
$$
 \alpha_n\ge S_r^n\exp[-L_r(p,q)-J(p)].
$$
A trial channel alone provides a lower bound on the supremum
and does not certify this construction. For separated inputs
$J=0$ and the variational ordering gives the second lower bound.

Conversely take base codes with $R\to\Theta(C_7)$ and $d\to\infty$,
and use the simultaneous trees above with $m\to\infty$.
For fixed $r>1$ the prefix entropy display gives
$n\max(0,\log(S_r/R))$ up to $O_r(\log(m+1))$.
At infinity the maximum is exact. At one, $\log M_q$ is the
maximum of partial sums of independent bounded increments
$\log(7/R)+\log q_0(Z_i)$ on the support, at the block endpoints.
Its mean differs from the maximum of the mean sums by at most
$O_{q_0}(\sqrt n)$ by the $L^2$ martingale maximal inequality
on the centered sums. The remaining error $\log(e^3 F+7^{-n})$
is $O(d+\log n)=o(n)$. This proves both equalities, on one
sequence for every fixed order and memoryless law.

## The adaptive test and its boundary

Take $q_0=(u,1,u)/s$ on $-1,0,1$ with $u=1/(2\cos(\pi/7))$,
$s=1+2u=7/T$, $T=\vartheta(C_7)$. At $r=21/10$ the
[adaptive score](WALK_GAIN.md#5-adaptive-queries-with-a-cost-for-changing-the-channel)
on any tree of queries is bounded by $(22/21)L_r(p,q)$.
After the tree stops, fill every unread coordinate with its
ordinary noisy answer on the **same input**. In coordinate order
the full vector determines the transcript by replaying the
choices. Under reference noise its law given the input is the
ordinary product channel, and under the uniform reference the
transcript has uniform answers at every node. The chain rule
conditional on the input charges exactly the accumulated trial
cost, while forgetting the extra answers cannot increase divergence
from uniform. Conversely a single query can use the whole trial
channel. Random choices independent of the input can be conditioned
on and averaged. The comparison concerns the transcript score
alone and does not absorb a separate terminal posterior gain.

Since $S_{21/10}\le S_3=7\sqrt{(1+2u^3)/s^3}<3$,
even base rate three makes the best score sublinear in the
constructed sequence. The last comparison follows from
$0.55<u<0.56$ and $49(1+2(0.56)^3)<9(2.10)^3$.
The same conclusion holds at every attainable rate above three.
This rules out a linear lower bound on that score for all codes
in this range, including all codes approaching capacity.

At infinity $S_\infty=T$, so the optimal normalized cost is
exactly $\log(T/\Theta(C_7))$. Here, writing $Y=X+Z$ and
$c=-\log u$, direct expansion gives
$$
 L_\infty(p,q)=n\log T-H(p)
   +\max_{Y-X\in\{-1,0,1\}^n}
       \{H(X\mid Y)-c\,\mathbb E d_H(X,Y)\},
$$
with input law p. On separated codes the extra maximum is
nonnegative by the identity channel and is $o(n)$ on the
constructed sequence by the order-infinity bound. The unresolved
part is the extensive hard conflict cost relative to input
entropy. The tree preserves the base rate and does not assume
or establish equality with theta.

## The price of sequential memory

The product estimate admits a causal extension. Let $R=B^{1/d}\ge3$
and $s_*=7/R$, so $2<s_*<3$. Use S internal states. The next position can depend
on time and state. Require every path to read each position
exactly once. At time i and state j choose seven
weights in $[0,1]$ of sum at most $s_*$. Multiply the score
by the weight of the observed symbol, then update the state
deterministically using the time, old state and symbol.
The score starts at one. Sum the final scores over the code.

One sequence of separated codes at any attainable limiting rate
above three satisfies, **simultaneously for every machine**,
$$
 \sum_{x\in\mathcal T}\operatorname{score}(x)
 \le S\exp(O(d+\log n)).
$$
In particular for $d=o(n)$ an exponential score requires
exponentially many states. The machine can be designed after
seeing the code. Its choice of order counts in the machine description.

To prove this, fix the transition tables and the initial state.
The sum is linear in each weight row separately when the others
are fixed, allowing a constant term. Increase every row sum to
$s_*$. An extremum uses permutations of $(1,1,s_*-2,0,0,0,0)$
by shifting mass between fractional entries. There are at most
$N_S=S(105 n S^7)^{nS}$ such machines.
For each define a noise law by generating the negative of the
symbols using these rows divided by $s_*$ and the given state
transitions, placing each generated symbol at its chosen position.
In any fixed set of k positions each specified assignment has
probability at most $s_*^{-k}$. Induct backwards on the read
tree. If the next position is constrained, only its prescribed
symbol contributes and it costs at most $1/s_*$. Otherwise
average the child bounds with probabilities summing to one.
Thus even in the original order all length-td prefix probabilities are at most
$s_*^{-td}$, so $M_q=1$. At zero, $W_m(0)$ is exactly the
desired sum since $s_*^n=7^n/B^m$.

For $S=1,\ldots,7^n$ use the conditional Bernstein proof with
$\lambda_S=\log(4m7^{2n}N_S)$ and union bound over S.
Total failure probability is at most $1/4$. This leaves positive
probability even on intersecting the preceding grid event.
Since $\lambda_S=O(n^2 S)$ this proves the bound. For larger S
it is automatic. Random machines with an independent random
tape obey the same expected bound by fixing the tape.

There is a genuine distinction from arbitrary use of the past.
For **any** M-word set an unrestricted reader can score at least
$M^a$, $a=\log(s_*)/\log7$. Induct on depth. If child fractions
are $p_1\ge\cdots\ge p_7$, use full weight on the first two
and the remainder on the third, and optimize the subtrees
separately. It suffices that
$p_1^a+p_2^a+(s_*-2)p_3^a\ge1$.
This concave function attains a minimum on a uniform initial
segment, since the ordered simplex is their convex hull.
The values for lengths 1 and 2 are 1 and $2^{1-a}$, and
for length j at least 3 the value is $s_*j^{-a}\ge1$.

For fixed reading order apply the same recursion to any
$\min(S,M)$ words. At each depth there are at most S prefixes
of these words. Store their identities as states and assign
arbitrary transitions off the chosen set. Hence the best S-state
score is at least $\min(S,M)^a$ on every set, whereas attaining
$M^a$ on the constructed trees requires $S\ge M^a e^{-o(n)}$.

## Maximum codes and observations with clique preimages

There is also a finite statement independent of the tree construction.
On the uniform law of a maximum code, consider a deterministic
query schedule driven by preceding answers, with a random transcript Y
and k queried symbols (k can depend on Y). Suppose that given each
transcript the queried part of the input lies in a clique. The
unread suffix determines the word and forms a separated code,
so
$$
 H(X\mid Y)\le\mathbb E\log\alpha_{n-k}
 \le\log\alpha_n-\mathbb E k\log3
$$
by adjoining triples on k sites. For the unflagged transcript
with one answer symbol per queried site put $h=H(Y\mid X)$,
$w$ the expected number of nonzero steps, and $d_Y$ divergence
from the tree with uniform answers. Then
$d_Y\le\mathbb E k\log(7/3)-h$ and the walk cost is
$e=\mathbb E k\log s+cw-h$. The chain rule and the Gibbs
inequality against weights $1,u^{2.1},u^{2.1}$ give
$h-2.1cw\le\mathbb E k\log(1+2u^{2.1})$. Therefore
$$
 (22/21)d_Y-2e
 \le\mathbb E k\left[
 (22/21)\log(7/3)-2\log s+(20/21)\log(1+2u^{2.1})\right]<0
$$
whenever a query occurs with positive probability. The sign follows
by raising the exponentiated bracket to power 21 and using
$(7/3)^{22}(1+2(0.56)^2)^{20}<(2.10)^{42}$.
This last estimate concerns the transcript alone. Additional
flags cannot be counted as free uniform answers.

## Predicting a second word on the same code

The terminal posterior dropped by the transcript score gives
a different test. The reader sees the entire first word, all
the noisy answers and the code before choosing its tables.

Use a tree satisfying the sequential memory estimate with X
uniform on its leaves and $\Delta=n\log T-H(X)$. Fix **any**
set A of k sites, let B now denote the remaining sites, and
draw $Y=X_A+Z$ with independent noise of probabilities
$q=(u,1,u)/s$. For each Y couple two copies of the posterior
on B by the optimizer for
$$
 J_P=\max\{H(X'_B\mid X_B)-c\,\mathbb E d_H(X'_B,X_B)\},
$$
where the two margins equal that posterior and the pair is
confusable throughout B. The maximization is at fixed Y.
Lift to full words by drawing their A parts independently
given Y and their respective B parts from the original
conditionals. Both $(X,Y)$ and $(X',Y)$ have the original law.

Let $b=(Y,X_B)$ in the original coordinate order and
$W_b(x')=\prod_i P(b_i,x'_i)$ where P has unnormalized entries
$1,u,0,0$ at cyclic distances $0,1,2,3$. Then
$$
 \delta=\mathbb E[-\log W_b(X')]-H(X'\mid X,Y)
 = k(2u/s)c-H(X_A\mid X_B,Y)-\mathbb E_Y J_P .
$$
Indeed the conditional entropy of the lift is the conditional
entropy in the chosen coupling plus that of its last draw.
In the notation of [walk gain](WALK_GAIN.md), substitution of
$H(Y\mid X)=k(\log s+(2u/s)c)$ gives
$$
 \Delta = D(p_Y\Vert U_A)+\mathbb E_Y G_1(p_{B|Y})+\delta .
$$
Hence $D(p_Y\Vert U_A)/21\le\delta\le\Delta$ by (2) there
and nonnegativity of the gain.

Let a reader as above score $X'$ using weights of sum at most
$s\le s_*$. Allow additional discrete advice L about the pair.
Conditional on $X,Y,L$ its score function has sum at most
$S\exp(O(d+\log n))$ over the code. The finite log-sum
inequality therefore gives
$$
 \boxed{\mathbb E\log\frac{\operatorname{score}(X')}{W_b(X')}
 \le\delta+\log S+I(X';L\mid X,Y)+O(d+\log n).}
$$
This holds simultaneously for all A and all such readers.
A uniform advantage of $\epsilon n$ with sublinear log state
count and advice information on all such trees of base rate
at least $R_0>3$ would imply
$\Theta(C_7)\le\max(R_0,T e^{-\epsilon})$ by applying the test
to a sequence approaching capacity. This requires a gain on
the specified coupling. A gain only on independent draws
would leave the implication open.

### Conditional predictions under equality

For any reading order chosen by time and state, let
$(p_-,p_0,p_+)$ be the conditional law of the next offset
$X'_i-b_i$ given $X,Y,L$, time and current state. Write E for
the right side of the boxed bound. Choose at each state weights
$u(1-t),1,u(1+t)$ with $t=(p_+-p_-)/2$. Using
$\log(1+x)\ge x-x^2$ for $|x|\le1/2$ gives
$$
 \sum_{\rm steps}\mathbb E (p_+-p_-)^2\le 4E .
$$
Alternatively, when $p_0<1/s$, move the normalized center
probability halfway from $1/s$ to $p_0$, sharing the balance
equally between the two sides. Multiply by s to get feasible
weights since $s<2.2$ and the new center probability is at
least $1/(2s)$. Concavity of log gives an improvement of at
least half the binary divergence from $p_0$ to $1/s$, hence
at least $(p_0-1/s)^2$ by Pinsker. Else keep the original row.
Thus
$$
 \sum_{\rm steps}\mathbb E (1/s-p_0)_+^2\le E .
$$
On A the expected total center mass is exactly $k/s$ by the
$(X',Y)$ marginal, even in adaptive order. Thus the sum of
expected absolute center deviations on A is at most $2\sqrt{kE}$.
By Cauchy–Schwarz the sum of expected total variation distances
on A from q is at most $3\sqrt{kE}$. On B the analogous sum
of distances to the family of symmetric laws with center mass
at least $1/s$ is at most $2\sqrt{(n-k)E}$. To see the latter,
first equalize the two sides and then increase any deficient
center to $1/s$. Under theta equality the trees can be chosen
with $\Delta=o(n)$. With sublinear advice information and
$\log S=o(n)$ both sums are then $o(n)$. No independence across
positions is inferred.
