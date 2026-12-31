# Reversing the check blocks changes the finite exponent

Use the [sequential wager model](WIDTH.md). This tests transfer of the entire regular-source formula. The chosen parameters differ from the ternary threshold.

## Theorem

Let $\Theta = \Theta(C_7)$ and $T = \vartheta(C_7)$ satisfy $3.25 < \Theta \le T < 3.32$, and set $D = 3.3$, $\gamma = 0.41$, and $a = \log 2 / \log 7$. Then $1 < D < T$, $0 < \gamma < a\log\Theta$, and
$$
\limsup_{n\to\infty} \min_{S \subseteq \mathbb{Z}_7^n\text{ sep.}} \frac{1}{n}\log V_n(\mathrm{Unif}(S)) \le 0.3919 < 0.4028 < \log D + \gamma - \log\Theta .
$$

## Strict Numerical Intervals

Using $\log\frac{1+u}{1-u} = 2\sum_{j=0}^{\infty} \frac{u^{2j+1}}{2j+1}$ for $0 < u < 1$, the remainder after the $u^{2m-1}$ term is at most $\frac{2u^{2m+1}}{(2m+1)(1-u^2)}$.

For $x=2,7,3.25,3.3,3.32$ use $u=(x-1)/(x+1)$ and $m=30$.
Rational comparison gives respectively the open intervals
$(0.6930,0.6932)$, $(1.9454,1.9463)$, $(1.1783,1.179)$,
$(1.1936,1.1947)$ and $(1.199,1.2008)$ for their logarithms.
In particular $a\log\Theta>0.6930(1.1783)/1.9463>0.41$.
Also $3.25^5>7^3$ and the Lovász formula gives $3.3<T<3.32$.

## Systematic Separated Base

Choose $k \ge 1$ large enough that $d_1 = 3k$, $d_2 = 2k$, and $d = 5k$ satisfy $\alpha(C_7^{\boxtimes d_2}) \ge r$, where $A \subseteq \mathbb{Z}_7^{d_1}$ has size $|A| = \alpha(C_7^{\boxtimes d_1})$ and
$$
r = \left\lceil \frac{7^{d_1}}{|A|}(d_1\log 7 + 1)\right\rceil .
$$
Such $k$ exists because Fekete's lemma gives $\frac{1}{k}\log r \to 3\log 7 - 3\log\Theta$ and $\frac{1}{k}\log\alpha(C_7^{\boxtimes d_2}) \to 2\log\Theta$, while $5\log\Theta > 3\log 7$.

Drawing $r$ independent uniform translates of $A$ in $\mathbb{Z}_7^{d_1}$, the expected number of uncovered points is $7^{d_1}(1 - |A|/7^{d_1})^r \le 7^{d_1} e^{-d_1\log 7 - 1} = e^{-1} < 1$, so there exist translates $A_1, \dots, A_r$ covering $\mathbb{Z}_7^{d_1}$. Set $A'_j = A_j \setminus \bigcup_{\ell < j} A_\ell$, pick $r$ distinct codewords $c_1, \dots, c_r$ from a maximum separated set in $C_7^{\boxtimes d_2}$, and define $c(u) = c_j$ for $u \in A'_j$. Then $B = \{(u, c(u)) \mid u \in \mathbb{Z}_7^{d_1}\}$ is separated in $C_7^{\boxtimes d}$ because distinct $u, u'$ in the same $A'_j$ are separated in the first $d_1$ coordinates, while $u \in A'_j$ and $u' \in A'_{j'}$ with $j \ne j'$ are separated in the last $d_2$ coordinates.

## Reversed Redundancy Construction

Fix $m \ge 1$. Draw mutually independent uniform random shifts $s_j(x_1, \dots, x_{j-1}) \in \mathbb{Z}_7^{d_2}$ for all $j \in \{1, \dots, m\}$ and all $(x_1, \dots, x_{j-1}) \in (\mathbb{Z}_7^{d_1})^{j-1}$, with a single shift $s_1$ for $j = 1$. For $x = (x_1, \dots, x_m) \in (\mathbb{Z}_7^{d_1})^m$, set $y_j(x) = c(x_j) + s_j(x_1, \dots, x_{j-1}) \in \mathbb{Z}_7^{d_2}$ and
$$
S_m = \big\{(x_1, \dots, x_m, y_m(x), y_{m-1}(x), \dots, y_1(x)) \mid x \in (\mathbb{Z}_7^{d_1})^m\big\} \subseteq \mathbb{Z}_7^{md} .
$$
For distinct $x, x' \in (\mathbb{Z}_7^{d_1})^m$, let $j$ be the smallest index with $x_j \ne x'_j$. Then $(x_1, \dots, x_{j-1}) = (x'_1, \dots, x'_{j-1})$, so $s_j$ is identical for $x$ and $x'$. By separation of $B$ and translation invariance of $C_7^{\boxtimes d_2}$, the pairs $(x_j, y_j(x))$ and $(x'_j, y_j(x'))$ are separated in $C_7^{\boxtimes d}$. Thus $S_m$ is always separated of size $7^{md_1}$.

## Martingale Bound on the First $\lfloor 0.18 m \rfloor$ Reverse Blocks

Fix any betting rule of width $\lceil e^{\gamma i}\rceil$ at depth $i \in \{0, \dots, md-1\}$, and let $P(z)$ denote the product of its $md$ wagers along $z \in \mathbb{Z}_7^{md}$. Let $\mathcal{F}_t = \sigma(s_m, s_{m-1}, \dots, s_{m-t+1})$ for $t \in \{0, \dots, m\}$, with $\mathcal{F}_0$ trivial, and define
$$
M_t = \mathbb{E}\left[\frac{1}{7^{md_1}} \sum_{x \in (\mathbb{Z}_7^{d_1})^m} P(x_1, \dots, x_m, y_m(x), \dots, y_1(x)) \,\middle|\, \mathcal{F}_t\right] .
$$
For each fixed $x$, conditional on $\mathcal{F}_t$, the blocks $y_m(x), \dots, y_{m-t+1}(x)$ are $\mathcal{F}_t$-measurable, while $s_{m-t}(x_1, \dots, x_{m-t-1}), \dots, s_1$ are independent of $\mathcal{F}_t$ and mutually independent uniform on $\mathbb{Z}_7^{d_2}$. Hence $(y_{m-t}(x), \dots, y_1(x))$ is conditionally uniform on $(\mathbb{Z}_7^{d_2})^{m-t}$. Backward induction over the last $(m-t)d_2$ letters, using that every wager has uniform mean $1$, gives
$$
M_t = \frac{1}{7^{md_1}} \sum_{x \in (\mathbb{Z}_7^{d_1})^m} P_{1..md_1}(x)\, P_{md_1+1..md_1+td_2}\big(y_m(x), \dots, y_{m-t+1}(x) \mid q_{md_1}(x)\big) .
$$
In particular, $M_0 = 1$ by backward induction over the $md_1$ uniform letters of $x$, and $M_m = \mathbb{E}_{X \sim \mathrm{Unif}(S_m)}[P(X)]$.

For $t \in \{1, \dots, m\}$, split $x = (w, v)$ with $w \in (\mathbb{Z}_7^{d_1})^{m-t}$ and $v \in (\mathbb{Z}_7^{d_1})^t$, and write $M_t = \sum_w Y_t(w)$ where
$$
Y_t(w) = \frac{1}{7^{md_1}} \sum_{v \in (\mathbb{Z}_7^{d_1})^t} P_{1..md_1}(w, v)\, P_{md_1+1..md_1+td_2}\big(y_m(w, v), \dots, y_{m-t+1}(w, v) \mid q_{md_1}(w, v)\big) .
$$
Given $\mathcal{F}_{t-1}$, the blocks $y_m, \dots, y_{m-t+2}$ are measurable and $y_{m-t+1}(w, v) = c(x_{m-t+1}) + s_{m-t+1}(w)$ depends on the new layer $s_{m-t+1}$ only through the single shift $s_{m-t+1}(w)$. Because the shifts $\{s_{m-t+1}(w)\}_w$ are mutually independent and independent of $\mathcal{F}_{t-1}$, the summands $\{Y_t(w)\}_w$ are conditionally independent given $\mathcal{F}_{t-1}$, with $\sum_w \mathbb{E}[Y_t(w) \mid \mathcal{F}_{t-1}] = M_{t-1}$ by the tower property.

For each $w$, factoring $P_{1..md_1}(w, v) = P_{1..(m-t)d_1}(w)\, P_{(m-t)d_1+1..md_1}(v \mid q_{(m-t)d_1}(w))$ and using $P_{1..(m-t)d_1}(w) \le D^{(m-t)d_1}$, $P_{md_1+1..md_1+td_2} \le D^{td_2}$, and $7^{-td_1}\sum_v P_{(m-t)d_1+1..md_1}(v \mid q_{(m-t)d_1}(w)) = 1$, we obtain
$$
0 \le Y_t(w) \le 7^{-(m-t)d_1} D^{(m-t)d_1 + td_2} = \exp\big(km(3\log D - 3\log 7) + kt(3\log 7 - \log D)\big) = b_t .
$$
The conditional variance of $M_t$ given $\mathcal{F}_{t-1}$ is at most $b_t M_{t-1}$, so Bernstein's inequality yields, except with probability at most $e^{-s}$,
$$
M_t \le M_{t-1} + \sqrt{2 s b_t M_{t-1}} + \frac{s b_t}{3} \le \big(\sqrt{M_{t-1}} + \sqrt{s b_t}\big)^2 .
$$

For fixed transitions, $\mathbb{E}_{X \sim \mathrm{Unif}(S_m)}[P(X)]$ is separately linear in each depth-state wager table because no path visits a depth twice, so the maximum over all rules is attained on the finite vertex dictionary of the wager polytope. Since $M_t$ depends only on depths $0, \dots, N_t - 1$ where $N_t = md_1 + td_2 = 3km + 2kt$, the log-count $L_t$ of dictionary rules up to depth $N_t$ satisfies $L_t \le C (md)^2 e^{\gamma N_t}$ for a constant $C$ depending only on $D$ and $\gamma$. Taking $s_t = L_t + 2\log m + 10$, the union bound over all $t \in \{1, \dots, t_0\}$ and all dictionary rules has total failure probability at most $m \cdot m^{-2} e^{-10} < 1/2$.

Set $t_0 = \lfloor 0.18 m \rfloor$. For every $t \in \{1, \dots, t_0\}$,
$$
s_t b_t \le C' (md)^2 \exp\big(km(3\log D + 3\gamma - 3\log 7) + kt(3\log 7 - \log D + 2\gamma)\big) .
$$
Since $3\log 7 - \log D + 2\gamma > 3(1.9454) - 1.1947 + 0.82 > 0$, the exponent is maximized at $t \le 0.18 m$, where the coefficient of $km$ is at most
$$
2.82\log D + 3.36\gamma - 2.46\log 7 < 2.82(1.1947) + 3.36(0.41) - 2.46(1.9454) = -0.03903 < 0 .
$$
Hence $\sum_{t=1}^{t_0} \sqrt{s_t b_t} = O(1)$ as $m \to \infty$, so with probability greater than $1/2$ we have $M_{t_0} \le C''$ simultaneously for all dictionary rules. Fix one such realization of $S_m$.

## Deterministic Remainder and Comparison

On the remaining $(m - t_0)d_2$ letters, every wager is at most $D$, so deterministically for every rule
$$
M_m \le D^{(m - t_0)d_2} M_{t_0} \le C'' D^{(m - t_0)2k} .
$$
For any integer $n \ge d$, write $n = md + r$ with $0 \le r < d$ and pad each codeword of $S_m$ with $r$ zeros to form a separated code $\tilde{S}_n \subseteq \mathbb{Z}_7^n$. The extra $r$ letters multiply any wager product by at most $D^d$, so
$$
\limsup_{n\to\infty} \frac{1}{n}\log V_n(\mathrm{Unif}(\tilde{S}_n)) \le \limsup_{m\to\infty} \frac{(m - t_0)2k}{5km}\log D = 0.4(1 - 0.18)\log D = 0.328\log D .
$$
Using the strict intervals above,
$$
0.328\log(3.3) < 0.328(1.1947) = 0.3918616 < 0.3919 ,
$$
whereas the regular-source WIDTH lower exponent satisfies
$$
\log D + \gamma - \log\Theta \ge \log(3.3) + 0.41 - \log(3.32) > 1.1936 + 0.41 - 1.2008 = 0.4028 .
$$
This completes the proof. $\square$
