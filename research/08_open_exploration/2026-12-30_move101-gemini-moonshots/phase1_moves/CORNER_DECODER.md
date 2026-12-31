# A uniform approximation by decoding binary noise

The [matched experiment](OPPOSITE_BITS.md) needed a calibrated
input law. We can dispense with that calibration in the search.
A decoder need only guess bits. The [rival count](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RIVAL_WAVES.md)
examines pairs. This score evaluates guesses separately for each word.
Rare errors are charged according to how many bits are wrong.

For $f:\mathbb Z_7^n\to\{0,1\}^n$ set
$$
 B_x=2^{-n}\sum_{u\in\{0,1\}^n}4^{d_H(f(x+u),u)},\qquad
 \Phi_n(z)=\max_f\sum_x B_x^{-z}.
$$
Write $\alpha_n=\alpha(C_7^{\boxtimes n})$, $L=\Theta(C_7)$.
Put $T=\vartheta(C_7)$. For every integer $z\ge2$ and **every n**,
$$
 \boxed{\alpha_n\le\Phi_n(z)\le\alpha_n(1+2^{1-z})^n.} \tag{1}
$$
In fact every real $z>0$ works. For base $a\ge4$ in place
of 4 the factor becomes $(1+2a^{-z/2})^n$.

A separated code allows perfect guessing on all its translated
corners since their binary boxes are disjoint. This proves the
lower bound. Products of decoders multiply scores, so the limit
$P(z)=\lim_n\Phi_n(z)^{1/n}$ exists and equals the supremum.
Consequently
$$
 P(z)/(1+2^{1-z})\le L\le P(z),\qquad L=\inf_{z\ge2}P(z).
$$
There is no unknown convergence rate in z. There is still an
unbounded length optimization at each z.

## Why paying for each wrong bit works

Fix a decoder and a word distribution p. Let Q maximize
$J(p)=H(Y|X)$ over couplings of p with itself on closed
confusable pairs. Symmetrize by concavity. Given the pair,
choose E uniformly from the intersection of the two output
boxes. Write $U=E-X$ and $d=d_H(X,Y)$. The unchanged sites
have independent fair bits conditional on the pair. Every
changed site has one forced bit, opposite for the two words.
Symmetry and the entropy variational inequality give, in nats,
$$
 \begin{aligned}
 \mathbb E\log B_X
 &\ge (\log a)\mathbb E d_H(f(E),U)-n\log2+H(U|X)\\
 &\ge I(Y;U|X)+\log(\sqrt a/2)\,\mathbb E d .
 \end{aligned} \tag{2}
$$
Here the exponential base in B is a. The cost of steering the
corner to the pair is exactly offset at base four. This does
not assert optimality of four among all possible estimates.

Expand the mutual information in successive Y symbols and retain
only $U_i$ in each summand. Given X and the preceding Y symbols,
the law q of the next increment is ternary. The bit channel W
on increments $-1,0,1$ has Bernoulli parameters $0,1/2,1$.
For $\lambda=\log(\sqrt a/2)$,
$$
 \max_q \left[H(q)-z I(q;W)-z\lambda(1-q_0)\right]
 = \log\max_{0\le v\le1}
 \left[(2/\sqrt a)^z(v^z+(1-v)^z)+(2\sqrt{v(1-v)})^z\right].
$$
Indeed mutual information minimizes the mean row divergence
to a trial Bernoulli law v. Maximize jointly over q,v after
negating and apply the Gibbs formula to q. Use limits at the
endpoints. For integer $z\ge2$ the bracket is convex in
$(2v-1)^2$ by binomial expansion and convexity of
$(1-x)^{z/2}$. Its maximum is $1+2a^{-z/2}$ at $v=1/2$.

For real z use $|2v-1|=\tanh s$. The bracket becomes
$(1+2a^{-z/2}\cosh(zs))/\cosh^z s$. For $s>0$ its derivative
has the sign of
$2a^{-z/2}\sinh((z-1)s)/\sinh s-1$.
For $z\le2$ this is nonpositive. Above two the ratio increases
since $x\coth x$ increases for $x>0$. Thus again only the
endpoints need checking.

Summing over the coordinates in (2) yields
$$
 J(p)-z\mathbb E_p\log B_X\le n\log(1+2a^{-z/2}).
$$
We also have $H(p)-J(p)\le\log\alpha_n$ by the
[hard scaling dual](ADAPTIVE_GAIN.md#a-test-using-only-far-pairs).
Explicitly the maximizing pair has probabilities $b_x b_y$
on allowed pairs. Thus $H(p)-J(p)=2\sum p_x\log(b_x/p_x)
\le 2\log\sum b_x$. The closed energy of normalized b is
$1/(\sum b_x)^2\ge 1/\alpha_n$ by merging adjacent masses.
Finally maximize $H(p)-z\mathbb E_p\log B_X$ over p.
The Gibbs formula gives exactly the log decoder score, proving (1).

## Constructing without first specifying a code

For any nonempty candidate pool A and any decoder, (1) and
Jensen give
$$
 \alpha_n\ge |A|\exp\left(-z\mathbb E_A\log B_X
                         -n\log(1+2^{1-z})\right)
$$
with uniform X on A. In particular pools at rate T and sublinear
mean log cost suffice for equality. The converse holds using
perfect decoding on codes. Exponentially small average error
probability alone does not control this moment. For example
in the linear family in Opposite bits, any decoder must pay
linear mean log cost by the bound on J, taking z equal to four
since log(3T/7) exceeds log(9/8). Yet one decoder has exponentially
small ordinary error probability.

The decoder maximization also has a local weighted form.
For $v_x\ge0$, not all zero, put $p_*=z/(z+1)$ and
$$
 M(v)=2^{-n}\sum_e\min_{b\in\{0,1\}^n}
       \sum_{u\in\{0,1\}^n}v_{e-u}\,4^{d_H(b,u)}.
$$
Then
$$
 \Phi_n(z)^{1/z}=\max_v\frac{\|v\|_{p_*}}{M(v)} .
$$
Indeed $M(v)=\min_f\sum_x v_x B_x$ by separate decisions at
each e. For fixed f maximize the ratio by writing
$v_x B_x/\sum v B$ as a probability and maximizing a strictly
concave power sum. The optimizer has $v_x\propto B_x^{-z-1}$.
This is one way to generate a decoder from nonnegative weights
even when lists are large. A uniform inequality
$M(v)\ge U^{-n/z}\|v\|_{p_*}$ for one z would prove $L\le U$.
Checking a single n does not justify the uniform inequality.

## Adaptive decoding in blocks at base four

Restrict the decoder $f$ on $\mathbb Z_7^n$ to operate in rounds. Before round $t$, it has read a coordinate set $S_{t-1}\subset[n]$ (with $S_0=\emptyset$) and observed $e_{S_{t-1}}=(x+u)_{S_{t-1}}$. From $(S_{t-1},e_{S_{t-1}})$ it deterministically chooses a nonempty unread block $I_t\subseteq[n]\setminus S_{t-1}$ of size at most $k$, reads $e_{I_t}$, and immediately outputs its guess $b_{I_t}\in\{0,1\}^{I_t}$ for $u_{I_t}$ with no access to future coordinates. Let $\Phi_{n,k}(z)$ be the maximum of $\sum_{x\in\mathbb Z_7^n} B_x(f)^{-z}$ over all such $k$-block adaptive decoders, with $\Phi_{0,k}(z)=\Phi_0(z)=1$.

For every $z>0$ and every $n,k\ge 1$,
$$
 \Phi_{n,k}(z) = \max_{\substack{m_1+\dots+m_r=n \\ 1\le m_j\le k}} \prod_{j=1}^r \Phi_{m_j}(z),
 \qquad
 P_k(z) = \lim_{n\to\infty}\Phi_{n,k}(z)^{1/n} = \max_{1\le m\le k}\Phi_m(z)^{1/m}.
$$

To prove the upper bound on $\Phi_{n,k}(z)$, induct on $n$. With no past observations, the first block $I_1$ is a fixed subset of $[n]$ of size $m\le\min(k,n)$, and the first-round guess is a map $f_1$ on $\mathbb Z_7^m$. Write $x=(x_1,x_2)$ and $u=(u_1,u_2)$ across $I_1$ and $I_1^c$. Given $y=x_1+u_1\in\mathbb Z_7^m$, the remaining coordinates are decoded by a $k$-block adaptive decoder $f^{(y)}$ on $\mathbb Z_7^{n-m}$, so
$$
 B_{(x_1,x_2)}(f)
 = 2^{-m}\sum_{u_1\in\{0,1\}^m} 4^{d_H(f_1(x_1+u_1),u_1)} B_{x_2}(f^{(x_1+u_1)})
 = B_{x_1}(f_1)\sum_{u_1\in\{0,1\}^m} p_{x_1}(u_1) B_{x_2}(f^{(x_1+u_1)}),
$$
where $p_{x_1}(u_1)=2^{-m}4^{d_H(f_1(x_1+u_1),u_1)}/B_{x_1}(f_1)$ is a probability law on $\{0,1\}^m$. Since $t\mapsto t^{-z}$ is convex on $(0,\infty)$, Jensen gives
$$
 \sum_{x_2\in\mathbb Z_7^{n-m}} B_{(x_1,x_2)}(f)^{-z}
 \le B_{x_1}(f_1)^{-z}\sum_{u_1\in\{0,1\}^m} p_{x_1}(u_1) \sum_{x_2\in\mathbb Z_7^{n-m}} B_{x_2}(f^{(x_1+u_1)})^{-z}
 \le B_{x_1}(f_1)^{-z}\Phi_{n-m,k}(z).
$$
Summing over $x_1\in\mathbb Z_7^m$ yields $\sum_x B_x(f)^{-z}\le \Phi_m(z)\Phi_{n-m,k}(z)$. Conversely, taking the product of optimal unrestricted decoders on blocks of sizes $m_1,\dots,m_r\le k$ achieves $\prod_j \Phi_{m_j}(z)$, establishing the exact formula for $\Phi_{n,k}(z)$.

For the rate, every partition $m_1+\dots+m_r=n$ with $1\le m_j\le k$ satisfies $\prod_j \Phi_{m_j}(z)\le (\max_{1\le m\le k}\Phi_m(z)^{1/m})^n$. Conversely, if $m_*\in\{1,\dots,k\}$ maximizes $\Phi_m(z)^{1/m}$ and $n=qm_*+r$ with $0\le r<m_*$, then $\Phi_{n,k}(z)\ge \Phi_{m_*}(z)^q\Phi_r(z)$. Taking $n$-th roots and letting $n\to\infty$ gives $P_k(z)=\max_{1\le m\le k}\Phi_m(z)^{1/m}$.

The same argument handles advice depending on $x$. If the decoder is given causal advice revealing the true past symbols $x_{S_{t-1}}$ after each block is guessed, then $f^{(x_1+u_1)}$ may depend on $(x_1,u_1)$ while remaining independent of $x_2$, so the induction step and exact value $\Phi_{n,k}(z)$ are unchanged. If instead the decoder receives global advice $a(x)\in\mathcal A$ depending on the entire word $x$, selecting a $k$-block adaptive decoder $f^{(a(x))}$, then
$$
 \sum_{x\in\mathbb Z_7^n} B_x(f^{(a(x))})^{-z}
 \le \sum_{a\in\mathcal A}\sum_{x\in\mathbb Z_7^n} B_x(f^{(a)})^{-z}
 \le |\mathcal A|\Phi_{n,k}(z),
$$
so any subexponential advice $|\mathcal A|=e^{o(n)}$ leaves the rate $P_k(z)$ unchanged.

For $n=1$ on $C_7$, each $f$ from $\mathbb Z_7$ to $\{0,1\}$ has $B_x(f)=\frac{1}{2}(4^{f(x)}+4^{1-f(x+1)})$. Thus $B_x(f)$ equals $1$ at a $0\to 1$ step, $4$ at a $1\to 0$ step, and $5/2$ at a constant step. On the $7$-cycle the number $t$ of $0\to 1$ steps equals the number of $1\to 0$ steps and satisfies $0\le t\le 3$, so
$$
 \sum_{x\in\mathbb Z_7} B_x(f)^{-z}
 = 7(2/5)^z + t\bigl(1 + 4^{-z} - 2(2/5)^z\bigr).
$$
By strict convexity of $s\mapsto s^{-z}$ on $(0,\infty)$, we have $1+4^{-z}>2(5/2)^{-z}$, so the maximum is attained exactly when $t=3$ (for instance $f=(0,1,0,1,0,1,0)$), giving
$$
 \Phi_1(z) = 3 + (2/5)^z + 3\cdot 4^{-z}.
$$

At $z=4$, the $k=1$ rate is strictly separated from $P_2(4)$ and $P(4)$. In $\mathbb Z_7^2$, the ten words
$$
 (0,0),\ (3,0),\ (5,1),\ (0,2),\ (2,2),\ (4,3),\ (6,4),\ (1,4),\ (3,5),\ (5,6)
$$
have no difference between distinct words in $\{-1,0,1\}^2$, so $\alpha_2\ge 10$ and (1) gives $\Phi_2(4)\ge 10$. On the other hand,
$$
 P_1(4) = \Phi_1(4) = 3 + \frac{16}{625} + \frac{3}{256} < 3.04 < \sqrt{10} \le \Phi_2(4)^{1/2} \le P_2(4) \le P(4).
$$

What remains for unrestricted decoders is the simultaneous mutual dependence among all $n$ coordinates. Without a causal block order, no bounded first block can be peeled off by Jensen, and $P(z)=\sup_{k\ge 1} P_k(z)=\sup_{m\ge 1}\Phi_m(z)^{1/m}$ still requires controlling $\Phi_m(z)^{1/m}$ uniformly as $m\to\infty$.

## How many observations must stay in cycles?

[Hidden guards](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HIDDEN_GUARDS.md)
tested prescribed orders on messages. Here the order can depend on
observations and the restriction concerns the decoder itself.
Draw an arrow from j to i for distinct coordinates if varying
observation j alone can change guess i. Suppose deleting s vertices
leaves strongly connected components of size at most k. Then
$$
 \sum_x B_x^{-z}\le 7^s\Phi_{n-s,k}(z).
$$
Indeed ignore errors on the deleted vertices, which only increases
the score. For each fixed input there, average over its noise and
apply convexity of the inverse power. For every resulting fixed
observation the remaining decoder can read components in topological
order. Sum over remaining inputs and then over the deleted inputs.
The argument even allows the order to depend on the fixed observation.

Thus if a sequence scores at least $R^{n-o(n)}$ with
$P_k(z)<R<7$, every such deletion satisfies
$$
 s/n\ge \log(R/P_k(z))/\log(7/P_k(z))-o(1).
$$
For example a decoder perfect on a code of size at least
$10^{n/2}$ must leave a directed cycle after deletion of any
fraction strictly below $\log(\sqrt{10}/3)/\log(7/3)$ for
large n. Take k equal to one and then let z grow. A dense
dependency graph alone gives no sufficient condition for high score.

## A quadratic relaxation of the weighted decoder bound

For $a \ge 4$, $z > 0$, and $p_* = z/(z+1)$, define for every nonzero $v \ge 0$ on $\mathbb Z_7^n$
$$
 S_e(v) = \sum_{u, w \in \{0,1\}^n} v_{e-u} v_{e-w} a^{d_H(u, w)},
 \qquad
 N_a(v) = 2^{-n} \sum_{e \in \mathbb Z_7^n} \sqrt{S_e(v)}.
$$
Write $\Phi_{n,a}(z) = \max_f \sum_{x \in \mathbb Z_7^n} B_{x,a}(f)^{-z}$ for the base-$a$ decoder score with $B_{x,a}(f) = 2^{-n} \sum_{u \in \{0,1\}^n} a^{d_H(f(x+u), u)}$, and set
$$
 \Psi_{n,a}(z) = \max_{v \ge 0,\, v \ne 0} \left(\frac{\|v\|_{p_*}}{N_a(v)}\right)^z.
$$
For every $a \ge 4$, every real $z > 0$, and every $n \ge 1$,
$$
 \Phi_{n,a}(z) \le \Psi_{n,a}(z) \le \alpha_n \bigl(1 + 2(2/a)^{z/2}\bigr)^n.
$$

### Lower bound from the weighted decoder form

Let $M_a(v) = 2^{-n} \sum_e \min_{b \in \{0,1\}^n} \sum_{u \in \{0,1\}^n} v_{e-u} a^{d_H(b, u)}$. As in the base-$4$ case, Hölder's inequality with exponents $1/p_*$ and $1/(1 - p_*) = z + 1$ gives $\Phi_{n,a}(z)^{1/z} = \max_{v \ge 0,\, v \ne 0} \|v\|_{p_*} / M_a(v)$. For every $e \in \mathbb Z_7^n$ and every $b \in \{0,1\}^n$, the triangle inequality $d_H(u, w) \le d_H(b, u) + d_H(b, w)$ and $a \ge 1$ yield
$$
 S_e(v)
 \le \sum_{u, w \in \{0,1\}^n} v_{e-u} v_{e-w} a^{d_H(b, u)} a^{d_H(b, w)}
 = \left(\sum_{u \in \{0,1\}^n} v_{e-u} a^{d_H(b, u)}\right)^2.
$$
Taking square roots, minimizing over $b$, and averaging over $e$ gives $N_a(v) \le M_a(v)$ for all $v \ge 0$. Because $N_a(v) > 0$ whenever $v$ is nonzero, it follows that $\Phi_{n,a}(z) \le \Psi_{n,a}(z)$.

### Upper bound by nested entropy variational inequalities

Fix a nonzero $v \ge 0$. By homogeneity, scale $v$ so that $\sum_x v_x^{p_*} = 1$, which makes $\|v\|_{p_*} = 1$. Define the probability distribution $p_x = v_x^{p_*}$ on $\mathbb Z_7^n$, so that $v_x = p_x^{1 + 1/z}$. Let $(X, Y) \sim Q$ be a coupling of $p$ with itself supported on closed confusable pairs $x - y \in \{-1, 0, 1\}^n$ that maximizes $H(Y \mid X) = J(p)$. Conditional on $(X, Y)$, draw $E$ uniformly from the nonempty box intersection $(X + \{0,1\}^n) \cap (Y + \{0,1\}^n)$, and put $U = E - X$, $W = E - Y$, and $d = d_H(X, Y)$. On the $n - d$ coordinates where $X_i = Y_i$ we have $U_i = W_i$, while on the $d$ coordinates where $X_i \ne Y_i$ the bit $U_i$ is forced opposite to $W_i$. Thus $d_H(U, W) = d$ and $H(E \mid X, Y) = (n - \mathbb E d)\log 2$.

Let $r(e) = \mathbb P(E = e)$ and $q_e(u, w) = \mathbb P(U = u, W = w \mid E = e)$. Whenever $r(e) > 0$, some pair $(u, w)$ has $q_e(u, w) > 0$, hence $p_{e-u} p_{e-w} > 0$ and $S_e(v) > 0$. Applying the entropy variational bound first to $N_a(v)$ with law $r$ and then to each $S_e(v)$ with law $q_e$ gives
$$
 \log N_a(v)
 \ge \sum_e r(e) \log \frac{2^{-n}\sqrt{S_e(v)}}{r(e)}
 = H(E) - n\log 2 + \frac{1}{2}\mathbb E[\log S_E(v)]
$$
and
$$
 \log S_e(v)
 \ge H(U, W \mid E = e)
 + \mathbb E[\log v_X + \log v_Y \mid E = e]
 + (\log a)\mathbb E[d \mid E = e].
$$
Since $X$ and $Y$ both have law $p$, we have $\mathbb E[\log v_X + \log v_Y] = -2(1 + 1/z)H(X)$. Moreover $(U, W, E)$ is in bijection with $(X, Y, E)$, so averaging over $E$ and combining the two displays gives
$$
 \log N_a(v)
 \ge \frac{1}{2} H(E) + \frac{1}{2} H(X, Y, E) - n\log 2
 - \left(1 + \frac{1}{z}\right) H(X) + \frac{\log a}{2}\mathbb E d.
$$

We now bound $H(X \mid E) \le J(p)$ by an independent redraw. Conditional on $E$, draw $Y'$ independently from the conditional law of $X$ given $E$. Then $Y'$ has marginal law $p$, and $X - Y' = (E - Y') - (E - X) \in \{-1, 0, 1\}^n$ almost surely, so $(X, Y')$ is a coupling of $p$ with itself on closed confusable pairs. Conditional independence of $X$ and $Y'$ given $E$ yields
$$
 H(X \mid E) = H(Y' \mid E) = H(Y' \mid X, E) \le H(Y' \mid X) \le J(p).
$$
Using $H(U \mid X) = H(U \mid X, Y) + I(Y; U \mid X) = (n - \mathbb E d)\log 2 + I(Y; U \mid X)$, we obtain
$$
 H(E) = H(X) + H(U \mid X) - H(X \mid E)
 \ge H(X) + (n - \mathbb E d)\log 2 + I(Y; U \mid X) - J(p).
$$
Meanwhile $H(X, Y, E) = H(X) + J(p) + (n - \mathbb E d)\log 2$. Averaging these two expressions cancels $J(p)$ and $n\log 2$, leaving
$$
 \log N_a(v)
 \ge -\frac{1}{z} H(X) + \frac{1}{2} I(Y; U \mid X) + \log\left(\frac{\sqrt a}{2}\right)\mathbb E d.
$$
Multiplying by $-z$ and invoking $H(X) - J(p) \le \log \alpha_n$ gives
$$
 -z \log N_a(v)
 \le \log \alpha_n + J(p) - \frac{z}{2} I(Y; U \mid X) - \frac{z}{2}\log\left(\frac{a}{4}\right)\mathbb E d.
$$

Apply the scalar estimate above with exponent $z/2$ and effective
base $a^2/4\ge4$. Its distance penalty is exactly $\log(a/4)$
and its error factor is $1+2(2/a)^{z/2}$. This proves both inequalities.

### Exact positive rate criterion

On product weights $v^{(1)} \otimes v^{(2)}$, both $\|v\|_{p_*}$ and $N_a(v)$ factor multiplicatively, so $\Psi_{n,a}(z)$ is supermultiplicative in $n$. Hence the limit $Q_a(z) = \lim_{n \to \infty} \Psi_{n,a}(z)^{1/n} = \sup_{n \ge 1} \Psi_{n,a}(z)^{1/n}$ exists and satisfies
$$
 \frac{Q_a(z)}{1 + 2(2/a)^{z/2}} \le L \le Q_a(z),
 \qquad
 L = \inf_{z > 0} Q_a(z).
$$
Consequently, for any target rate $U > 0$ and any $a \ge 4$, the uniform positive-weight inequality
$$
 N_a(v) \ge U^{-n/z}\|v\|_{p_*}
 \qquad
 \text{for all } n \ge 1 \text{ and all nonzero } v \ge 0
$$
holds for a given $z > 0$ if and only if $Q_a(z) \le U$. Establishing this inequality for a single pair $(a, z)$ with $a \ge 4$ and $z > 0$ proves $L \le U$, and conversely $L < U$ implies that for every $a \ge 4$ the inequality holds for all $z > 0$ large enough that $L(1 + 2(2/a)^{z/2}) \le U$.

## Uniform pools suffice even at fixed exponent

Set $a=4$ and $C(A)=N_4(1_A)/|A|$ for any nonempty pool A.
The square root dominates the unweighted list size so $C(A)\ge1$.
For fixed z the supremum over n of the nth roots of the weighted
score equals
$$
 \sup_{n,A}\left(|A|/C(A)^z\right)^{1/n}.
$$
In fact sort the entries of v decreasingly. For some j,
$jv_j^{p_*}\ge \sum_i v_i^{p_*}/(1+n\log 7)$ by the harmonic
sum bound. For A the first j words, monotonicity gives
$N_4(v)\ge v_j N_4(1_A)$. Thus restricting to indicators loses
at most $(1+n\log7)^{z+1}$ in score. Apply this to arbitrarily
high tensor powers of any fixed v. Its score multiplies because
the local quadratic sums factor, so the loss disappears in the root.

In particular $L<T$ **if and only if** there exist $z>0$ and
$U<T$ such that every pool at every length satisfies
$$
 |A|\le U^n C(A)^z.
$$
For necessity choose z large enough that $L(1+2^{1-z/2})<T$.
For sufficiency use independent sets, where $C(A)=1$.
Conversely pools with $|A|^{1/n}\to T$ and $\log C(A)=o(n)$
force equality by first taking n to infinity at each fixed z
and then increasing z. This permits arbitrary overlaps and
requires neither guessed bits nor optimized weights.
