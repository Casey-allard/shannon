# A regular incidence problem equivalent to the full exponent question

[Gemini's dual test](G20-REVIEW.md) evaluates a uniform prior. Here uniformity on both sides suffices, provided one tests all lengths. This keeps genuine word separation and avoids B79's lost realization cost. The older [CQ Rényi obstruction](../../01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_proposal.md) compares optimized graph representations. Here both the physical code and the pivot channel are fixed before taking the output divergence.

## Exact reduction

Fix $1<c<2$. The following are equivalent, with universal quantification over the length $D$.

1. [EXPONENT (1)](EXPONENT.md) on every code and every nonnegative test.
2. $D_{c/(c-1)}(P_E\Vert\mu_D)\le\log(T^D/|E|)$ on every nonempty physical code with uniform word law.
3. The following regular incidence bound.

Take a genuine code $E$ whose words each have $a$ zero letters and $b$ endpoints (letters 1 or 6). Take a nonempty family $B$ of report sets each of size $k=a+t$ with $0\le t\le b$. Join a word to a set if the set contains its zeros and is contained in its zeros and endpoints. Require the resulting graph to have constant positive degree $r$ on words and constant positive degree $l$ on sets. Put $\tau=u^t(1-u)^{b-t}$. The bound is
$$
 \boxed{\quad |E|(r\tau)^c\le |B|s^{D-k}.\quad} \tag{1}
$$
The graph contains **all** compatible incidences, and each has probability $\tau$.

The implication 1 to 2 is duality. For 2 to 3 apply Hölder with the indicator of $B$ to the adjoint of the constant word vector. The left side uses that the average report probability of $B$ is $r\tau$.

For the reverse implication suppose 1 fails on some length $d$. By [the variational identity](EXPONENT.md#equivalent-channel-inequality) there is a joint law $Q$ on words and compatible outputs with
$$
 H(X)+D(Q_Y\Vert\mu_d)>d\log T+cK,\qquad
 K=\mathbb E D(Q_{Y\mid X}\Vert W(\cdot\mid X)).
$$
Approximate within the same support by a rational law retaining strictness. For multiples $n$ of its denominator take $E$ the exact input type class of $n$ blocks and $B$ the exact output type class. Length is $D=nd$. Every two distinct input strings separate in at least one block. Block permutations act transitively on each side, preserving every incidence. The graph is therefore regular on each side, including any extra compatible pair outside the selected joint type.

The joint type gives $r\tau\ge \exp(-nK-O(\log n))$ by the conditional multinomial formula. Also $\log |E|=nH(X)+O(\log n)$ and
$$
 \log(|B|s^{D-k})=n[d\log T-D(Q_Y\Vert\mu_d)]+O(\log n).
$$
Thus (1) fails eventually. In particular one may even restrict the test to families admitting a common group of coordinate permutations transitive on each side. This does not permit assuming transitivity on pairs or on individual coordinates.

## The two rates to compare

Let $A=-\log(r\tau)$ and $G=\log(|B|s^{D-k}/|E|)+2A$. Then $A\ge0$ by the channel law and $G\ge0$ by Bessel. Cases $A=0$ are harmless. A uniform exponent below two exists **if and only if**
$$
 \inf_{A>0}G/A>0 .
$$
Both numbers add on Cartesian products. On the uniform law of edges the channel divergence is exactly $A$, the output marginal is uniform on $B$, and the slack at two is $G$. Thus by [REPORT_COST](REPORT_COST.md),
$$
 G\ge (2-p)A-\mathcal C_p(Q).
$$
A sequence with $G=o(A)$ must pay at least $(2-p-o(1))A$ in that information measure. The same is necessary with $G/A$ merely less than a fixed fraction of $2-p$, with the corresponding reduced constant.

## Pair intersection target

For a word $x$ let $N_x$ be its compatible sets inside $B$. The symmetric matrix
$$
 K(x,x')=\frac{\tau^2}{s^{D-k}}|N_x\cap N_{x'}|
$$
has constant row sum $rl\tau^2/s^{D-k}=e^{-G}$. This is its operator norm by nonnegativity. Thus the desired conclusion is an upper bound $(r\tau)^\delta$ on the common row sum for some universal $\delta>0$. It concerns a single physical code supporting all intersections. Optimizing the intermediate code separately for each pair lost an exponential factor already in [B68](BRIDGE.md).

At a fixed report set the support calculation of G20 bounds the column size. To see how much can be lost, even a physical product on the subalphabet that never reports has all rows on a single set and $A=0$. At the opposite extreme $E=\{1,6\}^D$, $B=\{[D]\}$ gives $A=D\log(1/u)$, $G=D\log(1/(2u^2))$. A criterion solely on $G/D$ cannot be uniform even for positive $A$, since padding a fixed positive-cost example with forced zeros leaves $G,A$ unchanged. The scale to preserve is $A$.
