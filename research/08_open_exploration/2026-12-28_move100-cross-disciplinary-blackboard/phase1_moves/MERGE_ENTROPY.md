# Where the rate is lost in a hierarchy of coordinate blocks

[Reset question](PAIR_MEMORY.md) · [G187](../G187.md) · [numerical checks](../checks/merge_entropy.py)

The reset encoder can lose every off-diagonal path before returning. We use couplings on projections with the **true** marginals, without assuming those paths return. The [prediction test](PREDICTION.md) charged one order of cuts. Here the loss has an exact decomposition for every tree. The [observation construction](OBSERVATIONS.md) then isolates a single term simultaneously for all trees whose top split has no oversized child. In particular the visible dependence of the branches can miss the entire exponential loss.

## Scaling

Let $K=I+uA(C_7)$, $u=1/(2\cos(\pi/7))$, $s=1+2u$, $T=7/s$. For a block B write $K_B$ for the tensor power. Its normalized version $T^{|B|}K_B$ dominates the all-ones matrix in PSD order by the constant Fourier mode. Use natural logs. For a block marginal p let a be zero off its support and positive on it, with
$$
 a_x(K_Ba)_x=p_x,\qquad g_x=a_x/p_x,\qquad F_B(p)=2\mathbb E_p\log g.
$$
This is symmetric matrix scaling as in [fixed marginals](FIXED_MARGINAL.md). On the support minimize $\tfrac12\sum K_B(x,y)e^{z_x+z_y}-p\cdot z$. Positive diagonal gives coercivity and strict convexity. Set $a=e^z$. The reversible transition $V_B(x,y)=K_B(x,y)a_xa_y/p_x$ is PSD in $L^2(p)$ and stochastic, hence a contraction. Moreover
$$
 T^{-|B|}\mathbb E_p g^2\le1,\qquad F_B\le |B|\log T.
$$
Indeed the stochastic matrix after symmetrization dominates the outer product of $\sqrt p\,g$ divided by $T^{|B|}$ and has norm one. On a separated support $K_B=I$ after restriction, so $F_B=H(p)$.

## One merge, three nonnegative terms

Partition B into children. Use p on B, and on the product of child supports put $r=\prod p_i$, $b=\prod a_i$, $W=\bigotimes V_i$. Define
$$
 f=a/b,\quad h=Wf,\quad Q=pW,\quad R(y)=r_y h_y^2.
$$
All ratios use their positive denominators only. Then $p=r f h$, $\langle f,Wf\rangle_r=1$, and $\sum R=\langle f,W^2f\rangle_r\le1$. For the joint experiment $P(x,y)=p_x W(x,y)$ define an alternate posterior
$$
 L(x\mid y)=\frac{r_x f_x W(x,y)}{r_y h_y}.
$$
It is normalized on the support of Q by reversibility. The identity is
$$
 \boxed{\sum_i F_i-F_B
 =D(Q\|r)+D(Q\|R)+2\mathbb E_Q D(P(\cdot\mid Y)\|L(\cdot\mid Y)).} \tag{1}
$$
For a subprobability R the middle term means $\sum Q\log(Q/R)$, including the loss $-\log\sum R$ from normalization. The first term is the total correlation of the noisy child outputs since each child retains its marginal. For the proof, the left side is $2\mathbb E_p\log h$ since $g=(b/r)/h$ on the support. The posterior log ratio is $\log h_x+\log h_y-\log(Q_y/r_y)$. Substitution proves (1). No independence of observations across different merges is used.

In any tree down to singleton sites, sum (1) and add the singleton losses $\log T-F_i$. For a uniform separated code of size M this gives **exactly** $\Delta=n\log T-\log M$. Thus the three sums must all be sublinear at theta rate, for every tree chosen even after inspecting the code. This is a simultaneous necessary condition, not an assertion that tests on different trees can be added for free.

## Controlling rare prefixes

For disjoint child blocks, $K_B\succeq (r/b)(r/b)^\top$ on the product of their supports. Indeed $K_i a_i=1/g_i$ there and $a_i^\top K_i a_i=1$, so use Cauchy in each Gram space and tensor. Applying the stochastic contraction at the parent gives $\mathbb E_p h^{-2}\le1$. In particular along any nested sequence with $Y_B=g_B^2/T^{|B|}$ one has $\mathbb E[Y_B/Y_A]\le1$ for $A\subseteq B$ by using the constant mode on $B\setminus A$. This is an unconditional expectation, with no martingale assumption. For a uniform separated code $Y_{\rm full}=e^{-\Delta}$. Consequently
$$
 \mathbb E Y_A\le1,\qquad \mathbb E(1/Y_A)\le e^\Delta,\qquad
 \Pr\{\log Y_A\notin[-\Delta-z,z]\}\le2e^{-z}\quad(z>0).
$$
In particular Gemini's suffix log excess $\Delta+\log\mathbb E Y_A$ never exceeds $\Delta$. Dispersion cannot by itself produce an extensive excess at theta. The tail bounds hold at once over any subexponential menu with a corresponding union-bound cost.

## Isolating the term that can see a smaller rate

Let $R_0$ be any attainable limiting log rate at least $\log3$. There is a sequence of **actual separated codes** at that rate for which, simultaneously for every tree with top child sizes at most $c n$ for any fixed $c<R_0/\log7$,
$$
 \boxed{D(Q_{\rm root}\|R_{\rm root})=\Delta-o(n).} \tag{2}
$$
All other terms in the tree combined are $o(n)$. In particular every balanced binary top split qualifies. These are statements about this construction. They do not require an arbitrary code to behave this way.

Take the [permuted translated trees](OBSERVATIONS.md) with all linear maps and the additional body channel $W_0=K_{\rm full}/s^n$ restricted to body coordinates. Let n include the short separated tag. For every coordinate subset of size at most $cn$ its entropy is within $o(n)$ of uniform, uniformly. The **sum** of child entropy deficits is still $o(n)$: group whole children in order into bins of size at most $c'n$ with $c<c'<R_0/\log7$. Each closed bin has at least $(c'-c)n$ sites. Use subadditivity inside the bounded number of bins. In the definition of r this gives $D(r\|U)=o(n)$ with U uniform.

The output $pW_0$ on the full code also has entropy $n\log7-o(n)$. Indeed under uniform body inputs the channel information density is a sum of bounded independent increments with mean per site $\log7-H((1,u,u)/s)<\log3$. Apply the minimum formula in OBSERVATIONS and add the conditional noise entropy. Discarding the tag output costs only $o(n)$.

For the actual child transitions,
$$
 D(P\|p W_0^{\rm joint})=\sum_i [F_i-H(p_i)+|i|\log s]
 = D(r\|U)-\sum_i (|i|\log T-F_i).
$$
Here $p W_0^{\rm joint}$ denotes the joint input-output law and $|i|$ is the child length. This follows by substituting the transition probabilities. Both the joint divergence and the sum of all losses strictly below the root are therefore $o(n)$. Conditional on the same input couple each child output process to the product channel successively by maximal couplings, using the actual previous symbols for the first law. The chain rule, Pinsker and Cauchy give expected Hamming distance at most $\sqrt{nD(P\|p W_0^{\rm joint})/2}=o(n)$. The entropy of the error positions and replacements is $o(n)$, so $D(Q\|r)\le D(Q\|U)=o(n)$.

Finally the root posterior L is exactly the posterior of $p W_0^{\rm joint}$ on Q's support: it is proportional in x to $a_x K_{\rm full}(x,y)$, and a is constant on this uniform separated code. By the chain rule the posterior term before doubling is bounded by the same joint divergence. Equation (1) proves (2).

**Implication and limit.** At rate $\log3$ this hides a strictly positive per-site loss from every other term, including the sum of all noisy child dependences. At true capacity the construction is also available. Thus a uniform positive lower bound per site for the remaining divergence on these constructed sequences would force strictness. Its explicit expression still uses the full code. In the flat singleton reference it is related to [CLUES](CLUES.md), where squared output weights can expose rare events. Here the reference changes with the actual large-block marginals. A proof that only establishes high ordinary output entropy cannot resolve it.

**Controls.** Exact pentagon codes, including nonlinear keyed ones, have zero budget by the same proof, hence all terms vanish. The full-support uniform heptagon law has zero merge costs by independence but fails the terminal identity $F=H$; dropping separation is invalid. The algebra of (1) needs only a symmetric nonnegative PSD kernel with positive diagonal. The numerical rate comparison and translated-tree application are C7-specific, with no claim of a Haemers or W32.3 rate obstruction.

## Separating missing mass from the normalized output shape

The same sequences can be chosen so that **just the missing mass** accounts for the gap for every partition into bounded-size top children, and after an explicit clipping for every top split in (2). In this section $P_0=pW_0$ denotes the raw output law. Put
$$
 B(y)=\frac{r_y}{U_y}\prod_i\frac{g_i(y_i)^2}{T^{|i|}},
 \qquad R_c(y)=\frac{R(y)}{\max(1,B(y))},
$$
with B zero outside the child supports. By substituting the uniform separated root factors,
$$
 R(y)=e^{-\Delta}B(y)\frac{P_0(y)^2}{U_y}.
$$
We obtain $-\log\sum R_c=\Delta+o(n)$ and $D(Q\|R_c/\sum R_c)=o(n)$. For bounded-size children both conclusions hold for the original R.

**Second moment.** In the proof of OBSERVATIONS take base length d, base code size b with $\log b/d\to R_0$, and d successive independent translated blocks. Let $\beta=7(1+2u^2)/s^2<3$. For two random leaves with j shared blocks before first difference, their contribution to the output collision relative to uniform, averaged over trees, is at most $\beta^{d(j+1)}$. Each shared block contributes $\beta^d$ by the one-site autocorrelation. The split block contributes at most that by Cauchy. Later translations are independent so their factors have mean one. Identical paths obey the same bound at j=d. The prefix event costs $b^{-j}$, giving expected relative collision at most
$$
 \beta^d \sum_{j=0}^d(\beta^d/b)^j=e^{o(d^2)}.
$$
Permutation preserves this quantity. Markov's inequality allows the same subexponential bound with probability tending to one for all polynomially many trees (for example multiply by $e^{\sqrt d}$). There is one raw collision statistic per sampled tree, independent of the partition. No union over partitions enters that Markov bound. For the marginal estimates use $a=3$ in OBSERVATIONS, with $\exp(O(d^4))$ linear maps after taking row bases and $d^{12}$ independent trees. Information per body coordinate is bounded by $\log7$. Hoeffding at tolerance $1/d$ gives failure $\exp(-\Omega(d^{10}))$ per map, so the simultaneous marginal event intersects the collision event with probability tending to one. After tagging, all partitions use those same marginal estimates and one full-channel collision bound. Mixture preserves the upper bound by convexity, paying at most $7^{O(\log d)}$ for tag outputs. Thus $\sum P_0^2/U=e^{o(n)}$. This proves the upper bound on the clipped mass.

**Reverse estimate.** Since Q has the exact child marginals, the expectation of $\log^+ B$ under Q is $o(n)$. Indeed the expected positive part of each child log likelihood against uniform is bounded by its divergence plus its total variation (use $-z\log z\le1-z$ for $z\le1$). The sum is sublinear by Pinsker and Cauchy. For $Y_i=g_i^2/T^{|i|}$ we have $\mathbb E Y_i\le1$ and $\sum_i-\mathbb E\log Y_i=o(n)$. Hence $\sum_i\mathbb E(\sqrt{Y_i}-1)^2=o(n)$ by $-\log z\ge2(1-\sqrt z)$ and the same conclusion holds for positive log parts by $\log^+ z\le2(\sqrt z-1)_+$. Now $-\log\sum R_c\le D(Q\|R_c)=D(Q\|R)+o(n)\le\Delta+o(n)$, as required.

For bounded block sizes the factor B is uniformly at most $e^{o(n)}$. Each child factor is at most $s^{|i|}$ by $p_i g_i^2\le1$ from scaling. For a fixed block size the maximum factor tends to one as the marginal approaches uniform, by continuity of scaling there (strictly positive Hessian of the scaling objective). For any fixed tolerance, only $o(n)$ children can violate it by the sum of marginal entropy deficits. Let the tolerance decrease. The second moment thus also gives the unclipped upper bound.

**What this does and does not buy.** For singleton children, the missing mass alone can have the full exponent even on a suboptimal code. The normalized output and the conditional forecasts can both be accurate. The comparison with $P_0$ is an identity involving M, not an independent bound on M. The unresolved test is to bound the squared mass by separation and the constraints on the child laws, without substituting the unknown code size.
