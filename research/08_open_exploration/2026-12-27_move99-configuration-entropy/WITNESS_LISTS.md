# Two lists with mistakes and shared positions

[The matching argument](MATCHING_LIFT.md) gives a sharp test at small amplitudes. Here the proposal on each side can be a list with exponentially many entries of growing width. We charge only the actual union and allow mistakes in it. The idea of testing two predicting laws comes from [MIDPOINT (3)](MIDPOINT.md#conditional-entropy-from-agreement-of-predictions). The change from [B85](G25-REVIEW.md) is to test **all** common choices, including those found only after seeing both inputs. No decoder need identify the right entries.

## Finite inequality

Take any law in [SILENCE](SILENCE.md) with slack $G$, word $X$ and full reports $Y$. Fix $k$ rows. For each row let $p_i(\cdot\mid X)$ and $q_i(\cdot\mid Y)$ be arbitrary subprobabilities on sets of observed sites. An outside report $U$ alone suffices for the second rule. Put $c=\log(s/2)>0$ and fix $0<\epsilon<1$.

After seeing both inputs choose **any** subset $A$ of rows and an entry $S_i$ from both lists for each chosen row. Put $D=\bigcup_{i\in A} S_i$, $N=|D|$ and $M=|D\setminus I(X)|$ where $I(X)$ is the set of all true interiors. Define
$$
 J(A,S)= c(N-M)+(N-M)\log(1-\epsilon)+M\log\epsilon
       +\sum_{i\in A}\log[p_i(S_i\mid X)q_i(S_i\mid Y)] .
$$
Allow the empty choice with score zero. Then
$$
 \boxed{\mathbb E\max_{A,S} J(A,S)\le G+2k\log 2.} \tag{1}
$$
The search may impose any additional conditions, such as class 1 words and successful rows. There is no uniformity assumption, width restriction, independence requirement on the data, or bound on reuse. The cost of errors in the union is paid only once.

**Proof.** Use a direct sum indexed by the row subset, the chosen sets, and a proposed error subset $B\subset D$. At word $x$ assign squared amplitude
$$
 2^{-k}\prod_{i\in A}p_i(S_i\mid x)\,\mathbf1_{\{B=D\setminus I(x)\}}.
$$
At report $y$ use squared amplitude
$$
 2^{-k}\prod_{i\in A}q_i(S_i\mid y)\,\epsilon^{|B|}(1-\epsilon)^{N-|B|}.
$$
Each total is at most one by summing in order, first over $B$, then entries, then subsets. Missing norm can be filled in private orthogonal spaces. Use the two interior cliques and perpendicular report direction of [MATCHING_LIFT](MATCHING_LIFT.md) once at each site of $D\setminus B$ and the original factors elsewhere. Every common summand preserves the required orthogonalities. Even if $B$ is determined by the word, it is fixed **within** that summand. Off-support overlaps are nonnegative.

On every supported pair the overlap ratio is at least the contribution from the maximizing choice, namely $2^{-k}\exp(\max J/2)$. The empty subset makes it positive. The general Bessel and Jensen bound on twice expected log ratio is $G$, proving (1). Nonuniform priors on subsets at the two sides replace $2k\log2$ inside the calculation by the sum of the realized subset surprisals.

## A quantitative alternative for the posterior

Suppose $G=o(k)$, $r\to\infty$, and consider row sets of size at most $r$. If on some event a choice has
$$
 N\ge\delta kr,\qquad M\le\epsilon N,\qquad
 -\sum_{i\in A}\log(p_i q_i)\le R N
$$
for fixed $\delta>0$, $0<\epsilon<1/2$ and $R<(1-\epsilon)c-h_2(\epsilon)$, the probability of this event is $o(1)$. Indeed the maximum is at least $N[(1-\epsilon)c-h_2(\epsilon)-R]$ there and nonnegative elsewhere. In the absence of errors one can take any $R<c$ by choosing a sufficiently small fixed $\epsilon$. At one percent errors even $R=0.089$ nats per distinct site is excluded.

For example, each word can specify one set of forced interior positions per class 1 row. At a successful report let the observer use the posterior distribution of **these sets** given that class. For rows where the class event is null give the observer an empty list. Choose any subset of rows. Their selected entries can overlap arbitrarily. If their union occupies a positive fraction of $kr$, then, except on an event of vanishing probability, their combined marginal posterior surprisal is at least $(c-\xi)N$ for every fixed $\xi>0$. This is simultaneous over choices of rows for the given rules. A positive posterior probability of the class supplies none of this address information for free.

Conversely, fix an observed set per successful row and use the word's distribution of that set on redraw for $p_i$. The same conclusion holds with mistakes under the displayed threshold. For uniform lists the cost is just the sum of the two log list sizes on the chosen rows. The estimate leaves open the case of a small union and the case of highly dispersed choices. In particular, it does not infer that a compatible report subcube carries substantial posterior probability.
