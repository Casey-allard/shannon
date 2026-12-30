# From one hidden note to the largest list and an entire suffix

[Missing note](MISSING_NOTE.md) normalizes by the observed list. [G195](../G195.md#adjudication) shows why substituting a mean denominator fails on an individual packing. [Last block](LAST_BLOCK.md) handles fixed quadratic tests. Here one tree controls even the **largest** output chosen after seeing the tree and the mask, and permits arbitrary tests on a linear suffix. We optimize over actual codes before comparing exponents.

## Sharp moment law

Write $D=7/2$, $c=\Theta(C_7)$ and take a separated code C of M words of length n. For a subset S of k positions the ordinary output lists have counts $N_y$ with mean $\mu=M/D^k$ under uniform readings. Define
$$
 \Gamma=7^{-k}\sum_y (N_y/\mu)^2,\qquad P=\max_y N_y/\mu.
$$
Let Q use the same maximum as P but allow **any** two possible input notes per observed site, including separated pairs. Include each site independently with probability t. For any fixed $p>0$ and any of $Z=\Gamma,P,Q$,
$$
 \boxed{\lim_n\min_C\frac1n\log\mathbb E_S Z^p
 =\max\{0,\log(1-t+tD^p)-p\log c\}.} \tag{1}
$$
The same codes attain all these limits simultaneously. They can be taken at any attainable root rate R with c replaced by R in the formula for their limiting moment. For $p=1$, a uniform positive exponential lower bound for the expected maximum at **one** $t<(T-1)/(D-1)$ is equivalent to strictness below Lovász T. The same equivalence holds for collision. For fixed C the statistics can behave very differently.

Indeed $Q\ge P\ge\Gamma\ge\max(1,D^k/M)$ by the mean and integrality. This gives the lower bound before any asymptotics. For the other direction take $d=\lfloor\sqrt n\rfloor$, a separated d-code of size B with $B^{1/d}\to R$, and $m=\lfloor n/d\rfloor$ blocks. At every parent independently translate the whole d-code uniformly. Leaves are separated at their first divergence. A fixed padded tail of length less than d changes the upper estimates by at most $D^d$.

Fix a query. Write $k_j$ for the number observed through block j, $H_j$ for the number of compatible prefixes, $H_0=1$. Given the past, $H_j/B$ is a sum of independent variables in $[0,1]$ with total mean $H_{j-1}D^{k_{j-1}-k_j}$. The exponential moment at one is at most the exponential of $(e-1)$ times this mean. Thus simultaneously over all $22^{md}$ queries and m stages, with probability tending to one,
$$
 H_j\le 2B H_{j-1}D^{k_{j-1}-k_j}+5n B .
$$
There is no independence assumption inside a sibling group. Multiply by $A_j=D^{k_j}/B^j$ and iterate:
$$
 Q\le D^d 2^m(1+5nB)\max_{0\le j\le m} A_j . \tag{2}
$$
For the moment, sum the expectations of $A_j^p$, a geometric series with terms $[(1-t+tD^p)^d/B^p]^j$. This proves (1), including the critical case. For an ordinary reading query both P and $\Gamma$ are at least every $A_j$: the marginal on the prefix is supported on at most $B^j 2^{k_j}$ outputs, and marginalizing cannot increase the normalized second moment. Thus the prefix maximum in (2) is sharp for these trees on **every** mask. A mask front-loaded into the first half can force exponential excess even if the last term is below one. Conditioning on fixed total size need not preserve (1).

For typical masks all three log rates converge to $\max(0,t\log D-\log R)$ by uniform concentration of prefix counts. The threshold for the expected collision is therefore different from the threshold for typical collision. For example at $t=0.94$, the former is exponential for every code by $T<3.318$, while the latter can be subexponential by the known lower bound. More explicitly, conditioning on k, the collision average over readings equals
$$
 \Gamma=\frac{D^k}{M^2}\sum_{x,x'\in C}
 \prod_{j\in S}\big(1_{x_j=x'_j}+\tfrac12 1_{x_j-x'_j=\pm1}\big).
$$
At order one this reproduces the positive quadratic case. The arbitrary-pair maximum, noninteger powers and uniform prefix estimate need the extra counting argument.

## Every likely list hides a linear number of notes

Fix $t<\log R/\log D$ and a constant $0<\delta<1$. Ignore the padded tail, taking $n=d^2$. Use ordinary readings. For some $a>0$ the same construction can ensure that with failure probability $e^{-\Omega(n)}$ over the actual masked reading, **every** sufficiently small subset of hidden suffix positions has a nearly uniform joint posterior. Precisely, take any at most $a n$ unobserved positions after block $j_0=\lceil\delta d\rceil$. Every string on them has posterior probability within a factor $1\pm e^{-\Omega(n)}$ of uniform, simultaneously. The subset may be picked after seeing the code, mask and readings. The exponential constants may depend on t, R and $\delta$.

Here are details to avoid assuming the denominator is typical under the wrong law. Put $g=\log R-t\log D>0$, choose $0<\epsilon<\delta g/20$, and use large d. With exponentially small failure probability
$|k_j-tjd|\log D\le\epsilon n$ simultaneously. At the initial cut, the probability under actual observations that
$$
 H_{j_0}<e^{-\epsilon n} B^{j_0}D^{-k_{j_0}}
$$
is at most $e^{-\epsilon n}$ by summing the likelihood ratio over uniform prefix outputs. For any extension that fixes up to $an$ unobserved sites to singletons, the predicted population at every later block j, starting at the actual $H_{j_0}$ and multiplying subsequent means per parent, is at least
$$
 e^{-\epsilon n}B^j D^{-k_j}7^{-an}\ge e^{10\epsilon n}
$$
if $a\log7<\epsilon$. This follows from $jd\ge\delta n$ and $|\log B/d-\log R|<\epsilon$.

At every stage with conditional expected population at least $e^{8\epsilon n}$, the relative error is at most $e^{-2\epsilon n}$ simultaneously for all pair, singleton or unrestricted queries with probability tending to one over trees. Indeed apply the two-sided multiplicative Chernoff bound to the parent contributions divided by B. The failure bound per test is at most $2\exp(-e^{4\epsilon n}/(3B))$ and there are at most $d29^n$ tests. Induction keeps the predicted lower bounds within a factor two. Taking the ratio of extended and original counts gives relative error at most $4d e^{-2\epsilon n}$ eventually. A fixed slack in the mask bound also works for any deterministic mask satisfying the prefix bound at every stage from the initial cut onward, with failure only over the reading. The same trees can handle all fixed positive slacks by taking the concentration tolerance parameter $\epsilon$ in this paragraph through a countable diagonal sequence (impose all first finitely many rational tolerances at each stage).

This is stronger than vanishing average bias on the suffix. For a uniformly hidden note the initial fraction contributes at most $6\delta/7+o(1)$, then let $\delta$ decrease. The result also holds on exponentially many hidden patterns in a given list. It makes no claim of uniformity for the **entire** suffix.

## An equivalent obstruction involving just list counts

Fix $0<t_0\le1$, using $0<t<1$. To prove $c<D^{t_0}$ it would suffice to find $t<t_0$ and a positive $\delta<1$ such that for every $a>0$ some fixed positive probability of masked lists fails the preceding simultaneous relative approximation (say with tolerance $1/10$) on **every** sufficiently long square-length code. This would give $c\le D^t$. Conversely if $c<D^{t_0}$, choose $t$ strictly between the two log thresholds. A fixed positive mean one-letter bias follows from [Missing note](MISSING_NOTE.md). For sufficiently small $\delta$ this forces failure with fixed positive probability for some fixed relative tolerance, possibly smaller than $1/10$. Indeed revealing a Bernoulli mask then averaging errors over unobserved sites with denominator n multiplies the hidden-note mean by $1-t$. Drop at most $\delta+o(1)$ from the initial block costs. On simultaneous success the remaining contribution is at most the squared tolerance. Thus allowing the tolerance to be any fixed positive constant gives equivalence.

A test looking for exceptional lists without controlling their probability can instead count an exponentially rare branch, as in G195. No bound changes. The tree argument uses only translation symmetry and separation at first divergence, so applies to the keyed pentagon with $D=5/2$. It uses no assumed theta equality on W32.3 or the Haemers graph.

## Why the packing hypothesis remains essential

Take an independent Bernoulli sample of the ambient space with expected size $M=T^n e^{-\sqrt n}$. With high probability all rectangular queries with arbitrary pairs or unrestricted sites have counts at most $2M D^{-k}+5n$ by the same exponential moment argument. Its size is asymptotic to M. Thus it attains exactly the moment exponents in (1) at target T even if equality is false. The integrality lower bound only needs the sample size.

For fixed $t<\log T/\log D$, allow $k\le(t+\epsilon)n$ and up to $an$ additional singleton constraints with $(t+\epsilon)\log D+a\log7<\log T$. All means are exponential. Relative errors are exponentially small simultaneously by Chernoff and a union bound over $29^n$ queries. Here **no** initial cut or rare reading exception is necessary. Meanwhile the [ambient container estimate](AMBIENT_SAMPLE.md) gives no separated subset of size $2.854^n$, and the expected off-diagonal $K=I+uA$ mass divided by M is at most $M/T^n$ by its row sum. Hence the same sample can even have vanishing soft mass. A useful posterior inequality must invoke the genuine disjointness of the output boxes, not just these statistics.
