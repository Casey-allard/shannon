# Opposite prediction costs at the same rate

[Many orders](MANY_ORDERS.md) randomized translations for coverage.
[Output rank](OUTPUT_RANK.md) tests every hypothetical theta code against
fixed width. We break the premise that [fresh memory](FRESH_MEMORY.md)
has to reflect inefficient packing by changing the representation
while keeping every message.

Take independent uniform blocks from a separated length b code of
size at least $R^b$, fixed $R>1$, with $b=o(n)$ dividing n.
Let V denote either X, the clean word, or Y obtained by adding
independent fair bits modulo seven. The product has an exact
time-dependent hidden Markov sampler of width $7^b$ by storing a block.

There are deterministic translations of each next block depending
on earlier message blocks such that simultaneously for X and Y
$$
 \inf_{Q_A}\mathbb E_A D_{KL}(P_{V|A}\Vert Q_A)
 = n\log 7-H(V)+o(n)
$$
for every sequence of finite hints with $I(V;A)=o(n)$ and every
width budget $W_n\ge1$ with $\log W_n=o(n)$. Each hint may choose
its own order and time-dependent hidden model within that budget.
Uniform prediction attains the right side up to $I(V;A)$.
Two paths first differing at a block share its translation, preserving
separation. Thus $H(X)$ is unchanged and $H(Y)=H(X)+n\log2$ in
both representations. This works along blocks approaching capacity.

## Proof

Choose independent uniform vectors of shifts at each internal node.
Fix $0<\epsilon<\log7$ and a reference law Q. Under uniform letters
$$
 E_Q=\{v:Q(v)\ge 7^{-n}e^{\epsilon n}\}
$$
has probability at most $e^{-\epsilon n}$. Expose translations through
the last block boundary $k\le\epsilon n/(3\log7)$. For each of the
$M\ge R^k$ equally likely prefix messages take the fraction of
descendants in the event, averaging over noise too for Y. Given the
exposed shifts these fractions are independent in [0,1]. Each mean
is at most $7^k e^{-\epsilon n}$ since along any fixed path the
remaining letters are uniform over fresh shifts even for fixed noise.

Put $c=\log R/(12\log7)$ and $u=e^{-c\epsilon n}$. Eventually each
mean is below $u/2$. Hoeffding bounds the chance that the tree gives
$P_V(E_Q)>u$ by $\exp(-Mu^2/2)$, with
$\log(Mu^2)\ge 2c\epsilon n-o(n)$.

Take width $W=\lfloor e^{c\epsilon n/8}\rfloor$, padding smaller models.
Round the initial law and each joint letter/next-state row upward to
multiples of $1/(7Wn)$ and normalize. Each old path probability is
at most $(1+1/n)^{n+1}$ times its rounded value, also after summing
paths. The log number of rounded models including orders is
$O(nW^2\log(nW))$. A union bound covers both observations and all
these models. For a sequence of fixed epsilons decreasing to zero
satisfy the first j tests simultaneously beyond increasing thresholds
for j. This gives one sequence of trees. Every subexponential width
sequence eventually fits each fixed test.

For rounded models depending on A the event $V\in E_{Q_A}$ has
probability at most u under independent marginals. Under the joint law
its probability p satisfies $p\log(1/u)\le I(V;A)+\log2$ by binary
divergence. Thus $p=o(1)$ at each fixed epsilon. Outside this event
the original model saves at most $\epsilon n+2$ nats over uniform.
Inside it saves at most $n\log7$. Average, send epsilon to zero and
subtract $H(V|A)$. This is existential. The tree can be enormous.

## Consequences for harmonic recovery

For any partition chosen by the hint into groups of at most $o(n)$
sites use the product of their conditional marginals as Q, reading
group by group. Thus
$$
 \mathbb E_{a\sim A}\sum_{J\in\pi(a)}
 (|J|\log7-H(V_J|A=a))=o(n).
$$
For bounded size groups the mean variation from uniform vanishes by
Pinsker, covering bounded normalized Fourier tests and hence
[sampled harmonics](LOCAL_FLIPS.md#what-harmonic-recovery-gives-the-decoder).
For growing groups this only controls entropy per site. Arbitrary
joint use of exact real-valued measurements is outside the conclusion.

The displayed-origin model needs only fixed width for triples. Store
the frame and next origin while emitting. Its minimum charge per site
after translation approaches $\log7-H(X)/n$ even with reordering and
cheap advice. Compare the [smaller product charge](FRESH_PRODUCT.md).
Replace 7 by 5 and use pentagon diagonal blocks $(i,2i)$. At exactly
theta rate the translated version forces loss $\tfrac12\log5$ per
letter while the aligned product has zero charge for pairs. This
refutes a graph-independent bound by a constant times theta deficit.
No rigidity of nonlinear codes is needed. A strict heptagon gap
remains possible.

The original product already has subexponential width. Thus existence
of good representatives at that width alone cannot settle capacity.
Test what survives removing prefix-dependent rotations. A removal
must preserve separation between distinct still-confusable prefixes.
