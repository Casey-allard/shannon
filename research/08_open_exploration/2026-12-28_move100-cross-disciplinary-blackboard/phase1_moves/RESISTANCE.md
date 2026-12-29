# How much of a melody can the signs hide?

[True prefixes](FIRST_MASK.md) · [Wave experiment](CLUES.md) · [Five windows](FIVE_WINDOWS.md) · [Local laws](WINDOW_LAWS.md)

FIRST_MASK discards pitches until it has one independent set. That need not be possible cheaply for a general posterior. Here we compare **two channels on the same arbitrary prior**. The price paid at adjacent inputs cancels across the entire melody. The calculus uses the connection between negative edges and [effective resistance](https://arxiv.org/abs/1408.2187), with a trace test for multiple negative edges. All steps are given below. This argument uses actual complete words.

## Sharp sign theorem

Write $D$ for independent fair additive noise in $\{-1,1\}$ and $E$ for fair noise in $\{0,1\}$. Let $\phi=(1+\sqrt5)/2$. For every law on a separated heptagon code of length $n$,
$$
 H(X\mid D^n(X))\le n\log\phi.
$$
The product of the independent triple $0,2,4$ with probabilities proportional to $(1,\phi,1)$ attains equality. There is no assumption on how many messages use each pitch or how different positions are coupled.

Reorder the pitches by steps of two. For a probability vector $p$, put $G(a,b)=(a+b)\log(a+b)-a\log a-b\log b$ with zero terms interpreted by continuity. Then
$$
 2[H(X\mid D(X))-H(X\mid E(X))]
 =F(p)=\sum_{ij\in P}G(p_i,p_j)-\sum_{ij\in N}G(p_i,p_j).
$$
Here $P$ is the cycle of step one in the new order and $N$ the cycle of step three. Each edge is counted once. The formula follows by grouping the two possible inputs at each output.

## The maximizing support

Take a maximizer and work on its positive support. Set $r_i=1/p_i$. In a direction $v_i=p_i f_i$ the second derivative of an edge term is
$$
 -(f_i-f_j)^2/(r_i+r_j).
$$
An edge leaving the support contributes identically zero. Subtracting the $p$-mean of $f$ makes the direction tangent without changing differences. Therefore on the support the Laplacian of $P$ must dominate that of $N$, with both using conductances $1/(r_i+r_j)$.

On a proper support the positive graph is a forest. A negative edge between components fails domination on a component indicator. Within a component, for a negative edge $ij$ put a unit voltage difference across its endpoints, dividing the drop on the positive path in proportion to resistance and extending constantly on branches. The positive energy is the reciprocal of the path resistance. This resistance exceeds $r_i+r_j$ because the two edge sets are disjoint and every internal vertex contributes twice. Even the single negative edge violates domination.

For full support let $L$ be the positive Laplacian on the six-dimensional constant-orthogonal space. If domination holds, conjugating by $L^{-1/2}$ and taking traces yields
$$
 \sum_{ij\in N} R_{ij}/(r_i+r_j)\le6,
 \qquad R_{ij}=(e_i-e_j)^tL^{-1}(e_i-e_j).
$$
The latter is the reciprocal minimum energy for a unit drop by Cauchy–Schwarz. Put $d=r_i+r_j$, let $A,B$ sum the internal resistances $r_k$ on the two paths, and put $S=\sum r_i$. The path energies add, so
$$
 R_{ij}/d=\frac{(d+2A)(d+2B)}{2dS}
 =1-\frac d{2S}+\frac{2AB}{dS}.
$$
Both paths have internal vertices. Since $N$ has degree two, summation gives strictly more than six. This rules out full support.

Only a support independent in $N$ remains. In original pitches this lies in a translated or reflected triple $0,2,4$. At shared outputs the middle input gets decoding probability $1/\phi$ and the outer input $1/\phi^2$. At unshared outputs decode exactly. Each input has expected log loss $\log\phi$, with the stated prior attaining the bound. Thus $\max F=2\log\phi$.

The same support proof works when $P$ is a cycle of length $m$ and $N$ any edge-disjoint 2-factor. For a longest consecutive positive path of $k$ vertices containing no negative edge, the optimal equivocation difference is $\log b$ for $b=2\cos(\pi/(k+2))$. Put $a_i=\sin(i\pi/(k+2))$. On an edge $i,i+1$ assign probability $a_i/(b a_{i+1})$ to $i$, the remainder $a_{i+2}/(b a_{i+1})$ to $i+1$. Products of the two decoding probabilities seen by each vertex equal $b^{-2}$ including the deterministic outer outputs. Use prior proportional to $a_i a_{i+1}$ on vertices $1,\ldots,k$. Shorter paths have no larger value, and the edge expression adds across components. On the pentagon the answer is $\log\sqrt2$. Keyed codes remain subject to the channel argument. No generic implication for W32.3 or Haemers graphs is used.

## Switching the whole melody

Switch the output channels from $D$ to $E$ one site at a time. Condition on the other hybrid outputs. The unchanged conditional input prior at that site is arbitrary. The output entropy increase is at most $\log\phi$ by the one-site result since both row entropies are $\log2$. Summing proves the theorem because $E^n$ determines a separated input. The support argument and the switch have been independently audited.

For ordinary noise $W=(u,1,u)/s$ write $M_i=1_{Z_i\ne X_i}$, $t=2u/s$. Conditional on this mask, zero positions reveal the input and the others use $D$. Hence
$$
 H(X\mid Z,M)\le nt\log\phi,\qquad
 H(M\mid Z)\ge H(X)-n\log T+nt\log(1/(u\phi)).
$$
The second line uses $H(Z)\le n\log7$, $H(W)=\log s+t\log(1/u)$. Thus even a rate near the verified lower checkpoint forces a linear amount of uncertainty about the **whole mask**.

These assertions hold up to $o(n)$ under any joint law with conditional noise divergence $e=o(n)$ from $W^n$. Indeed the mask has expected weight $nt+o(n)$. After revealing it, the sum of expected divergences of the active signs from fair given $X,M$ and later signs is at most $e$ by the reverse chain rule. Switch active sites left to right using fresh $E$ outputs. Given the other hybrid outputs and mask, replacing the current sign by a fresh fair one before applying the single-site comparison costs $o(n)$ total output entropy by Pinsker, data processing and finite-alphabet continuity. The original conditional output entropy given $X,M$ is at least $\mathbb E|M|\log2-e$. The final output still decodes. This gives the first inequality. For the second, $H(Z|X)=nH(W)+o(n)$ by the same chain argument.

Consequently under either near-target law of FIRST_MASK, every list depending on the observation with size at most
$$
 \exp\{n[t\log(1/(u\phi))-\epsilon]\}
$$
hits the true mask with exponentially small probability for fixed $\epsilon>0$. Otherwise condition on success along a subsequence of subexponential cost as in FIRST_MASK. The entropy bound contradicts list size. The threshold is about .0566294 nats per site. This is a necessary condition, not a sufficient condition for zero error.

## Exact quadratic comparison

A second endpoint admits a different sharp proof. Put $A_j$ for distance-$j$ adjacency. On nonnegative vectors the matrix
$$
 (1+1/\sqrt2)(I+A_1/2)-(I+A_2/2)
$$
is copositive. Minimize the quadratic on the probability simplex choosing minimum support. Redistributing the masses of adjacent vertices at fixed sum incurs strictly negative second derivative since the off-diagonal entry exceeds the diagonal. Hence no adjacent pair occurs. On the remaining independent triple the distance-two graph is a path with spectral radius $\sqrt2$, proving the claim.

Both compared kernels factor into sums of outer products of nonnegative edge indicators. Telescope their tensor difference and contract every other factor against such columns. Each remaining vector is nonnegative. Thus for every nonnegative amplitude on a separated code
$$
 v^t(I+A_2/2)^{\otimes n}v\le(1+1/\sqrt2)^n\|v\|^2.
$$
Equality uses products of path eigenvectors $(1,\sqrt2,1)$ on $0,2,4$. For signed amplitudes take absolute values. More generally for $D=bI+cA_2$, $b\ge2c\ge0$, the sharp norm root on separated sets is $b+\sqrt2 c$. Use the same comparison with $(b+\sqrt2 c)(I+A_1/2)$, observing $b+\sqrt2 c\ge 2\sqrt2 c$ and adding singleton columns. In particular the endpoint $B-B(1)A_1$ of [NEIGHBORS](NEIGHBORS.md) has exact root $B(0)+\sqrt2 B(2)=.97231558\ldots$ without a specified alphabet restriction. This settles that endpoint, not $B$ itself.

For any $p>1$ the largest ratio of sums of $p$th powers at the outputs of $D$ versus $E$ on one nonnegative prior tensorizes as an upper bound by the same successive replacement, with $D$ here again denoting the sign channel. At $p=2$ this ratio is the sharp quadratic constant just proved since $2D^tD=I+A_2/2$ and $2E^tE=I+A_1/2$. Its log right derivative at one equals the entropy comparison $\log\phi$, by uniform differentiability on the compact simplex ($x\log^2 x$ bounded). No formula at intermediate powers is assumed.
