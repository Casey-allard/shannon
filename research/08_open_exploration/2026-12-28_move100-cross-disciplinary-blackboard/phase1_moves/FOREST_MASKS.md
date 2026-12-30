# Choosing the occupied positions as the message

[Polar phases](POLAR.md) ask for **some** set of many axes where a nonlinear replacement is cheap. [G167](../G167.md#adjudication) gives a gadget on a prescribed set. This leaves the order of quantifiers open. The [B55 tree](../../2026-12-27_move97-localized-extraction/REPLACEMENT.md) used adaptive block choices for matching tests. Here the tree chooses fresh positions independently at each node to cover **every possible cut**. The positions themselves can also encode the full message, as Casey suggested.

## A finite forest estimate

A partial word fixes letters in a domain of d out of n positions. Two words must have a common fixed position with gap two or three. Wildcards cannot distinguish a pair. Put $A_b=\alpha(C_7^{\boxtimes b})$, $c=\Theta(C_7)$ and use natural logs.

Let $d=bL$, $d+k\le n$. At each node independently draw a uniform b-subset of the positions unused along the path, use increasing order there and branch by the M words of a fixed separated b-code. Stop after L blocks. Leaves are separated at the first branch where they differ. Once the tree is fixed, encoding uses no feedback.

Fix a k-set J. Let $Z_j$ count paths avoiding J through depth j. Given the history, each surviving node independently has M surviving children with probability
$$
 p_j=\binom{n-jb-k}b/\binom{n-jb}b,
$$
and zero otherwise. Thus $\mu_j=\mathbb E Z_j=M^j\binom{n-jb}k/\binom nk$. The successive ratios $Mp_j$ are **nonincreasing** since every factor $1-k/(n-jb-i)$ decreases or stays constant. Log concavity gives $\mu_j\ge\min(1,\mu_L)$. The conditional variance recursion gives
$$
 \frac{\mathbb E Z_{j+1}^2}{\mu_{j+1}^2}
 =\frac{\mathbb E Z_j^2}{\mu_j^2}+\frac{M(1-p_j)}{\mu_{j+1}}.
$$
By Cauchy on the survival event,
$$
 \Pr(Z_L>0)\ \ge\ \frac{\min(1,\mu_L)}{1+LM}. \tag{1}
$$
This is a finite calculation for a branching process in a varying environment, see [Kersting](https://arxiv.org/abs/1703.01960) for the broader theory. No limiting survival theorem is used.

## Exact cost of distinct domains

Let $U(n,d)$ be the maximum number of separated partial words, **at most one per d-set**. For $k=n-d$, avoiding J forces the domain to equal its complement. Sum (1) over J, take one tree with at least the expected number of distinct domains, then one leaf per domain. Hence
$$
 \frac{\min(\binom nd,M^L)}{1+LM}\le U(n,d)\le\min(\binom nd,c^d).
$$
For the second upper bound take t copies of a partial code of size U. For each of its $U^t$ partial words fill its empty positions in increasing order with an arbitrary word of a largest ordinary length-$t(n-d)$ code. Different partial words remain separated on common fixed positions. Fillings of the same partial word separate on the same empty positions. Thus $U^t A_{t(n-d)}\le A_{tn}$, with $A_0=1$. Take t-th roots and limits.

For any $d/n\to x$ this proves
$$
 \boxed{\lim\frac{\log U(n,d)}n=\min\{h(x),x\log c\}}
$$
where h is binary entropy in nats. First hold b fixed, reserve $d\bmod b$ positions fixed alike in every word and apply the lower estimate on the rest with $M=A_b$. Then take $b\to\infty$. The entropy upper bound handles both endpoints.

In particular $\lim U(2d,d)^{1/d}=c$ since $T=\vartheta(C_7)<4$. This does not count empty positions as extra transmitted bits. The rate is per fixed position, justified by filling. Even the critical density $x_*$ defined by $h(x_*)=x_*\log T$ gives an exact two-way target. Since $h(x)/x$ decreases strictly from infinity to zero, this interior root is unique. At $d=\lfloor x_* n\rfloor$ the exponential loss of realizable supports among all domains is exactly
$$
 \lim\frac1n\log\frac{\binom nd}{U(n,d)}=x_*\log(T/c).
$$
An upper bound on the density alone must be exponential to prove strictness. Conversely a family on an $\exp(-o(n))$ fraction of those domains would prove equality. The forest construction uses ordinary codes as input and does not supply that family unconditionally.

### All cuts, with a cost in trees

Let F be the fewest separated partial families of fixed domain size d needed so **each** k-set is avoided by a domain in at least one family. Repeated domains in a family buy nothing. Each domain avoids $\binom{n-d}k$ sets. Conversely by (1), $\lceil 2n(1+LM)/\min(1,\mu_L)\rceil$ independent trees suffice, since $2^n e^{-2n}<1$. For $d/n\to x,\ k/n\to y,\ d+k\le n$ this gives
$$
 \lim n^{-1}\log F=\left[h(y)-(1-x)h(y/(1-x))-x\log c\right]_+ .
$$
At $x=1$ interpret the middle term as zero. For a remainder use one last block of smaller size with a single choice, uniformly located among unused positions. Its final mean is $M^{\lfloor d/b\rfloor}\binom{n-d}k/\binom nk$. The previous means are bounded below by the smaller of one and this final mean. The variance estimate merely adds one more term. Take b to infinity after n as before.

## The unpruned phase strategy fails on every linear cut at once

Write $B=3.228808374\ldots$ for the exact polar theta price. The useful comparison is
$$
 (TB^2)^{1/3}<3.2584=R<3.2588<R_0=3.258840066\ldots,
$$
where $R_0$ is the [formalized lower checkpoint](../../../../ShannonC7/Main.lean). The [integer checker](../checks/forest_masks.py) verifies the strict margin using rational enclosures. In particular ordinary codes of size $\lfloor R^m\rfloor$ exist for all sufficiently large m. Use a singleton for unavailable short lengths.

For each $1\le k\le n$ set $m=\min(n,\lfloor3k/2\rfloor)$ and $d=n-m$. Use the forest with $b=1$, letters $0,2,4$, and depth d. Before every nonempty step $n-j>3k/2$, so $p_j\ge1/3$. The normalized second moment is at most $1+2n$. Use $2n(1+2n)$ trees for each k. There is a simultaneous choice avoiding every J of every size by the same union bound, since J determines k. At depth zero the empty path already works.

At each leaf put the ordinary length-m code in its remaining positions. Prefix the tree and k index with distinct ternary tags of length $\ell=O(\log n)$ using the same three separated letters. This is one ordinary code. Its size is at most a polynomial times $R^n$ since each tree contributes at most $3^{n-m}R^m$. Depth zero supplies rate R.

After **any** selection of k data axes J and s tag axes to replace by phases, choose a leaf avoiding J. All positions outside its m open data sites are constant there before replacement. The s tag replacements may still be arbitrary functions of the message. If missed pairs can be repaired with r colors, restriction to this leaf and the [product handle](POLAR.md#rate-consequence-for-arbitrary-nonlinear-codes) give
$$
 \lfloor R^m\rfloor\le r T^{m-k} B^{k+s},\qquad
 \log r\ge \frac k2\log\frac{R^3}{TB^2}-\ell\log B-O(1).
$$
Indeed $m\le3k/2$ and $\log(R/T)<0$. For any linear number of replacements, k is linear. This proves exponential repair cost simultaneously for every such cut, without any affine assumption or hypothesis about theta attainment. Even independent retention with probability $\exp(-o(n))$ preserves this conclusion with high probability. For each fixed positive linear threshold, pick one witness leaf per J above threshold. Its expected retained size is exponential and the probability of losing more than half that expectation is doubly exponentially small by the binomial Chernoff bound. Union over at most $2^n$ leaves.

## Selective removal changes the answer at the same rate

One additional branch with its own tag can carry **any** ordinary n-code. Take $\lfloor n/10000\rfloor$ sites with alphabet $0,2,4$ and ordinary codes of rate tending to 3.2588 on the rest. The total root tends to $3^{1/10000}3.2588^{9999/10000}>R$. The forest is an exponentially small fraction of the combined code. Nevertheless it forces the same lower bound on repair colors for every linear cut. Delete only the forest and all ternary sites can be replaced at once with no repair, by mapping their three letters to a triangle in the marked torus.

Thus random thinning, testing every axis choice and allowing arbitrary nonlinear phases still leave a rare-message obstruction. A rate argument must allow deliberate selection of a large subcode or incorporate the actual mass. The new distinct-domain target avoids requiring **every** message to pass an auxiliary test. A subexponential loss in the number of represented domains is harmless there.

**Controls.** The forest identity uses only separation and applies to every fixed graph, including the pentagon, its keyed-power examples, W32.3 and Haemers' graph with their own capacities. It never substitutes theta for unknown capacity. The polar obstruction needs the specific strict margin above, which fails for the pentagon. No new numerical bound on the heptagon follows.
