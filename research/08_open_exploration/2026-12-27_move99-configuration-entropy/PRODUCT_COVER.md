# Marking costs on arbitrary dense subsets of product codes

[B53](../2026-12-27_move97-localized-extraction/SUBCODES.md) concerned extracting a large subset by deletion. [FLOWS](FLOWS.md) charges a word separately for each opposite letter used to cover a pair. A matching confined to pairs changing only one copy would be lost to sparse exceptions. We recover the cost by forcing coverage of **all simultaneous changes** within binary cells.

## Finite optimization on the base

Fix a code $B$ of length $d$, size $N$. For nonempty $S\subseteq[d]$ require a pair $u,v$ of distinct words of $B$ to be covered if all its separations lie in $S$. At each $u$ choose a distribution on subsets of its possible marks $(i,b)$ for $i\in S$. A subset hits $v$ if it includes some $(i,v_i)$ separated from $u_i$. Define $L(S)$ as the minimum mean number of marks for a uniform base word, subject to
$$
 \Pr_u(\text{hit }v)+\Pr_v(\text{hit }u)\ge1
$$
for every required pair. This is a finite linear program. Set $L(\varnothing)=0$. There is no assertion that the two events can be coupled to cover every required pair simultaneously.

Let $h_i$ be the sum over unordered separated letters of the maximum bipartite matching sizes between their slices of $B$, using pairs separated **solely** at $i$. Then
$$
 L(S)\ge N^{-1}\sum_{i\in S} h_i.
$$
Each edge in one such matching costs at least one in endpoint mark probabilities. Distinct graphs use distinct mark variables. For the singleton constraints alone there is equality by taking minimum vertex covers.

## Product lower bound

Let $C\subseteq B^r$ have $M$ elements. Choose any $k\to\infty$ axes, writing $S_t$ for the subset chosen in copy $t$. Suppose $\log(N^r/M)=o(k)$. Permit at most $M k e^{o(k)}$ exceptions among pairs of $C$ whose separations all lie on the chosen axes. Any marks covering the remaining required pairs cost on average at least
$$
 \boxed{\displaystyle \sum_{t=1}^r L(S_t)-o(k)}
$$
per word. Neither product structure of the marks nor a linear lower bound on $k/r$ is needed.

First prove this with no exceptions. Fix a nonempty pattern $S$ used in $m$ copies and a required base pair $u,v$. Partition each such copy into the single doubleton $\{u,v\}$ and all other singletons. Freeze all other copies. This partitions $B^r$ into binary cells of varying dimension $\ell$. In a cell, count a bit as marked at a word if its local marks hit the opposite base word there. Two distinct retained words differ only in active bits. Every separation is selected and every successful covering mark is counted at a changed bit. Thus these binary marks cover the entire retained cell.

For a cell retaining $s>0$ words the mean number of binary marks is at least
$$
 \ell/2-O\!\left(\sqrt{\ell\log(2^\ell/s)}\right).
$$
Apply [FLOWS](FLOWS.md) with the two distinct binary symbols separated, $P=I$, $T=2$, uniform handle, $R$ all ones and $\lambda_0=1$. The dual basis consists of the one opposite vector, the log estimate holds unchanged, and the sole pair of slices gives $r/(1+r)=1/2$ in the matching inequality with row target $r=1$. This bound applies even to highly dependent subsets.

Take a uniform word $X$ of $C$. The mean conditional log deficit within its cell is at most $\log(N^r/M)$ by the chain rule for relative entropy against the uniform product. Consequently the averaged error is $o(k)$ by Cauchy–Schwarz. The expected dimension is $2m/N+o(k)$ since
$$
 \sum_t D(\mathcal L(X_t)\Vert\mathrm{Unif}(B))\le\log(N^r/M)
$$
by entropy subadditivity, followed by Pinsker and Cauchy–Schwarz on the $m\le k$ positions. Thus the expected number of counted bits is at least $m/N-o(k)$.

Pass along any subsequence where all $m/k$ converge. For patterns of positive limiting density, choose a uniform slot of that pattern independently of $X$. Its symbol law tends to uniform by the same marginal estimate. The distributions of its local marks conditional on each symbol satisfy every displayed LP constraint up to $o(1)$ by the bit bound, simultaneously since the base is fixed. Any limit point is feasible, giving total cost at least $mL(S)-o(k)$ on these slots. The remaining nonempty patterns contribute at most $o(k)$ to the proposed lower bound. This proves the assertion on all subsequences.

Finally, an average shortfall of $\epsilon k$ for fixed $\epsilon>0$ would leave a positive fraction of words with individual shortfall at least $\epsilon k/2$, since $0\le\sum_t L(S_t)\le 2k$. On this subset take an independent set in the exception graph by random priorities. Its size is at least the subset size divided by one plus the induced mean degree, hence $M e^{-o(k)}$. Its inherited marks have no exceptions, contradicting the preceding result.

## An obstruction and its scope

[Exact enumeration](checks/allocation.py) gives the following sums of matchings on the repository's five-axis [367-word witness](../../../external/c7_proof_bundle/certificates/witness_k5_367.json). For each gap the algorithm orients letters by the positive displacement and places each word in separate left and right copies. The seven graphs in that computation are disjoint because each left letter has just one destination and vice versa.

| Axis | Gap two | Gap three | Total |
|---|---:|---:|---:|
| 1 | 357 | 335 | 692 |
| 2 | 361 | 334 | 695 |
| 3 | 357 | 335 | 692 |
| 4 | 359 | 334 | 693 |
| 5 | 359 | 333 | 692 |

Consequently **every** growing block in these powers costs at least $692/367-o(1)>1.88$ marks per selected axis per word. This defeats a universal construction below $\kappa\approx1.416131$ even after the allowed exceptions and subexponential thinning. The same tests give minima $49/33$ and $178/108$ for the 33- and 108-word controls. The result does not rule out an argument that needs rates above $367^{1/5}$, in particular one using an optimizer's full seven-slice PSD conditions. The product theorem takes its deficit relative to $B^r$, **not** to $T^{dr}$.
