# Why the two-symbol clique method can fail for every signing

[Middle levels](MIDDLE.md) · [Exact checks](../checks/lift_entropy.py) · [Base wiring](FEED.md)

B122 obtains a rate loss from a clique using at most two symbols on each input board. The middle-level construction finds such a clique for every signing but its guaranteed exponent vanishes as the cover degree grows. Could better choices give an exponential clique of this kind?

**Theorem.** There are connected covers of the four-level wiring at the target ratio with girth tending to infinity such that, for every signing, every clique with at most two projected symbols per board has size $\exp(o(m))$. Here $m$ counts lifted boards. The same bound holds with $o(m)$ exceptional boards by fixing their symbols at cost $49^{o(m)}$. In particular this includes all binary directions from $D$, even if selected separately for each board after seeing the graph. This does not bound arbitrary cliques or lower-bound the independent density.

## Local entropy accounting

Translate a clique to contain zero. On a binary board write its symbols as $0,x$ with $x\in D\setminus\{0\}$ (choose any such direction if inactive). Its symbol is encoded by a bit. Each row's outputs belong to either $\{0,1\}$ or $\{0,-1\}$ since no larger clique exists on the heptagon. Assign the following weights using the absolute port evaluation.

| Magnitude | Ports 1,2 | Port 3 | Ports 4,5 |
|---|---:|---:|---:|
| 0 or 1 | 0 | 0 | 0 |
| 2 | .423 | .577 | 1/3 |
| 3 | 1/3 | 1/3 | 1/3 |

These are exact rational numbers. For each board the weights sum to at least one by enumeration. For each row, fix the incidence signs, directions and allowed output pair. For any joint distribution of feasible bits,
$$H(B_1,\ldots,B_d)\le\sum_i(1-w_i)H(B_i). \tag{1}$$
If weights sum to at most one, any positive-weight bit is determined by the others since toggling it alone exits the pair. Average the inequalities dropping each such bit, with the remaining weight on ordinary subadditivity.

For rows of types $111,222,34,355,345,45$ (indices of ports), an overweight row always has three positive weights. Direct checking of all signed evaluations shows at most three feasible patterns. In the three-pattern case each bit singles out one distinct pattern up to complementation. With two patterns at least two bits change, and the sum of their entropy coefficients is at least one. Thus it remains to prove for probabilities $p,q,r$ and binary entropy $h$
$$H(p,q,r)\le a h(p)+b(h(q)+h(r))$$
for $(a,b)=(.577,.577)$ or $(.423,2/3)$. Indeed these lower-bound the coefficients on equal-port and mixed triples respectively. Take $p$ largest, as the largest probability also has largest binary entropy and $a\le b$.

For fixed $t=q+r\le2/3$ the second derivative of the difference in $q$ is
$$(1-b)t/(qr)-b(2-t)/(1-t+qr)\ge0,$$
using $qr\le t^2/4$ and $t\le2(1-b)$. By continuity and symmetry it suffices to check $q=r=t/2$. The difference is
$$F(p)=(a-1)h(p)+2b h((1-p)/2)-(1-p)\log2.$$
The sign of $F''$ on $(1/3,1)$ is that of $(1-a)+(1-a-2b)p$. In both cases $F(1)=0$. In the symmetric case $F'(1/3)=0$ and $F'$ first increases then decreases. The other endpoint is positive by $3^{731}>2^{1154}$. In the asymmetric case $F$ is convex through $.60$ and eventually concave. The derivative changes from negative at $.59$ to positive at $.60$. The only interior minimum is above $F(.59)+.01 F'(.59)>0$. The checker proves these signs by clearing denominators in the log coefficients and comparing integer products.

For vectors of $r$ bits at each port, each column obeying the same window constraint, (1) holds unchanged. Apply it conditional on all previous columns, then drop the other ports' histories from each marginal conditioning.

## Counting random lifts

Fix a finite base with $M$ boards and use an independent uniform permutation of $n$ sheets on each incidence. Take $r$ ordered members of a binary clique containing zero, allowing repetition. A board label is its direction $X$ and its $r$ bits $B$. The alphabet size is $L=22\cdot2^r$. For base board $i$ fix the type (empirical distribution) $P_i$ of these labels across sheets. There are at most $\exp(nH(P_i))$ arrangements. Given all arrangements, the sequences arriving at any row are independent uniform permutations of the respective lists. This randomness is independent across rows, including those sharing a board.

For a row of degree $d$ the probability of a given joint type $R$ is at most
$$(n+1)^{dL}\exp\{n[H(R)-\sum_{i\text{ in row}}H(P_i)]\}.$$
This follows by dividing the joint multinomial count by the product of marginal multinomial counts. There are at most $(n+1)^{L^d}$ joint types per row and $(n+1)^L$ types per board.

Only consider joint types supported on labels feasible for some signs and window, allowed to vary by sheet. Store a feasible choice as metadata together with all incident directions. This costs bounded entropy per row independent of $r$. Conditional on the metadata apply (1) to the bit vectors. Dropping conditioning except for the local direction (which determines its weight) gives
$$H(R)\le O(1)+\sum_i\sum_x P_i(X=x)(1-w_i(x))H_{P_i}(B\mid X=x).$$
Thus the row probability pays at least the weighted bit entropies up to constant terms. Summing over rows pays the entire bit entropy of every board. Direction entropies left from counting arrangements are bounded by $\log22$ each.

Consequently the expected number of candidate labelings is at most
$$\exp\{O(Mn)+O(M L^3\log(n+1))\}.$$
All constants are independent of $r$ and of the base. Take $r=\lfloor(\log_2 n)/4\rfloor$. The second term in the exponent is $o(Mn)$. A clique of size $K$ for even one signing yields at least $K^r$ labelings by fixing its directions and choosing the ordered tuple freely. Markov's inequality gives $\log K=O(Mn/\log n)$ with probability tending to one.

Finally take connected high-girth bases from the [binary covers](REGULAR.md#forcing-arbitrary-finite-support-tests-to-pass) with the ratios in B123. Further covers preserve the girth lower bound. The random lift is connected with probability tending to one. Relabel sheets along a spanning tree to trivialize those permutations. The remaining permutations are independent uniform and there are at least two by the edge count. Nontransitivity would give an invariant set of size $1\le j\le n/2$, with union bound $\sum_j\binom nj^{-1}=o(1)$. Choosing growing lift degrees gives the claimed family.
