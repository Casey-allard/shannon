# The two requirements on support graphs are independent tests

[Gemini G03](G03.md) returned two separation mechanisms for the [induced-graph question](SUPPORT.md). These are the arguments checked by Codex. They exploit different parts of B56. Neither supplies a graph with both representations and exponential complement theta.

**Short biclique cover and small cliques.** Choose $N=\lfloor5^{13m/25}\rfloor$ vertices uniformly without replacement from the $m$th strong power of the pentagon. Nonedges are covered by at most $3m$ bicliques since three stars centered at a vertex cover of the complementary pentagon suffice on each axis. Each clique lies in one of $5^m$ edge boxes, each of size $2^m$. The probability of 25 sampled vertices in some box is at most
$$
5^m N^{25}(2/5)^{25m}\le(2^{25}/5^{11})^m<1.
$$
For every choice of sample the induced graph $G$ has $\vartheta(\overline G)\ge N/5^{m/2}$. Indeed restrict the tensor of $I+(\sqrt5-1)A/2$ to the sample and divide by $N$. This matrix has trace one, vanishes on nonedges and dominates $J/(N5^{m/2})$ by the pentagon spectrum. Hence a bounded clique number and short nonedge cover allow exponential growth. The [quotient control](../2026-12-27_move99-configuration-entropy/QUOTIENT.md) obtains the same separation for the actual quotient alphabet and also rules out large subfamilies under the native linear checks of bounded rank density.

**Small alternating rank.** Take the $N=(7^{2k}-1)/6$ projective points in a nondegenerate alternating space of dimension $2k$ over $\mathbb F_7$. Join two points if their pairing is nonzero. Choosing representatives gives an alternating matrix of rank at most $2k$ nonzero on edges. Let $B$ include all orthogonal pairs, including the diagonal. The row sum is $(7^{2k-1}-1)/6$ and two distinct rows intersect in $(7^{2k-2}-1)/6$ positions by independence of the two linear forms. Hence $B^2=7^{2k-2}I+cJ$ with $c=(7^{2k-2}-1)/6$. The adjacency matrix $A=J-B$ has degree $7^{2k-1}$ and eigenvalues on constants' orthogonal complement of absolute value $7^{k-1}$. Thus $(I+A/7^{k-1})/N$ is feasible for complement theta with objective $1+7^k$.

However, the two sides of any nonedge biclique span mutually orthogonal spaces. Their dimensions sum to at most $2k$, so their cardinality product is at most $7^{2k}/36$. Covering the $\Theta(N^2)$ nonedges takes $\Omega(N)$ bicliques as $k$ grows.

**Decision.** Small alternating rank and short nonedge covers must be used together. The pentagon lower estimate on complement theta is sufficient and gives no converse on the size of a hypothetical family. We do not use the proposed converse through a larger cycle. These controls test graph representations only.
