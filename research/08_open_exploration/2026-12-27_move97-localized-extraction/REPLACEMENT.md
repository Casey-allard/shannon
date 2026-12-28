# Simultaneous local replacements still allow high occupancy

**B55.** The [Stage 26 Hall test](../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_ANCHORED_MOTIF.md#a-maximality-test-and-its-limitation) lost the identities of neighbors when projected to averages. Here we retain every individual conflict and require simultaneous matching of the whole rival. B54 used near-optimal size alone. We add two families of necessary conditions for exact optimality.

Write $A_d=\alpha(C_7^{\boxtimes d})$ and $x\sim y$ for Lee distances at most one everywhere, including equality. Say that a code $C$ passes a rival code $T$ if there is an injection $g:T\to C$ with $x\sim g(x)$. Every maximum code passes every rival. Indeed, if any $D\subseteq T$ had fewer than $|D|$ neighbors in $C$, replacing those neighbors by $D$ would improve $C$. Apply Hall's theorem. Conversely, testing every rival already characterizes maximum size.

**Theorem.** There is a sequence of codes with root sizes tending to $\Theta(C_7)$ and [mean full-line fraction](EXPANSION.md#a-precise-test) at least $3/4-o(1)$ in **every** order. Each code passes all rivals of either form below.

1. Any subset of a product of independent cycle alphabets. This includes unions of faces of one such box.
2. Any code with up to two unrestricted axes and, on each other axis, letters lying in a prescribed adjacent pair. The letters in those pairs may vary arbitrarily with the word.

One injection is required per rival. There is no requirement that different rivals agree on the images of shared words. Neither the exact optimizer case nor the joint demand of these tests and B54's hereditary conclusion is settled here.

## Routing through blocks

At each node take a maximum code on some fresh axes. Each output selects a child on all remaining axes. The choice of subsequent blocks and translations may depend on the prefix. Use every axis along every path. A terminal can take a maximum code on all remaining axes at once. First divergence separates any two leaves. Every input has some confusable leaf by successive maximality at the nodes.

For family 1, the distinct projections onto the current block form a code. Match them to distinct outputs by Hall. For each projection the remaining tails lie in a product box, so recurse independently. This works for any such tree. It fails for general rivals even on two axes. Two singleton blocks give nine outputs, too few for a ten-word square.

For family 2 restrict every nonterminal block to a translated and coordinate-permuted copy of the [33-word cube $B$](../../../external/c7_proof_bundle/certificates/witness_k3_33.json). [The cube theorem](../../../ShannonC7/AlphaC7Cube.lean#L5679) supplies optimality.

**Finite lemma.** Choose an axis $i$ and adjacent pairs on the other two axes. One can assign each $y\in B$ one edge incident to $y_i$ so that every input $x$ in the resulting $7\times2\times2$ box has a confusable output whose assigned edge contains $x_i$. In [the certificate](data/edge_signs.txt) each row gives the zero-based axis, the two starting letters in increasing order of the other axes, and one sign per output in the linked file's order. A sign selects the second endpoint $y_i\pm1$ modulo seven. [The verifier](checks/verify_edges.py) checks the code and all $3\cdot7^2\cdot28=4116$ inputs directly. [The search](find_edges.py) is unnecessary for verification. Relabeling transports the lemma to each allowed copy.

Induct on the remaining axes. At a terminal apply Hall to the remaining rival. At an internal node consider how many unrestricted axes occur in the block.

- **Zero.** Route each input to any confusable output. All input projections lie in one clique.
- **One.** Route using the finite lemma. Inputs sent to the same output have their unrestricted letters on one common edge. Their other two letters already lie on prescribed edges.
- **Two.** Outside the block every pair of tails is confusable. Hence the projections of distinct rivals are distinct and form a code. Match injectively into this maximum block.

In every case inputs routed together have mutually confusable projections. Their tails are therefore distinct and form a code of the required type on the child axes. Recurse. Outputs differing at an earlier node can never coincide as leaves. This proves the claim even when the two axes occur in different blocks on different paths.

## A high-occupancy tree with these blocks

Use the [feedback covering proof](EXPANSION.md#a-construction-that-defeats-the-proposed-margin) with bulk length $N=3m$ and alphabet $B$. For any set of at least $N/4$ expanded bulk axes, cyclically rotate the blocks after a minimum partial sum of $s_j-3/4$, where $s_j$ counts expanded axes in block $j$. Every prefix of length $l$ has at least $3l/4$ marks. Under independent uniform translations at each prefix, the probability a given output box hits a fixed point in block $j$ is $p_j=(2/7)^3(3/2)^{s_j}$. Thus
$$P_l=\prod_{j\le l}33p_j\ge\rho^l,\quad \rho=33(2/7)^3(3/2)^{3/4},\quad \rho^4=16394171904/13841287201>1.$$

For the number $X$ of hitting leaves, group ordered pairs by common prefix length. At divergence the joint hit probability is at most the single hit probability, and thereafter translations are independent. Including identical pairs gives
$$\frac{\mathbb E X^2}{(\mathbb E X)^2}\le P_m^{-1}+\sum_{l=0}^{m-1}(p_{l+1}P_l)^{-1}\le 1+(7/2)^3/(1-1/\rho)=L.$$
Hence a tree hits with probability at least $1/L$. Use $r=\lceil L(N\log14+1)\rceil$ independent trees for each of the $m$ rotations. A union bound over at most $14^N$ choices of marks and point gives simultaneous coverage for one fixed family.

Use a header of $h=3\lceil\log_{33}(mr+1)\rceil$ axes formed by consecutive $B$ blocks. Assign the covering trees to distinct header words and one maximum $N$-code as a terminal to one more header word. **Fill every unused header word** with a copy of a covering tree. The entire construction now has the routing property. Its size is between $A_N$ and $A_{N+h}$, giving the asserted rate since $h=O(\log N)$.

After $h+\lceil N/4\rceil$ steps in any order the expanded union projects onto the whole bulk. At most $h\log7$ total logarithmic growth remains. By the [line estimate](EXPANSION.md#a-precise-test) the sum of $1-f$ over later steps is at most $h\log7/\log(7/6)$. This proves the uniform lower bound on the mean, well above the proposed threshold $0.65293\ldots$.

**Controls and decision.** Both pentagon maxima (the diagonal square and the nonlinear keyed fourth power) pass every rival by Hall. The cube certificate is specific to C7. There is no proposed global invariant, complement inequality or statistical trend to test on Haemers or W32.3. The calibration suite checks the baselines. A new replacement argument would need a rival outside these classes and a reason it detects a deficiency that matters for occupancy. Move to S4.
