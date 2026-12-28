# Assigning every pair while excluding bounded odd cycles

**Decision (B77).** B75 left exponentially many pairs per word without an assignment. Its hidden restriction was to keep a fixed assignment between groups while repairing the within-group pairs. Here both assignments are designed together. We lose arbitrarily little in rate and omit **zero** pairs. This works at the true capacity of every finite graph. It does not increase that capacity.

The input is Raphael Steiner's [multicolor Ramsey construction, proof of Lemma 3.1](https://arxiv.org/html/2608.02537v1#S3), especially invariants (i)–(iv), building on the triangle construction credited there. The superexponential Ramsey number alone does not give the required separation at a physical coordinate. Use a **prescribed** secondary coloring by physical positions, expand the vertex colors into codewords, and let the palette size grow at a fixed alphabet. We give the proof, including an elementary version of the two-sided guessing step for which efficiency is immaterial.

## One increase of the excluded length

Let $B=\{w_1,\ldots,w_q\}$ be a code on any finite confusability graph, of block length $n$. Assign every pair of different words one separating coordinate $\tau(a,b)\in[n]$. Suppose each assigned graph has no odd cycle through length $2r+1$, meaning no odd cycle of length at most that number. This is vacuous at $r=0$.

For fixed $q\ge2$ and each sufficiently large $t$ there exists a subcode of $B^{qt}$ of size
$$
 q^{qt}\exp(-O_q(\log t))
$$
with a legal assignment free of odd cycles through $2r+3$ on **every** physical coordinate. In fact each output word uses each block symbol exactly $t$ times. We may take a different subcode and new assignments at the next lift.

**Guessing.** Fix a finite $s$ and functions $f,g:[q]^s\to[q]^s$ such that for any $x,y$ some $x_i=f(y)_i$ or some $y_i=g(x)_i$. Here is one wasteful choice. Use the first $q$ entries of $x$ as a key. Index the right positions by all functions from the key space to $[q]$ and take $s$ to be their count. At each right position $g(x)$ evaluates its function on the key. For fixed $y$ fewer than $q$ keys can miss every right guess. Otherwise one of the functions takes those $q$ keys bijectively onto $[q]$ and hits the corresponding entry of $y$ for one of them. Assign each surviving key a distinct left position among the first $q$ and set $f(y)$ there to its key entry at that position. Fill unused guesses arbitrarily. This proves the claim. For a much smaller $s$ see [Steiner, Lemma 2.1](https://arxiv.org/html/2608.02537v1#S2).

**Palettes.** At stage $j$ choose a family of $t$-subsets of $[jt]$ with $|P\setminus Q|\ge s$ for distinct members. Greedy selection gives at least
$$
 \binom{jt}{t}\bigg/\sum_{d=0}^{s-1}\binom{t}{d}\binom{(j-1)t}{d}
$$
members, by deleting the forbidden neighbors after each choice. The denominator is polynomial in $t$ for fixed $q$. Start at stage 1 with just the string of $t$ ones. For $j=2,\ldots,q$, put the symbol $j$ in the positions of a palette $P$ and insert an entire previous-stage string, in order, in its complement. Each string has a unique history. The numerator product is $(qt)!/(t!)^q$, giving the claimed size by Stirling's formula.

**Edge assignment.** At each stage each pair receives a primary position $c$ of differing symbols and the secondary position $\tau$ of those symbols. Within a common palette copy the previous assignment, relabeling the primary positions in order. Between different palettes $P,Q$ orient by a fixed ordering of the palettes and fix ordered lists of $s$ distinct positions in $Q\setminus P$ and $P\setminus Q$, respectively. Let $x$ be the first string's entries on the first list and $y$ the second string's on the second list. Pick a successful guess and use its listed position $c$. On one side the symbol is $j$, on the other it is strictly smaller. Thus $(c,\tau)$ is a separating physical coordinate after substituting $a\mapsto w_a$.

For fixed palettes and fixed string on the side with symbol $j$ at $c$, all its neighbors in the other palette assigned primary position $c$ have the **same** symbol there. Indeed the guess at that position is a function of the fixed string and the two palettes. No consistency across different other palettes is needed.

**Odd cycles.** Induct on $j$. A cycle of odd length at most $2r+3$ assigned throughout to $(c,b)$ projects by the symbols at $c$ to a closed odd walk in the original $\tau=b$ graph. Its length must be $2r+3$, and all projected symbols must be distinct around it. A repetition splits off a shorter closed odd walk, which contains an odd cycle. If the symbol $j$ is absent then the cycle lies in one palette, since inter-palette edges at $c$ require an endpoint labeled $j$. The previous stage excludes this. If $j$ occurs it occurs only once. The path remaining after removing it lies in one other palette. The two neighbors of the removed vertex therefore have equal projected symbols by the guess property, another contradiction. Stage 1 has no edges.

## Consequences

1. For each fixed $L$, take the supremum of root code sizes subject to such an assignment avoiding odd cycles through $L$. It equals the ordinary Shannon capacity. Indeed start from **any** finite code and apply the lift a finite number of times, choosing at each step a sufficiently large $t$ for arbitrarily small total log-rate loss. Each input alphabet is fixed before that step. Singleton codes are trivial. One can let $L$ tend to infinity by a diagonal sequence, without a prescribed speed.
2. In [the ternary question](FACE.md) this gives $R_L=3$. For any finite graph $F$ with edges interpreted as separations, the supremum of OR-capacities of $F\times G$ over targets $G$ of odd girth greater than $L$ equals the OR-capacity of $F$. Label by the word vertex in the disjoint union of the assigned graphs, one component per position. This is a statement about a **supremum**. It gives no product formula for a prescribed $G$.
3. For the heptagon the same labeling works even if we apply the extra separation test to all letters. Thus $\sup_G\Theta(H(G))=\Theta(C_7)$ for the [split graphs](G16-REVIEW.md), by the lift and collapse. In particular $\Lambda_L=T$ if $\Theta(C_7)=T$. Conversely $\Lambda_L=T$ implies sharpness by collapse. More quantitatively, writing $A=\Theta(C_7)$, every mixed code has size at most $A^{k+m}$. Since $A\le T$, its normalized root is at most $A(A/T)^{m/k}\le A$. Taking $m=0$ gives **$\Lambda_L=A$ unconditionally for every fixed $L$**. Under sharpness one may also append an exterior as in [G16 review](G16-REVIEW.md). Reassign to the exterior whenever possible, retaining only subgraphs in the prefix. Every prefix site then avoids all the specified short odd cycles on every triple, with no exceptions.
4. The bounded prediction is consequently equivalent to strictness itself. A contradiction from theta sharpness cannot take bounded odd cycles as an independently available consequence of rate. [Robust non-bipartiteness](TRIANGLES.md) allows long odd cycles. [Product loss bounds](RAMSEY.md) are compatible even in the first step, where the log loss can grow logarithmically. B76's [binary conversion](BINARY.md) uses targets that may grow with the output size. The proof does not give a fixed finite target attaining the supremum, or $O(L)$ bits independent of accuracy.

The lift preserves physical separations by using whole inner words. It applies to W32.3 controls, both pentagon tests including nonlinear keyed words, and any actual code on the Haemers graph. It assumes no equality between capacity and theta for any graph. No claim of a new capacity value or a Lean proof is made.

## Label budgets

For any fixed accuracy and cutoff, keep one lifted finite code and its finite target. Repeating the code and assigning pairs in the first differing factor uses the same target. Pull back the label at the chosen position of each factor. Fixed padding costs vanishing rate. Thus for **any** bit budget tending to infinity with length, use the [binary conversion](BINARY.md) on each successive finite witness and increase the cutoff and accuracy only once the length permits that witness, its padding loss and the required bits. This gives the full limiting rate with diverging odd girth. It does not give a dimension bound at a fixed cutoff uniform in accuracy.
