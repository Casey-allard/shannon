# Why counting degree or using an arbitrary Gram matrix can fail

These are controls for [CHORD](../phase1_moves/CHORD.md). Neither has the near-theta hypothesis of [SUPPORTS](../phase1_moves/SUPPORTS.md). They isolate the need to use the actual code geometry in the positive perturbation argument.

## An actual code at low rate

The computer science reviewer proposed all ternary strings of length $k$, using letters $0,2,1$ for left, right and unspecified. A conflict is an opposite specified pair. Join words with **exactly one** conflict. The largest avoiding family has size $2^k$. Indeed split it by the last symbol into prefix families $F_0,F_2,F_1$. Then $F_0,F_2$ are disjoint and both $F_0\cup F_1,F_2\cup F_1$ avoid one conflict. Their sizes sum to at least the original size, so induction applies. Using only $0,1$ gives equality.

Use these strings on the marked block. For each distinct nonedge give the two words $0,2$ and every other word $1$ on a fresh exterior site. Append distinct binary identifiers of the words, repeating each bit $k$ times. This gives a separated code. All desired edges have at least $k$ ones in the identifiers and no exterior separation. Exterior-first predictors know the word exactly, so their predictions at a prescribed conflict disagree.

For random distance-two chords, let $L$ be the set of sites prescribed $\{0,2\}$. The CHORD edges are exactly the one-conflict pairs with conflict in $L$. Even after forbidding separations in $D$, the avoiding fraction is at most $(2/3)^{|L\setminus D|}$ by fixing all letters outside $L\setminus D$. A typical word has linearly many specified sites in $L$ since the joint hit probability is $2/21$. Each surviving such site gives at least $2^{k-1}$ partners by choosing any nonconflicting letters elsewhere. Yet **every edge has one separator**.

This example requires a very long exterior even if the encoding is changed. Consider pairs $x\in\{0,1\}^k,y\in\{2,1\}^k$ with disjoint specified sites, excluding the identical pair. There are $3^k-1$ such pairs needing exterior separation. Group them by an exterior site and the ordered separated letters there. Within one group combine each pair into a ternary string by retaining its specified sites. Two resulting strings conflicting exactly once would give a cross-pair $(x,y')$ or $(x',y)$ with exactly one conflict and also an exterior separation. This contradicts preservation of every one-conflict edge. Each group thus covers at most $2^k$ pairs. There are 28 ordered separated pairs per site, so at least $(3^k-1)/(28\cdot2^k)$ exterior sites are needed.

## A matrix with only singleton supports

The mathematics reviewer supplied a different control. Index by **all** words in $\mathbb Z_7^k$. Write $F=(I+A/4)/(3/2)$ with $A$ cycle adjacency and let $E$ have ones only at $(0,2),(2,0)$. Define
$$
 D=\sum_{i=1}^k F^{\otimes(i-1)}\otimes E\otimes F^{\otimes(k-i)}.
$$
Each positive entry has exactly one separator. Nonetheless $I+e^{ck}D$ is positive semidefinite for some $c>0$ and all sufficiently large $k$, with diagonal one and uniform Rayleigh quotient $1+2ke^{ck}/7$.

Indeed $F$ is positive definite and stochastic. Put $B=F^{-1/2}EF^{-1/2}$. Apply $s\ge-e^{-\eta s}/(e\eta)$ to the sum of the commuting one-site copies of $B$ and conjugate by $(F^{1/2})^{\otimes k}$. This gives
$$
 D\succeq -(e\eta)^{-1}(F^{1/2}e^{-\eta B}F^{1/2})^{\otimes k}.
$$
The local top eigenvalue starts simple at one with derivative $-2/7$ on the uniform unit vector. Fix small positive $\eta$ and then choose $c$ smaller than minus the log of that eigenvalue. Even deleting entries with fewer than $k/10$ ones is possible after reducing $c$. Their maximum row sum in $D$ is at most $k\Pr(\mathrm{Bin}(k-1,1/3)<k/10)$, exponentially small, bounding the norm of the symmetric deletion. This rules out inferring many patterns from a general PSD norm alone. The matrix lacks the prescribed tensor representation and the index set itself is not separated.

## A reduction for the remaining prediction question

Encode each site by 14 ternary entries indexed by the unordered separating pairs of heptagon letters. Specify the bit for the corresponding side if the letter is an endpoint, leaving it free otherwise. The resulting binary subcubes in dimension $14n$ are pairwise disjoint for a code, and the minimum Hamming distance of two subcubes equals the number of original separators exactly. This is where the first example spends so much dimension.

Here is a **sufficient condition**, still open. Fix $k\ge\beta n$ and a schedule as in CHORD. Suppose for some $\delta>0$ the pairs with at most $\delta k$ separations can be properly colored with at most $e^{10^{-7}k}$ colors. It suffices to color just those edges of the prescribed prediction graph, for all but exponentially few prescriptions. Then at theta rate exponentially many linearly separated support patterns follow **with** opposite predictions, without imposing a quota on each orbit.

Indeed retain a uniform half of the marked sites. Keep the original order, predictions and one-count threshold. The original score is at least $0.061k$ except with exponentially small probability by the same exponential moment calculation in CHORD, using $0.74-9(0.061)=0.191$ instead of $0.20$. Sampling without replacement gives score at least $0.06$ times the retained size except with exponentially small probability. Set all other corrections to zero. Use the original collapse coloring with only retained chords collapsed. It still costs at most $e^{0.000003k}$ colors. In each of these colors and each small-distance color, a set avoiding retained prediction edges with more than $\delta k$ separators has the same cancellation assignment as in CHORD. The first difference in a pure pair has the same original past. The worst high-score gain is $0.0000108\lfloor k/2\rfloor$, exceeding both color costs together by a linear margin. Thus an exponentially small fraction of words have no such retained partner. Apply the maximal-family argument of SUPPORTS on the single marked block. Retention here never recomputes the predictor.

If there are subexponentially many distinct sets of specified bits, group by that set and color inside each group as ordinary binary words of small Hamming distance. The binomial ball bound makes the exponent as small as needed by choosing $\delta$ small. In the full 14-entry encoding the specified positions already identify the letters, so that special case alone does not apply to high-rate codes.
