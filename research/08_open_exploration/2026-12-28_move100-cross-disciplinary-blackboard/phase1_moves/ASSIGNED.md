# Forced pairs inside asymmetric rectangles

[Move 99's signed-flow theorem](../../2026-12-27_move99-configuration-entropy/FLOWS.md) applies to arbitrary assignments of pairs to separating coordinates. Its matching conclusion constrains the sum of two cut sizes. [ODDS](ODDS.md) keeps their ratio as well. This gives a localized consequence for arbitrary codes, independent of the special conditional independence hypothesis in the first application.

Let $C$ be a code of size $M$, $J$ any prescribed set of $k\to\infty$ coordinates, $\Delta=n\log T-\log M=o(k)$. Write $g_2=2\cos(\pi/7)-1$ and $g_3=2\cos(\pi/7)(1-g_2)$. The constants are the two nonzero off-diagonal entries of the complementary cycle Gram.

**Forced pair theorem.** At each $i\in J$ choose **one** unordered pair of letters $a_i,b_i$ at distance $d_i=2$ or 3. Choose arbitrary subsets $A_i,B_i$ of the two full word slices, possibly with knowledge of the entire code. Denote their fractions within their own slices by $s_i,t_i$, taking zero for an empty slice. Suppose for some fixed $\eta,\delta>0$ at least $\delta k$ axes have
$$
 g_{d_i}^2 s_i t_i-(1-s_i)(1-t_i)\ge\eta. \tag{1}
$$
Then at least $M\exp(\Omega_{\eta,\delta}(k))$ unordered pairs of distinct words satisfy **both** conditions below.

- All their separations occur in $J$.
- At **every** separating coordinate $i$, the two words lie on opposite sides of the prescribed rectangle $A_i\times B_i$.

The conclusion still holds if only the axes satisfying (1) are retained and all others treated as exterior. For example, use only the letters 0 and 2 in these rectangles, with fractions at least 95% and 15% respectively. The sum $1.10$ is below $2/(1+g_2)$. A complete bipartite graph with that rectangle removed still matches 90% of each equal-sized slice, above the Move 99 matching floor $2g_2/(1+g_2)$. Nevertheless (1) has slack over $0.049$. This separates the consequences of the two tests even for dense connected slice graphs. Taking only distance two localizes the twos and excludes threes. It **allows pure twos**, so this is not the earlier mixed-pair conclusion.

## Proof and quantifiers

If the asserted exponential lower bound fails, pass to a sequence with at most $Mk\exp(o(k))$ captured pairs. Delete these. Assign all remaining pairs to exterior separations whenever possible and otherwise to a separating coordinate outside its prescribed rectangle. Extend the assignment arbitrarily to the deleted pairs for applying FLOWS. On the surviving edges FLOWS provides PSD matrices with total absolute row error $o(kM)$. Hence at all but $o(k)$ axes every directed separated letter pair has absolute row error $o(M)$ in total. Symmetry shows all slice sizes are $M/7+o(M)$ there, by comparing opposite sums along the connected cycle of twos.

On two such slices of sizes $m,l$ the PSD block has identity diagonal blocks and a cross matrix $R$ of norm at most one. The row and column sums differ from $g=g_d$ by total $o(M)$. With $e,f$ normalized constant vectors on the two sides this implies $e^\top Rf=g+o(1)$, and testing either side against a centered indicator divided by the square root of the slice size gives $o(1)$ when the other side is constant. Indeed these tests cost at most the total absolute row or column errors divided by $\sqrt{ml}$. The estimates are uniform over all subsets.

For a zero rectangle of fractions $s,t$, split its normalized indicators into constant and centered parts. As in ODDS, this gives
$$
 gst\le\sqrt{s(1-s)t(1-t)}+o(1).
$$
This contradicts (1) on a positive fraction of axes. To see uniformity of the exponential constant, any failure to find positive constants for sufficiently small $\Delta/k$ and large $k$ gives a diagonal sequence with $\Delta/k\to0$ and at most $Mk\exp(o(k))$ captured pairs.

## Weighted version

For each $i\in J$ and each separated letter pair $a,b$, give a score $h_{i,b}(x)\in[0,1]$ to every word with $x_i=a$ and the reverse score to words on the other side. Suppose every pair with all separations in $J$, except at most $Mk\exp(o(k))$ pairs, has at least one separating coordinate with
$$
 h_{i,y_i}(x)+h_{i,x_i}(y)\le1 .
$$
Then
$$
 \frac1{kM}\sum_{i\in J}\sum_{x\in C}
 \sum_{b:\,d(x_i,b)\ge2}\log(2h_{i,b}(x))
 \ \le\ 2\Psi(g_2)+2\Psi(g_3)+o(1)
 \ \simeq\ 0.3160533+o(1).
$$
Assign every required pair at such a coordinate, deleting the exceptions. All cuts used in ODDS are now empty rectangles of the assigned graph. The displayed centered inequality implies the upper-tail domination there with uniform additive $o(1)$ by compactness of $[0,1]^2$. To control logs, first replace all scores by $(1-\epsilon)h+\epsilon/2$. The edge inequalities persist, and the original objective per score is at most the new one minus $\log(1-\epsilon)$. For fixed $\epsilon>0$ upper-tail errors cost $o(1)$ by integration of the bounded log range. The normalized slice-size errors cost $o(1)$ too. Sum seven unordered pairs per distance, using the two sides of mass $1/7+o(1)$, and let $\epsilon$ decrease to zero. Exceptional axes cost at most $4\log2$ each after dividing by $M$.

The two thresholds can also be used separately. In particular, using the neutral score $1/2$ on distance three charges only $2\Psi(g_2)\simeq0.016109$ for the twos. One would need scores exceeding this bound by a fixed margin on **all** putative theta-rate sequences to deduce strictness. A scalar mark count alone does not supply them.

**Controls.** On the pentagon the same proof uses the single separated distance and $g=2\cos(\pi/5)-1$. The two-letter diagonal and the keyed four-letter code meet the exact row constraints because their entire deficit is zero. No new spectrum point or conclusion on the Haemers graph is used. This is a consequence of the existing PSD condition on assigned edges. Its novelty within this approach is the arbitrary rectangular restriction, the quantified abundance after deletion and the weighted test.
