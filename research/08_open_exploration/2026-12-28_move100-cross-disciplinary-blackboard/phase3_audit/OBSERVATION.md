# B157 · Cheap adaptive schedules can change the fifth moment while Shannon information stays fixed

[CEILING](../phase1_moves/CEILING.md) treats a fixed observation below threshold.
[SHUFFLED](../phase1_moves/SHUFFLED.md) prices the number of possible query sets.
We change B100's fixed projection premise and distinguish the Shannon entropy of the chosen assignment from the logarithm of its range. The latter cannot be replaced by the former in the fifth moment lower bound.

## The order of pruning and optimization · universal reduction

The [G72](../G72.md) objection is correct for **one fixed policy**. For noiseless queries, restrict to the messages whose assignments lie in the typical family in the first-order proof below. This removes o(1) probability and leaves exp(o(n)) possible assignments on the retained messages. For the rare-branch example below simply remove the exceptional root. SHUFFLED then gives its fixed-set fifth-order lower bound. The Shannon calculation alone does not imply H₅ near k log 7.

**If the policy can be chosen after the code, the situation reverses.** Here is a direct reduction independent of translations, independence, optimality and the graph. For any law on n letters over a fixed alphabet of size q and any deterministic adaptive policy reading k≤n distinct sites noiselessly, there is another such policy with
$$
 H(S)\le h_2(n^{-2})+\log(2)/n,\qquad
 H_5(Y_{\rm new})\le H_5(Y_{\rm old})+\tfrac14\log(1+qn^3)
$$
for n≥2. S denotes the final unordered set. The change from B100 is that we concentrate all adaptive work inside one subtree, allowing large range on an event of small probability.

Stop each positive-probability path at the first prefix of probability at most n^{-2}, or at the leaf if earlier. There are at most n² continuing prefixes per level by disjointness, hence at most 1+qn³ stopped nodes. Partition the old sum of fifth powers by these nodes. Choose a node accounting for at least the reciprocal of that count times the total. Query its path sites in their fixed order on **all** messages. If the answers match, continue using its old subtree. Otherwise complete with one fixed list of unused sites. The chosen event is exactly preserved by determinism, and every old leaf under it retains its probability. This proves the moment comparison. For a leaf the assignment is constant. Otherwise the event has probability at most n^{-2} and only there can the set vary among at most 2^n choices. Conditioning gives the entropy bound.

Consequently minimizing raw H₅ over policies of vanishing assignment entropy and over arbitrary policies gives the same exponent, even on an adversarially thinned code, provided the policy can be redesigned. The proof works for any fixed Rényi order above one with 1/4 replaced by the reciprocal of order minus one. It does not exchange a single policy with a supremum over subcodes. In particular a positive linear gain in TRANSCRIPT survives the reduction, while no such gain yet upper-bounds code size. This removes the need to search for an entropy cost of selecting sites in that optimized test.

[Integer policy checks](../checks/stopped_prefix.py) cover the diagonal and keyed pentagons and full alphabets of sizes 7 and 27. The last two are tests of policy conversion only. No independence property enters.

## A uniform first-order control

Fix a finite menu of finite-output memoryless channels on seven letters, including blank and noiseless. For any attainable root rate R>1, take separated block codes of length d tending to infinity with B words and r=log(B)/d tending to log R. Use m=d blocks, n=md. At every prefix independently choose a uniform ordered d-tuple of remaining sites and independent uniform translations on them, then branch on the B translated block words. First divergence proves separation.

There exist such trees simultaneously satisfying the following for every sequence of subcodes of size M' with L=log(B^m/M')=o(n). Use uniform messages X in the subcode. A deterministic policy queries each site once, in any adaptive order, selecting the next site and channel from past answers. Blank completes unused sites. Let Y be its transcript and S its final assignment of channels to physical sites. If H(S)=o(n), then
$$
 I(X;Y)=\mathbb E\min(nr,A_S)+o(n),\quad
 A_s=\sum_i I_{\rm uniform}(W_{s_i}).
$$
All logs are natural. The menu is fixed before the tree, the policies may know the tree. This concerns Shannon information, including at threshold.

### Proof

First fix an assignment s. Write W for its product law, Q for the product of uniform-input output laws and P for the output under the realized full tree. Under the random tree and uniform message, condition on the true path, its node choices and the observed output z. Put D_j equal to the sum of log(W_i(z_i|x_i)/Q_i(z_i)) on the first jd queried tree sites. Group competitors by shared prefix as in CEILING. The split block costs at most 7^d and later fresh translations have mean ratio one even given their order. Thus
$$
 \mathbb E[P(z)/Q(z)\mid\text{path},z]\le 7^d\sum_{j=0}^m \exp(D_j-jdr).
$$
For any fixed small ε>0, simultaneously D_j=jd A_s/n ± εn except with exponentially small probability. Indeed the order is uniform, so the prefix sums of the bounded single-site means concentrate by sampling without replacement. Given the order the true letters are independent uniform and channel noises independent, with bounded information densities on realized pairs. Apply Hoeffding and sum over prefixes. Markov with factor exp(εn) bounds log(P/Q) above by (A_s−nr)₊+O(εn+d+log n). The lower bound follows from P≥W/B^m on the true pair and E_P[Q/P]≤1. Hence J=log(W/P) differs from min(nr,A_s) by O(εn+d+log n) except with exponentially small probability. Constants are uniform in s.

To choose one tree for all assignments, expose h=ceil(εm) initial levels. Below them the B^h equal-probability subtrees are conditionally independent. For each fixed s apply the preceding estimate on their remaining sites, using their own output laws. Each subtree's bad-pair probability is in [0,1] with conditional mean at most exp(−c n) for some c>0. Hoeffding bounds the chance their average exceeds exp(−c' n) by exp(−B^h exp(−2c'n)/2) for any sufficiently small c'<min(c,ε log(R)/4). This beats the exponential number of assignments. Given prefix v its output law P_v includes the fixed prefix symbols passed through their channels, so log(W/P_v) is exactly the suffix statistic. Since P≥B^{-h}P_v and E_{P_v}[P/P_v]≤1, changing back to P costs at most h log B+εn outside another exponentially small tail. Removing the prefix changed the target by O(hd). Choose trees satisfying these bounds eventually for each fixed ε=1/j, j≥3, by a diagonal choice over finite lists.

For a deterministic policy, the likelihood of every consistent transcript is the product likelihood for its assignment, with outputs reordered by site. For given s and site outputs there is at most one consistent transcript. Except with probability o(1), the assignment lies in a family of size exp(o(n)), by Markov on its surprisal with threshold √(n(H(S)+1)). Union-bound the fixed-s tails over that family and multiply by exp(L) for thinning. All realized J are bounded in absolute value by O(n), using the smallest positive menu transition and the true message contribution. Thus the expected J differs from the displayed target by o(n). Subtracting the divergence of the adaptive transcript law from the full-code transcript law for the same policy gives actual mutual information. This divergence is at most L by data processing.

## A rare branch reverses the fifth-order prediction

Use the full code and k whole-block sites (k a multiple of d with k/n tending to .02). Read the root block. On just one specified root answer follow the tree for the remaining queries. Otherwise use a fixed remaining set. Finish with blanks. Condition on the indicator of that answer, of probability 1/B. The other branch has fixed assignment and the special branch has at most 2^n sets. Thus H(S)≤h₂(1/B)+n log(2)/B=o(1), where h₂ is binary entropy in nats. Thus for R≥3.25 the Shannon answer entropy is k log 7+o(n). Yet the special branch contributes exactly
$$
 B^{k/d-1} B^{-5k/d}=B^{-1-4k/d}
$$
to the sum of fifth powers, since each such path is decoded uniquely. Hence H₅≤kr+log(B)/4. The reverse up to o(n) follows because each transcript leaves at most A_{n−k} continuations when R is capacity, or by choosing trees also satisfying SHUFFLED for R≥3.25 (both events have high probability). In particular at hypothetical theta rate this beats the [transcript threshold](../phase1_moves/TRANSCRIPT.md) while H(S) vanishes. The range of S can still be exponentially large. The resulting excess in that weighted count has no proved upper comparison giving a rate loss.

The first-order proof works with a transitive automorphism group in place of translations, including pentagon blocks (also nonlinear keyed blocks via products) and G27. It predicts no gap for any of them. No multiplicative functional or complement claim enters. This is an existence control at attainable rates, with no assertion about exact optimizers. A relevant outside comparison is [Cuff's high-probability soft covering](https://arxiv.org/abs/1508.01602). The independent subtrees here replace iid codewords.
