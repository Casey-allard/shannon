# Repairing a distribution of states without paying for the entire memory

Use [the one-letter table convention](FLOW_PRICE.md). A law q on legal triples has source I and destination J. Put $p=\mathcal L(I)$, $s=\mathcal L(J)$, $e_j=(s_j-p_j)_+$, $\delta=\sum e_j$. For positive discrepancy let $r=e/\delta$ and $b=(p-s)_+/\delta$. Given J mark a flag F with probability $e_J/s_J$ on positive masses. Logs are natural.

For any independent set D of H and clique K of H, one may conditionally exploit independent choices at the surplus and free choices at the deficit. The precise version uses $L_H(r)=\min_a\mathbb E_r[-\log a_J]$ over inclusion probabilities of random independent sets of H. Define $L_{\bar H}$ analogously using cliques. Then
$$
 \boxed{\log\Theta(G)\ge H(q)-H(p)-I(J;F)
 -\delta L_H(r)+\delta[H(b)-L_{\bar H}(b)].}
$$
Omit the last three terms for zero discrepancy. Singleton sets alone give the simpler penalty $I(J;F)+\delta H(r)$ with $I(J;F)=h(\delta)-\sum s_j h(e_j/s_j)$. This improves the cost of specifying arbitrary reset positions. The independent-set saving and the clique gain concern different ends of the same reset.

## Direct construction

Take rational q and a large multiple N of its denominator. Start from one array of N states of type p. At each round, for each surviving history take every array of transitions of joint type q consistent with its source array. By multinomial counts there are $\exp(N[H(q)-H(p)]-O(\log N))$ extensions per history for fixed alphabets. For each resulting array of type s, exactly $\prod_j\binom{Ns_j}{Ne_j}$ masks select the desired surplus. Among the $\binom N{N\delta}$ masks choose one retaining at least the average number of extended histories. This costs $NI(J;F)+O(\log N)$ in log count.

On flagged positions sample one independent set per position from an optimizing distribution, shared by all histories. Keep histories whose flagged states belong at every position. Each passes with probability $\exp(-N\delta L_H(r))$, so keep a realization attaining at least the mean. Distinct confusable histories have coordinatewise equal or adjacent targets with at least one distinct adjacency. On the flagged positions they must agree. Thus some unflagged position still distinguishes their states.

Replace flagged states by **all** arrays of type b lying in one common product of cliques. Some product contains at least $\exp(N\delta[H(b)-L_{\bar H}(b)]-O(\log N))$ such arrays by counting and independent clique sampling. At least one array can always be arranged. Distinct choices on a single history yield distinct adjacent arrays. Across confusable histories the old unflagged distinction persists. This is a change of starting states for the next round, never a modification to an emitted triple. The new type is p. The induction starts because distinct extensions of one history with confusable outputs differ in at least one transition and its target.

After k rounds fix a most frequent state array at loss at most $|H|^N$. The retained histories give separated words of length Nk. First let k grow, then N grow. For real laws take rational approximations on the same table. Entropies are continuous, and for each inclusion law one can mix in a positive singleton component before passing to the limit and then let this component vanish. All terms multiplied by vanishing discrepancy are bounded by $O(\delta\log |H|)$ for fixed H.

## Why a small fraction of wrong states is insufficient

Use disjoint prefix levels $0,\ldots,m$ with no clones. Append any of seven letters at levels below m and allow no return. Choose a uniform source level below m, a uniform prefix there and an independent uniform next letter. The table is legal, $H(q)-H(p)=\log7$, and $\delta=1/m$. The surplus is uniform on the last level, the deficit a point. Uniform translates of a maximum code give
$$
 L_H(r)=\log(7^m/A_m),
$$
with the reverse inequality by Jensen and the size bound. The reset cost from this term alone is at least $\log(7/T)$ however large m is. The exact formula here gives $m^{-1}\log A_m-h(1/m)$, so this choice merely recycles the original independence problem. Total variation tending to zero cannot justify discarding the repair cost, even on a legal one-letter transition system. The same example with five letters has positive repair cost at exact pentagon equality.

A constructive route requires a family with the entire right side tending to $\log T$, for instance through explicit cheap independent-set covers and clique patterns. Failure of this particular repair is no upper bound on other ways of continuing paths.

## Recovering part of the cost from the transmitted words

The graph actually needed for the flagged positions is B on the positive triples. Join distinct triples if their sources and their emitted letters are respectively confusable. A confusable pair of histories at the end of a round has, in every position, equal or adjacent triples. Write C for the component of the triple in B. Allow the flag to depend on the entire triple U provided $\Pr(F=1,J=j)=e_j$. Write w for its conditional triple law given a flag. One may replace
$$
 I(J;F)+\delta L_H(r)\quad\text{by}\quad
 I(U;F\mid C)+\delta L_B(w).
$$
Indeed partition extended histories by the entire component string. Different classes are already separated. Within each class choose the mask by the same double count, with numerator a product of binomial coefficients over triples and denominator a product over components. All counts are fixed by the joint type. On the flagged sites retain triples in a common product of independent sets of B. Confusable histories must agree there as triples, which suffices. The replacement arrays may now depend on the class. Rational joint laws suffice by approximation within the rational linear constraints for fixed supports and signs of the discrepancies. The original flag is conditionally independent of C given J and preimages of independent state sets are independent in B, proving recovery of the earlier estimate.

On the append example the component reveals the level. This removes the binary entropy charge entirely. The surplus conflict graph remains the full last power, so the resulting expression is exactly $m^{-1}\log A_m$. For comparison, let the final append be restricted by a separated set and use the flow along its uniformly chosen paths. Mark the last transition, which the level again identifies. The corresponding triples form an independent set, so the entire cost vanishes. This is why a useful construction must analyze conflicts on the transitions that are actually used.

## Exact test on the two four-note phase laws

Return to [the pairwise-indistinguishable examples](POLAR_CONTACT.md#testing-three-four-five-and-eight-directions). Use four append levels and one terminal clique with 49 different names for the words. Distinct terminal transitions have distinct names, so this is legal. On a uniform path the conditional entropy earned is $\log49/4$ by the chain rule. Destination-only repair pays at least this entire amount because the surplus graph is complete.

For A the triple correction is free. For B its last transition graph has connection differences $\pm(1,0),\pm(1,-1)$ in the original x,y. In fact, if $W$ denotes this graph, for **all** k
$$
 \alpha(W^{\boxtimes k})=7^k\alpha(C_7^{\boxtimes k}).
$$
Fixing all y leaves a copy of the heptagon power, giving the upper bound by summation. For the reverse use a heptagon code on x and every y. Distinct x separate somewhere, while equal x and different y give a nonedge. Thus $\alpha(W)=21$ and the one-round corrected rate for B is $\log21/4$ by uniform translations and Jensen. The exact extracted roots in repeated blocks are $49^{1/4}$ and $(7\Theta(C_7))^{1/4}$ respectively. Even the optimal removal on B still contains the original unknown capacity. This closes both particular families as candidates for the target rate. [Finite verification](../checks/flow_price.py).
