# Charge the shared observation separately

[DETECT](DETECT.md) exposes a weakness of the direct output comparison. The common observation itself can be extremely nonuniform. In the exact count that concentration carries a **positive fourth power**. We can keep it and ask for overlap only in the conditional experiment. This proof uses the original nine templates on single letters and permits different restrictions of the code for different observations.

## Test and conclusion

Let $B$ be the sequence of coarse frames (template, orientation and center) in [ROLES](ROLES.md). Write $P$ for their law on a uniform codeword, $P_0$ for their iid uniform-input reference, and $L=P/P_0$. At a fixed $B=b$ with $P(b)>0$, compare the two conditional distributions of
$$
 Y=(\sigma,S,X_S)
$$
for one role, with $\sigma$ the sequence of role permutations and $S$ the independent reveal set of any fixed positive density. Denote their overlap by $a(b)$. It is the same for every role up to relabeling permutations. In particular the new comparison gives the detector the **same** coarse frame under both hypotheses.

Take sets $D_n$ of frames satisfying the following uniformly.

* The reference conditional mean fraction of twos on a pair exceeds $0.01$ by a fixed margin. This depends only on template frequencies. It holds with exponentially small exceptions under $P$, since the templates are chosen iid independently of the word and the mean is above $0.056$.
* $a(b)\ge e^{-o(n)}$.

Then for $M=|C|$,
$$
 \frac{Z_{\rm far}(C)}{L_*(M^{1/n})^n}
 \ \ge\ e^{-o(n)}\sum_{b\in D_n}P(b)L(b)^4 .
$$
In particular, if $\mathbb E_{b\sim P}a(b)=e^{-o(n)}$ the far root reaches at least the discrete benchmark. Indeed drop atypical templates and $L<e^{-o(n)}$ choosing the latter cutoff smaller than a quarter of the expectation. The remaining frames with overlap at least a quarter of that expectation have subexponential mass. More generally $P(D_n)\ge e^{-\gamma n-o(n)}$ and $L\ge e^{\beta n-o(n)}$ there give log gain at least $4\beta-\gamma$ per site.

## Proof inside a fixed frame

Under the reference with $B=b$, the input of a single role has product distribution $\lambda_b$ on the oriented windows, using the template's average vector at each site. The true conditional input is $\lambda_b$ restricted to $C$, then normalized. Its normalizing mass is
$$
 \lambda_b(C)=(M/7^n)L(b).
$$
Conditional on the input, $Y$ is a product channel. At a site with offset $d$ and template vectors $v_j$, the permutation probabilities are proportional to $v_{\sigma(r)}(d)$ for role $r$. All positive transition probabilities are uniformly bounded below because the template list is finite. In particular all five roles have the same conditional input law.

Apply the [Hamming neighborhood argument](ROLES.md#removing-the-moment-hypothesis) with this input prior. It uses only the input mass of the retained set. Explicitly, take the good output set of conditional likelihood at most $2/a(b)$, retaining inputs whose probability of that set is at least $a(b)/4$. This leaves a common subset $C_b\subset C$ of relative conditional mass at least $a(b)/4$. Relabeling the permutations across roles makes the retained set identical. Every fixed positive log likelihood per site now has an exponentially small upper tail under the retained role law. The estimates are uniform in $D_n$ by the common overlap bound and finite alphabets.

Let $g_r(\sigma)$ be the retained permutation likelihood ratio to uniform. It has the same upper-tail property by projection. Its log changes by at most $\log998$ on replacing one permutation. As in the [transfer proof](ROLES.md#one-frame-for-all-roles), under uniform permutations $|\log g_r|/n$ tends to zero with exponentially small tails at fixed tolerance. Given those permutations draw independent posterior words restricted to $C_b$ and use one shared $S$. The revealed-tuple density relative to the conditional reference is the product of the five retained $Y$ likelihoods divided by $\prod_r g_r$. Each upper tail transfers by splitting at a sufficiently small positive log threshold for $1/g_r$. The conditional reference has independent sites, so the assumed mean gap gives exponentially small probability of too few marked twos. The independent reveal then transfers this conclusion to the full pairs.

Consequently the reference probability given $b$ of all five words lying in $C_b$ and qualifying is at least
$$
 e^{-o(n)}\lambda_b(C_b)^5
 \ge e^{-o(n)}(M/7^n)^5 L(b)^5.
$$
Indeed conditional membership probabilities given $\sigma$ are $\lambda_b(C_b)g_r(\sigma)$, and we restrict to typical ratios and qualifying tuples. Integrate over $P_0$ and convert to the weighted count as in ROLES. Different $C_b$ do not overcount, since we restricted an event in the joint reference including $B$.

## What is left

A failure now requires **exponentially small mean conditional overlap** for every fixed positive reveal probability. [HIDDEN](HIDDEN.md) extends this conclusion to zero reveals. A detector must distinguish the two residual experiments after the coarse observation has been supplied. Small unconditional overlap alone cannot justify this step. The argument still leaves open whether the required conditional discrimination can coexist with low pinned divergence on actual extremal heptagon codes.
