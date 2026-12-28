# A strict limit on the first Jensen estimate

[PINNING](PINNING.md) retains the full overlap. Could a better noise or a mixture close the remaining gap to the discrete value $L_*$? **B94.** Already on separated codes the first Jensen estimate has a uniform loss of more than $0.00162$ nats per site for the class below. This estimate averages a log weight over independent posterior words. It can miss exponentially rare events that dominate the actual sum, as in [SPLITS](SPLITS.md).

## Separated codes with nearly scalar posteriors

Assume rate $R$ is attainable and take the independent translated trees in [CLOSURE](CLOSURE.md). Write $R_d=B^{1/d}$ for the underlying block rate. Fix a finite memoryless channel with output $Z$ and uniform-input mutual information below $\log R$. Let $P^0$ denote the law under iid uniform letters. For typical trees $C$ and a uniform message, the following hold in probability:
$$
 D(P_Z^C\Vert P_Z^0)=o(n),\qquad
 \sum_i\mathbb E D(P^C_{X_i\mid Z,U}\Vert P^0_{X_i\mid Z_i})=o(n)
$$
for every extra disclosure with $H(U\mid Z)=o(n)$. Here $X$ is the transmitted word, $Z$ the entire output. The estimate is uniform in such disclosures via the explicit inequality below.

Augment the output with a fresh random set $S$ including each site independently with probability $\epsilon$, and the true $X_S$. Choose $\epsilon>0$ small enough to retain strict slack. Call the augmented output $Y$ and let $\iota$ be its single-site log likelihood ratio given a letter against the uniform-input output. For some fixed $0<h<1$,
$$
 \eta=\mathbb E^0 e^{h(\iota-\log R_d)}<1
$$
uniformly away from one eventually, by the derivative at zero. Put $L_C=P_Y^C/P_Y^0$. Condition on the true message, all its path translations and its output. In $L_C(Y)$ group rival messages by the $j$ full blocks shared before the split. Their fraction is at most $B^{-j}$. The shared likelihood ratio is the exponential of the first $jd$ information densities. The split block costs at most $7^d$ since the reference averages over all inputs. Beyond it the conditional mean ratio is one by fresh translations. This bound includes the true message at $j=m$, which needs no split cost.

Apply conditional concavity of the $h$ power, then subadditivity of that power over the groups. Averaging over the true path restores iid uniform inputs, so
$$
 \mathbb E_C\mathbb E_{P^C_Y} L_C(Y)^h
 \le 7^{dh}\sum_{j=0}^m\eta^{jd}\le 7^{dh}/(1-\eta^d).
$$
Jensen and Markov give $D(P_Y^C\Vert P_Y^0)=o(n)$ in probability since $d=o(n)$. Project to $Z$ for the first assertion. For the second, draw $S$ independently of $(X,Z,U)$. The chain rule and conditional mutual information give
$$
 \epsilon\sum_i\mathbb E D(P^C_{X_i\mid Z,U}\Vert P^0_{X_i\mid Z_i})
 \le\mathbb E D(P^C_{X_S\mid Z,U,S}\Vert\prod_{i\in S}P^0_{X_i\mid Z_i})
 \le D(P_Y^C\Vert P_Y^0)+H(U\mid Z).
$$
The first inequality discards dependence among the revealed letters. No assumption of uniform marginals on a fixed code is needed. The result holds simultaneously for any fixed finite list by a union bound.

## What the Jensen step measures

Allow any fixed finite public mixture of the full-support ternary noises in [PINNING](PINNING.md), with type sampled independently at each site and included in $Z$ with the frame. Require mean noise entropy above $\log(7/R)$ for the preceding channel lemma. Write $D$ for the weighted average of the overlap tensors. Let
$$
 \mu(a)=D(a)/7,\qquad \pi(a)=W(a)/\sum_{a'} W(a').
$$
The first law is a mixture of fifth powers of probability vectors, by drawing a reference frame then five iid letters. The reference frame probability at each site is the type weight divided by 14. Summing the five likelihoods as in PINNING gives the weight
$$
 (M/7^n)^4
 \left[\frac{P_Z^C(Z)}{P_Z^0(Z)} P(U\mid Z)\right]^4
 \prod_i (W/D)(a_i)
$$
for deterministic pins. The first Jensen estimate takes the expectation of the log of this weight and exponentiates. The log of the bracket contributes $o(n)$ on the codes above. A high-probability restriction such as a successful separation test does not change the limiting exponent for $o(n)$ pinned symbols. Indeed all realized logs are $O(n)$ for a fixed finite channel and pinning rule.

The average variation distance from the scalar posterior goes to zero by Pinsker and the channel lemma. The same holds for five iid redraws by telescoping, and for the one-site output marginals by the output divergence bound and subadditivity. The log ratio on the common support is bounded. Thus on these actual codes the Jensen root tends to
$$
 (R/7)^4 \exp\mathbb E_\mu\log(W/D)
 = L_*(R)e^{-D(\mu\Vert\pi)}.
$$
The claim concerns fixed channels with slack, independent redraws, and typical restrictions. It gives no upper bound on the filtered sum.

## Why iid redraws lose

Anchor a first letter at zero and index rows and columns by the pairs $(-2,0),(-1,-1)$. Every mixture of iid fifth powers gives a positive semidefinite matrix on this slice, by summing nonnegative multiples of outer products. For $W$ the matrix is
$$
 \begin{pmatrix}b^4 t^6&b^2 c_1^6 t^2\\ b^2 c_1^6 t^2&b^6 c_1^4\end{pmatrix}.
$$
Its determinant is negative since $b^3t<c_1^4$. The desired interaction therefore cannot arise from any such mixture.

For a quantitative bound define $g=(v+1)/10^6$ on the support of $W$ by the numbers of pairs at distances one and two.

| Counts | (0,0) | (4,0) | (6,0) | (0,4) | (0,6) | (4,3) | (4,4) | (6,2) | (6,1) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $v$ | 56779 | -1259 | 6978 | -224952 | 528449 | -38162 | 272649 | -13265 | -67037 |

Every iid component supported here lives in a consecutive triple. The [rational certificate](../checks/five.py) substitutes barycentric coordinates in the degree-five polynomial $\mathbb E_{p^{\otimes5}}g$ on that simplex. Subdivide triangles by edge midpoints until all coefficients are nonnegative. This takes 1,630 terminal triangles. The same check bounds $\mathbb E_\pi e^g<e^{-0.00162}$ by Taylor enclosures. Therefore
$$
 D(\mu\Vert\pi)\ge\mathbb E_\mu g-\log\mathbb E_\pi e^g>0.00162.
$$
In particular this Jensen root stays below $0.008928$ at $T$.

The obstruction also applies to direct entrywise minorants of $W^{\otimes n}$ by nonnegative mixtures of iid fifth powers of arbitrary whole-word distributions. Normalize such a nonzero minorant to $\nu$. Each site marginal is an iid mixture on the required support. Then $D(\nu\Vert\pi^{\otimes n})\ge\sum_iD(\nu_i\Vert\pi)>0.00162n$, while pointwise domination bounds this divergence above by the log ratio of total masses. Hence the minorant loses exponentially even with dependence across sites within each word.
