# Necessary structure at the discrete five-word benchmark

[ADAPTIVE](ADAPTIVE.md) reaches the benchmark for two distance profiles. Suppose along a subsequence in either row
$$
 \frac1n\log\frac{Z_\rho(C)}{L_*(M^{1/n})^n}\longrightarrow0 .
$$
Use **only the original four observations** of [HISTORY](HISTORY.md), with any of its allowed deterministic pin rules. Write $\Delta_i$ as in (7) of ADAPTIVE, now for all four steps. Then along that subsequence

1. $\Delta_i\to0$ for each $i$. The empirical ordered five-letter distribution under the original draws tends in probability to $\pi=W/\sum W$.
2. Even given the entire prefix of earlier words, each next word looks locally like the product reference in the precise sense below. This includes the initial uniform codeword given the empty prefix. The result survives extra labels with entropy $o(n)$ and disjoint blocks of any fixed bounded size.
3. All these conclusions apply afresh inside every subcode of relative size $e^{-o(n)}$. The sampling law is rebuilt inside the subcode.

[B98](SIGNS.md) discards frame identities. The proof here needs two different conditional laws of the **same frame**. They determine the new-letter distribution by an injective linear map. No statement of closeness in total variation on the whole word is implied.

## Inverting the observation on blocks

For prefix $A$ of whole words and next word $Y$, allow an extra discrete label $J$ with $H(J\mid A)=o(n)$. Given $A,J$, select any family $\mathcal B$ of disjoint coordinate sets of size at most a fixed $k$. The local conclusion is
$$
 \mathbb E\sum_{B\in\mathcal B}
 \left\|Q(Y_B\mid A,J)-\bigotimes_{s\in B}p_{A_s}(\cdot)\right\|_{\rm TV}^2=o(n). \tag{1}
$$
Here $p_{A_s}$ is the successive conditional marginal of $\pi$, uniform for the first word. Labels can be random. It suffices to couple them by their conditional law given $A,Y$.

First suppose $\Delta_1=o(1)$. The law of the first frame given the first word is the product of $V$, and its marginal has divergence $o(n)$ from $m^{\otimes n}$. For a later word drawn at step $i$ with $\Delta_i=o(1)$, write $A=HX$ as in HISTORY. Conditional on $A$, the frame has the product law $V_h(\cdot\mid x)$ over sites. Given $A,Y$, its expected divergence from the product of
$$
 b_h(z\mid x,y)=L_{xz}L_{yz}/p_h(x,y)
$$
is $o(n)$. Under the reference the mixture of these columns with probabilities $p_{hx}(y)$ is exactly $V_h(\cdot\mid x)$.

For both the initial and subsequent draws, conditioning additionally on $J$ increases either expected divergence by at most $H(J\mid A)$ by the chain rule. Divergence from a product dominates the sum of block divergences, even for this selection since it is fixed when conditioning. Pinsker thus controls the sum of squared block TV errors by $o(n)$. Average the second comparison over $Y$ given $A,J$ by convexity. The triangle inequality now compares the images of the two measures in (1) under a product of the indicated channels, with the same order of summed squared error.

For the initial map the first seven columns of the row channel $V$ are nonsingular. For the later maps, fix $h,x$ and restrict $L$ to rows $y$ with $p_h(x,y)>0$ and columns $z$ with $L_{xz}>0$. It has full row rank. Positive row and column scalings give the same rank for the map from distributions on $y$ to distributions on $z$. [The verifier](../checks/adaptive.py) proves these assertions by interval elimination on square minors. There are finitely many maps, so tensor products of up to $k$ maps have uniformly bounded left inverses on their images. This proves (1) for each step whose divergence has vanished.

In particular the empirical prefix law propagates one letter at a time. Take singleton blocks and let $J$ record the joint empirical table of $A,Y$, costing $O(\log n)$ entropy. Conditional on $A,J$ each table entry equals its conditional expectation. By (1) and Cauchy–Schwarz the normalized table differs in mean by $o(1)$ from the empirical prefix law extended by the reference transition. Induct starting at the empty prefix. No independence of the actual sites was assumed.


## Why all four divergences vanish

Equation (7) in ADAPTIVE forces $\Delta_1,\Delta_2=o(1)$. Inversion gives the empirical three-letter marginal of $\pi$. Use the original, unlabelled step 3, regardless of that type. For each job `E0,D0,F0,G0` use its **pure** step 3 goal score before blending with the savings score. The verifier averages these over the reference three-letter law. In both profiles each mean exceeds .012. The simultaneous estimates (3) and (5) of ADAPTIVE now give pair 34 and all three goals $D,F,G$ in (6) with slack above .01 with probability tending to one. Indeed the right sides use $H,Y$ with the three-word law and $s_H(Y)\ge-o(1)$. The original likelihood also gives $s_3\ge-o(1)$.

For this argument only, allow step 4 to be adaptive. Keep a little of the step 3 savings by subtracting $\eta\max(0,s_3)$ from both endpoints of the half-budget $S$ in ADAPTIVE. Use the binned value in the actual decision. The starting budget remains nonnegative up to vanishing error. With probability tending to one $s_3\le5$ by the counting bound in ADAPTIVE, so $\eta=.001$ leaves both blended goals strictly positive. Apply the same mixing rule. All ten pairs pass and
$$
 s_3+s_4\ge2\eta\max(0,s_3)-o(1)
$$
with high probability. Jensen and uniform integrability as in (7) force $\mathbb E\max(0,s_3)=o(1)$ by saturation. Since the first three steps were original, $\mathbb E s_3=\Delta_1+\Delta_2+\Delta_3-o(1)$. Hence $\Delta_3=o(1)$.

Inversion now gives the empirical four-letter marginal. Return to the entirely original law, including step 4. Its distance score with $r=0$ has reference mean above .05 in both profiles by interval replay. Hence (3) of ADAPTIVE gives the last distance with high probability. Jensen for this law bounds the log gain per site below by
$$
 4\Delta_1+3\Delta_2+2\Delta_3+\Delta_4-o(1).
$$
This forces $\Delta_4=o(1)$ and inversion completes the five-letter assertion. The displayed inequality uses the preceding consequences of saturation. We have not shown it for arbitrary codes.

Finally for $C'\subseteq C$ of size $M'=M e^{-o(n)}$, the normalized count ratio for $C'$ is at most $(M/M')^5$ times that for $C$ by nonnegativity of the raw sum. ADAPTIVE supplies the matching lower exponent for $C'$. This proves the hereditary assertion.

The hypothesis concerns saturation of a weighted count. Attaining the Lovász rate would not by itself imply this hypothesis. [Typical translated trees](SPLITS.md) illustrate how delayed separation can affect the count at 1%.


## Where the missing entropy sits

For each next word including the first, the discrepancy per site between the sum of single-site entropies and the full conditional entropy has an exact limit,
$$
 \frac1n\left(\sum_s H(Y_s\mid A,J)-H(Y\mid A,J)\right)\ \longrightarrow\ \log(7/R).
$$
Indeed (1) and finite-alphabet continuity make the sum equal to the expected negative log product reference up to $o(n)$. The reference log on supported letters is bounded per site. Subtracting $H(Y\mid A)$ gives $n(a_n-\mathbb E s_A(Y))$, with $\mathbb E s_A(Y)=o(1)$ from the divergence recursion. Conditioning the full entropy on $J$ changes it by at most $H(J\mid A)$. Thus a linear amount of dependence remains at every draw even when every bounded block test above passes.
