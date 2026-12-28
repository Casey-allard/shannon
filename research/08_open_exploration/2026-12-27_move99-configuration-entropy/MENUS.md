# Word-dependent choices of distinguished letters

The [fixed-pivot list bound](LISTS.md) is stronger than a mean statement. To test a way around it, let an encoder see the **whole word** and choose all the pivots. The receiver must recover the choice as well as the pivot occurrences. The conclusion survives. However, a universal construction of such a receiver from rate alone already faces a product obstruction.

## A message can specify its own pivots

Fix $k$ positions, with arbitrary exterior. Each word chooses a message $F$. Each message prescribes one pivot per selected position, together with a pattern of which positions must be equal to their pivot and which must avoid it. The word must comply. Generate the noisy reports $Y$ with these chosen pivots. By conditioning on $F$ in [TERMINAL](TERMINAL.md) we obtain
$$
 H(F\mid Y)\ \ge\ \gamma\,\mathbb E b(F)+D(P_Y\Vert\mu_k)-\Delta ,
$$
where $b(F)$ counts positions avoiding their pivot. Each fiber has its own rotation and fixed positions. The same reference product $\mu_k$ works for all fibers. Since $F$ is a function of the word, the entropy chain rule gives the inequality without an extra term.

If $\Delta\le\eta k$ with $\eta=\gamma^4$, either $\mathbb E b(F)\ge k/4$ or
$$
 H(F\mid Y)\ge k(\log T-\log2-\tfrac14\log6)-\Delta .
$$
Indeed $H(X\mid F)\le\mathbb E b(F)\log6+(n-k)\log T$ by counting prefix choices and bounding each exact-prefix exterior. The bracket exceeds $0.05$. Thus the proof of [LISTS](LISTS.md) on the selected subcode gives the same bound $2e^{\Delta-\eta k}$ on recovery of $F$ with lists of size at most $e^{\eta k}$. Randomizing the encoder with independent coins cannot improve this upper bound, by conditioning on the coins.

## Product obstruction (B78)

Suppose a code is contained in $B^q$ with $N=|B|$. For one copy with chosen sites $S$ and binary report $y$, let
$$
 U_S(y)=\max_f\sum_{x\in B}\mathbf1\{x\text{ complies with }f\} P_f(y\mid x)
$$
where $f$ specifies the pivots and the exact equality pattern on $S$. Put $R(S)=N^{-1}\sum_y U_S(y)$, with $R(\varnothing)=1$. A code $C\subseteq B^q$ under a uniform draw, an arbitrary encoder and a decoder listing at most $L$ messages per output satisfy
$$
 \Pr(\text{success})\le L\,\frac{N^q}{|C|}\prod_{i=1}^q R(S_i).
$$
Indeed for each output and listed message drop the restriction to its assigned words and sum over all complying words of $B^q$. This factors, and summing over outputs proves the bound. No product hypothesis on the actual word distribution inside $C$ or on the assignment is used.

The [integer check](checks/menus.py) proves $R(S)<871/1000$ on **every nonempty block** of the 108-word and 367-word witnesses in the proof bundle. At each site and pivot, the only three nonzero cases are an avoiding nonreport (weight $1-u$ on neighbors and one on separated letters), an avoiding report (weight $u$ on neighbors), and a forced report (weight one on the pivot). Rounding both uncertain factors upward independently preserves the upper bound. Ignored sites have unit weights. The check maximizes separately for each report.

For $k$ selected positions of the 367-word product, at least $k/5$ copies are touched. Even on a subcode of relative size $e^{-o(k)}$ and with $L=e^{o(k)}$, success is exponentially small. This prevents a proof that first builds a cheap pivot decoder on all such products. It gives no impossibility for a construction requiring strictly higher rates or an exact optimizer. The check is a control on a proposed implication, not a new lower bound.
