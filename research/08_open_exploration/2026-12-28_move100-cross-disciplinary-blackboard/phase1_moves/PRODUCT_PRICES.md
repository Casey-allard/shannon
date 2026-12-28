# The exact root of the joint cut test on the 31-letter example

B101 left open whether mixing cuts on the **same** law would repair the local obstruction. It does in [one square](JOINT.md). The premise we change is that a cheap one-letter puncture stays cheap on many copies. Here we keep the actual shorter-length budgets and allow every correlated test set.

Write $U$ for those 31 words, $A_m=\alpha(C_7^{\boxtimes m})$, $A_0=1$, $R=\Theta(C_7)$. On $U^t$ maximize nonnegative mass subject to mass at most one on every confusable box and the following inequalities. For any nonempty proper retained coordinate set $S$, any set $I$ on which every separated pair is still separated after projection to $S$ has mass at most $A_{|S|}$. This is the [exact cut convention](UNIFORM.md#keeping-the-record-condition-in-the-dual). Denote the maximum by $F_t$. Then

$$
 F_1\le109/11,\qquad F_t>10^t\quad(t\ge4),\qquad
 \lim F_t^{1/t}=7+R,\qquad \alpha(U^{\boxtimes t})\le 10.18^t .
$$

Here $U$ in the last expression denotes its induced confusability graph. In particular the prices permit exponentially more mass than any actual code. This example has exponential maximum confusable degree in powers. It does not settle the strict-record problem on the sparse candidates of UNIFORM.

## Two sides of the calculation

Seven boxes with lower corners `46 55 04 61 21 16 35` leave just `03 12 23 34 43 53 63 64`. In the remainder any separation persists on the first letter. Expand this cover across the blocks. Each cell using the remainder $m$ times needs only the $m$ corresponding first letters. Adding budgets gives $F_t\le\sum_m\binom tm7^{t-m}A_m\le(7+R)^t$.

For the reverse inequality define the box norm of a nonnegative row to be its maximum mass on a confusable box. Suppose a row on a block admits, for each retained subset $J$ of the block, a decomposition into nonnegative pieces. Each piece must project inside one confusable box on $J$, and the sum of their full box norms must be at most $r^{|J|}$. Then its tensor power gives every allowed $I$ mass at most $r^{|S|}$ for **any** retained pattern $S$. Expand the appropriate decomposition on each block. Within one product piece every two words in $I$ are confusable on $S$, hence everywhere. Such a set fits in a full box since each coordinate uses at most an adjacent pair. Its mass is at most the product of the local norms. Sum the products. This uses no product assumption on $I$.

The [integer witness](../checks/council.py) gives two rows.

* At $r=16/5$ use `w` divided by 20, with total $10.2$. Its box norm is one. To retain one site $j$, allocate `splits[j]` divided by 20 to the edge starting at the retained letter, the rest to the edge ending there. The seven norms sum to at most $64/20$.
* At $r=7/2$ use `v` divided by two, with total $10.5$ and norm one. Split equally on the two incident edges.

Mix linearly for any intermediate $r$. For no retained sites use the row itself. For both sites use individual atoms, of total $7+r\le r^2$. In particular $r=R$ is allowed. Scaling the product once by $\min_{0\le m\le 2t} A_m/R^m=e^{-o(t)}$ meets **every** exact budget. The loss follows by splitting off finitely many small lengths in the capacity limit. At $r=16/5$ the factor $15/16$ already suffices for all lengths by the [33-word cube](../../../../ShannonC7/AlphaC7Cube.lean), the ten-word square, and the three-letter code in length one. Thus $F_t\ge(15/16)10.2^t$.

## Separation still has an exponential cost

The same verifier constructs a symmetric matrix $B$ with diagonal 2036, zero on separated pairs and the listed integer entries on the 79 confusable pairs. Fraction-free elimination checks every leading minor of $B-200\mathbf1\mathbf1^\top$ is positive. Tensor the PSD inequality and test the indicator of any separated set to obtain the bound $(2036/200)^t$. SCS suggested the entries. Only the integer certificate matters.

This is a counterexample to amplifying this particular finite gain. It gives no bound on unrestricted $C_7$ by itself. The occurrence of $R$ on the right is substantive. Computing the relaxed root here would itself determine $R$. A fixed finite gap or a better solver for a single power cannot substitute for that calculation.

## G47 audit and generalization

[Gemini G47](../G47.md) supplied two useful checks on the argument. For any nonempty alphabet on $d$ sites let $P_t$ denote the same LP with budgets $R^m$ on all retained sizes including $dt$. Then for $dt\ge2$
$$
 \left(\min_{m\le dt} A_m/R^m\right)P_t\le F_t\le\frac7{2R}P_t .
$$
The lower scaling is as before. For the upper, the seven adjacent pairs on the last coordinate give seven sets puncturable there, covering each candidate twice. Thus total mass is at most $7A_{dt-1}/2$ and scaling by $2R/7$ meets even the full-length price. The dual covers for $P_t$ multiply because separations persist on the union of the selected sites. Hence $P_t$ is submultiplicative and both roots converge to $\inf_t P_t^{1/t}$. This formula still takes $R$ as input.

If each coordinate omits a letter then every retained projection is covered by $3^m$ cliques, since a path on six vertices is covered by three edges. Their pullbacks inside an allowed set are cliques, so the puncture constraints add nothing. For instance the [checked embedding](../checks/council.py) `01 10 20 31 32 23 12` induces a heptagon. Its root is $7/2$ by taking half weight at each letter and the matching fractional edge cover, then tensoring. For the same abstract graph on the ordinary single coordinate the root is $R$ by $A_t\le F_t\le7A_{t-1}/2$. This confirms the dependence on the actual embedding. We use no claim about the general Lasserre hierarchy from the review.
