# The entropy of the changed positions

[REPORT_GAIN](REPORT_GAIN.md) compares entropies of all selected addresses before and after increasing the probability of a report. [B87](TAGGED_GROUPS.md) can pass that test for the exceptional endpoint. We instead encode the subset of bits that **actually changed**. Its forward description may use every original output, including the reports that will be changed. The reverse description has independent uncertainty even if given the entire input. This avoids a difference of two uncontrolled mutual informations in [SINGLETON_REDRAW](SINGLETON_REDRAW.md).

## Finite inequality

Use an arbitrary prior on a physical code with original reports $Y$ and slack $g$ as in [SILENCE](SILENCE.md). Set $v=1-u$, $s=T-1$. Fix a target set $K$ of observed positions. Given the input $X$ and all nontarget reports, select any subset of the targets at which the input is an endpoint. Write $A_i$ for membership and $F=\mathbb E\sum_i A_i$. Selection is deterministic given these data. Target outcomes must not enter this selection. Define
$$
 r_i(Y)=P(A_i=1\mid Y),\qquad
 \mathbb E_* f=\frac{\mathbb E\sum_{i\in K} A_i \mathbf1_{\{Y_i=0\}} f(i,Y)}{vF}.
$$
Take $F>0$. For every $0<t<1$,
$$
 \boxed{g\ \ge\ tvF\left(\mathbb E_* \log\frac{su\,r_i(Y)}{v}
                  -\frac{2t}{u}\right).} \tag{1}
$$
An external random choice of $K$ and its rule is allowed by averaging, with that choice included in the posterior and weighted average. It is fixed before observing the word and reports.

At each selected silence flip independently to a report with probability $t$. Call the set of flips $D$ and the new string $Y^+$. Put $x=tv$ and $q=u+x$. Conditional on $X$ and nontarget reports the changed channel remains product, with probability $q$ at the selected positions. Its mean divergence to the old channel is $F D_{\rm bin}(q\Vert u)$. Both directions of the transformation are determined by $D$. The change in output divergence against the original reference is exactly
$$
 xF\log s + H(D\mid Y^+)-H(D\mid Y).
$$
Given $X,Y^+$ we know the selected positions and the flip indicators at selected reports are independent with probability $x/q$. Thus $H(D\mid Y^+)\ge F q h_2(x/q)$. Conditional subadditivity gives
$$
 H(D\mid Y)\le\mathbb E\sum_{i:Y_i=0,\ i\in K} h_2(t r_i(Y))
 \le xF\big[1-\log t-\mathbb E_*\log r_i(Y)\big].
$$
Since $q h_2(x/q)\ge x(1+\log(u/x))$ and $D_{\rm bin}(q\Vert u)\le x^2/(uv)$, subtracting twice the channel cost proves (1) by nonnegativity of the new slack. The estimate is exact in its first-order coefficient as far as these scalar entropy bounds are concerned. Dropping conditioning from the reverse entropy can still lose information.

## An observable test

If $B_i(Y)\in\{0,1\}$ specifies candidate silent targets containing every actual selected silence, write $N=\mathbb E\sum_i B_i$. Jensen on $1/r_i$ under the selected law gives
$$
 \mathbb E_*\log\frac{su\,r_i(Y)}v\ge\log\frac{su F}{N}. \tag{2}
$$
More generally use a nonnegative test $w_i(Y)$ on silent targets and $N_w=\mathbb E\sum_{i:Y_i=0} w_i(Y)$, setting weights off $K$ to zero. Then the lower bound is $\log(suF/N_w)+\mathbb E_*\log w_i(Y)$. Apply Jensen to $w_i/r_i$ instead. No posterior evaluation is required.

The physical constraint is on a **geometric mean**. It does not imply a pointwise cap on endpoint probability at every silence. With $g=o(F)$ it bounds the selected geometric mean by $v/(su)+o(1)$, taking the large-code limit before $t\downarrow0$. [Pair orientation](PAIR_ORIENTATION.md) gives a use where this constant is decisive.
