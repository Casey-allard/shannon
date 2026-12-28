# A stronger ambiguity requirement for every heptagon code

This deals directly with arbitrary codes. No predictor, selected configuration, or extra structural hypothesis on the code is required. It sharpens the coefficient in [RANDOM_PIVOT](RANDOM_PIVOT.md) by optimizing over adjacent letters before bounding the one-letter entropy.

Let $C$ be any nonempty code in length $n$, $X$ uniform on it, $T=\vartheta(C_7)$ and $\Delta=n\log T-\log|C|$. In any prescribed block of $k$ positions use independent uniform pivots $R$, the original reports $Y$ and the exact match indicators $A_i=\mathbf1_{\{X_i=R_i\}}$. Let $V$ be the original reports for any fixed pivots elsewhere. Then, in nats,
$$
 \boxed{H(A\mid R,Y,V)\ \ge\ 0.012 k-\Delta/7.} \tag{1}
$$
When $\Delta\le0.018k$, any list of at most $\exp(0.005k)$ guesses based on $(R,Y,V)$ succeeds with probability at most $\exp(-10^{-7}k)$. In particular this applies to the entire word at the project's verified lower rate and above. The previous bounds were $0.0035 k-\Delta/20$ and a list guarantee requiring $\Delta\le0.001 k$. Use the stronger of the entropy bounds at each deficit.

## Transferring mass on one edge

Let $q$ be any distribution on the seven letters, $L$ a draw, $r$ the uniform pivot, $y$ its report, $a$ the exact hit. Put $u=1/(2\cos(\pi/7))$, $p=1/T$ and $h$ for binary entropy. Consider
$$
 \Phi(q)=H(L\mid r,y)-7H(a\mid r,y).
$$
The first term is $H(q)+2h(u)/7-\tfrac17\sum_i h(q_i+u(q_{i-1}+q_{i+1}))$. The subtracted quantity $7H(a\mid r,y)$ is $\sum_i\ell(q_i,u(q_{i-1}+q_{i+1}))$ with $\ell(x,y)=(x+y)h(x/(x+y))$ and $\ell(0,0)=0$.

Move mass between any two positive adjacent entries, writing them as $x$ and $b-x$ with $b$ fixed. The only harmful curvature is $-1/x-1/(b-x)$ from $H(q)$. The negative report entropies and every negative $\ell$ are convex along this line. In particular the summand at the first endpoint has second derivative
$$
 \frac{d^2}{dx^2}[-\ell(x,uz)]
 =\frac1x+\frac u z-\frac{(1-u)^2}{x+uz}\ \ge\ \frac1x,
 \qquad z=b-x+q_{\rm other\ neighbor}.
$$
Indeed $u x+(2u-1)z\ge0$. The other endpoint supplies at least $1/(b-x)$. Thus $\Phi$ is convex on the closed segment by continuity, and one endpoint of the segment never decreases it. Repeating removes all adjacent positive pairs. This argument avoids the entropy of a discard indicator in the previous proof.

An independent support lies in a rotated triple $024$. The posterior cross-entropy bound on this triple in RANDOM_PIVOT gives $H(L\mid r,y)<0.699$ for every prior on it, with the [rational verification](checks/terminal.py) using reference weights $(9,10,9)/28$. Thus
$$
 H(L\mid r,y)\le 0.699+7H(a\mid r,y)
$$
for every prior. The coefficient seven is sufficient. Optimality is not asserted.

## Passing to words and lists

Use the chain rule conditioning in RANDOM_PIVOT. Even if the marginal on $(X,V)$ is changed to $Q$, generate the block pivots and reports anew by their original conditional channel. For block letters $B$, conditioning successively on $V$, the previous letters and all other block pivots and reports preserves the single-letter experiment. The previous letters and pivots determine previous hits. Hence
$$
 0.699 k+7H(A\mid R,Y,V)\ge H(B\mid R,Y,V)
 \ge H_Q(X)-(n-k)\log T-2D_e-k[h(p)-2h(u)/7],
$$
where $D_e$ is the mean conditional channel divergence outside the block. The second inequality is RANDOM_PIVOT (2) followed by the report entropy bound. Since $\log T-h(p)+2h(u)/7>0.783$, taking the original law proves (1).

If the stated list succeeds more often, condition the original law on success at divergence cost below $10^{-7}k$. Take $Q$ to be its marginal on $(X,V)$. The entropy deficit $\log|C|-H_Q(X)$, the cost $D_e$ and the remaining block channel divergence are nonnegative and sum to that cost. Reset the block as above. The new conditional hit entropy exceeds $(0.084-0.018-2\cdot10^{-7})k/7$. Couple the conditioned and reset block channels sequentially by maximal coupling given $(X,V)$ as in [LISTS](LISTS.md). The mean mismatch fraction of pivot-report pairs is at most $\sqrt{10^{-7}/2}<0.000224$ by the chain rule and Pinsker. Encode the error positions, old pairs there, the old list index, and corrected hits at those positions. The cost per site is at most
$$
 h(0.000224)+0.000224\log 28+0.005
 < (0.084-0.018-2\cdot10^{-7})/7,
$$
a contradiction. [Margin checks](checks/flips.py) also verify the deficit threshold at rate $3.2588407547461085$.

## Distance from a capacity bound

The exact-match uncertainty can be as large as the elementary ceiling $kp\,h(1/(1+2u))$ in the unrestricted input model, about $0.2085k$ nats. At theta rate (1) forces at least $0.012k-o(k)$ when $\Delta=o(k)$. These inequalities are compatible. Even for the whole word the requirement is averaged over pivots. It neither supplies the missing upper estimate on the ambiguity of actual codes nor bounds the capacity below theta. Pentagons require their own independent-support estimate and constants.
