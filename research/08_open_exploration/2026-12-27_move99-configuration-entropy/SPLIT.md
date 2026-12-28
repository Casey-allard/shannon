# Separate path loss and exterior cost

[SILENCE `5](SILENCE.md#5-a-positive-range-with-observed-exterior) pooled the quadratic estimates on both groups. This let mismatches anywhere offset the whole path loss. The posterior-pair divergence controls the path overlap by itself. We use different estimates on the exterior, retaining the projection normalization lost in B81.

## Result

Use $m>0$ observed path positions, $e$ observed unrestricted positions and $d$ unobserved unrestricted positions. Fix the pivots before sampling. Take $Q,G,K$ from [SILENCE](SILENCE.md), and let $n_E$ be the expected number of nonzero letters on the $e$ positions. There are absolute constants $c,c'>0$ such that

1. If $n_E\le0.51m$, then $G\ge c m$ for arbitrary changed laws.
2. If $n_E\le1.15m$ **or** $e\le1.32m$, then $G+K\ge c' m$.

Thus the squared-norm gap for all correlated tests holds through $e\le0.51m$, using the optimizing law in SILENCE. For the original [observed exterior problem](ACTIVITY_FLAGS.md) we have $K=0$ and the larger range applies. In both statements $d$ is unrestricted. The conditions on $n_E$ permit arbitrarily many observed sites that are usually zero. Unrestricted capacity remains open.

## 1. Accounting at path scale

Suppose $G=o(m)$ and $n_E=O(m)$. Independent Cartesian powers preserve the ratios and allow $m\to\infty$. Write $P$ for the path group with $n_P=m$. By [JOINT_TILT](JOINT_TILT.md), grouping marginal divergences separately with weights given by the nonzero probabilities yields, for $H=P,E$,
$$
 b_H=n_H/3+o(m),\qquad t_H=u b_H+o(m).
$$
Indeed the summed masses of all nonzero letter/report pairs agree with $n_H$ times the uniform path channel up to $o(m)$ by Pinsker and Cauchy–Schwarz. This uses $n_H$, even if $e/m$ diverges.

Write $B_H=(n_H-t_H)\log s-t_H\log u-(b_H-t_H)\log v$, $v=1-u$. Equation (3) of SILENCE gives
$$
 H_Q(X\mid Y)=d\log T+B_P+B_E+K-G,\qquad
 B_H=b_H[(3-u)\log s+h_2(u)]+o(m).
$$
Cover each observed site with a random incident edge given the full output as in SILENCE. Write $C_H$ for the expected sum of negative log covering probabilities. Conditional on the labels and outputs only an exterior code of size at most $T^d$ remains. Hence
$$
 B_P-C_P+K\le C_E-B_E+G. \tag{1}
$$
Reporting sites use the fair choice of the two edges at zero. Zeros cost exactly zero. At silence take reference weights $(p_1,q,1-2p_1-2q,q,p_1)$ along the path. The costs on reflected classes $1,2,3$ are $-\log p_1,-\log(p_1+q),-\log(1-2p_1-q)$ respectively.

On the exterior take $p_1=v/(3-u)$ and $q=u/(3-u)$. The covering probabilities at silence are $(v,1,1)/(3-u)$. Marginal balance gives
$$
 C_E-B_E=b_E[(3-u)\log((3-u)/s)+u\log(2u)]+o(m)
 \le 0.18870\,n_E/3+o(m). \tag{2}
$$

## 2. Path overlap with arbitrary changes of law

In SILENCE (4), keep only the path positions when summing the marginal divergences from the conditional Bernoulli product given the pair. Their sum is bounded by $G$ since all summands are nonnegative. No path position can be mismatched. Thus the path-only expected silent overlap equals $v^2t_P/(su^2)+o(m)$. The full-output residual estimate also restricts to the path since the total expected number of silent positions is $O(m)$. Both moments in SILENCE (5) apply on $P$ with $M_P=0$. Its quadratic cover gives
$$
 B_P-C_P\ge 0.09749\,m/3+o(m).
$$
Since $0.51\cdot0.18870<0.09749$, (1) and (2) contradict the proposed sequence in part 1.

## 3. Terminal prediction when $G+K=o(m)$

The original [terminal argument](TERMINAL.md) used unaltered noise. Here, in a group of size $N=\Theta(m)$, choose a uniform random subset $J$ of size $j$ and put $U=Y_{J^c}$ including all observed sites outside it. Choose $j$ so $G+K=o(j)$ and
$$
 \mathbb E_J\left[\sum_{i\in J}H(Y_i\mid U)-H(Y_J\mid U)\right]=o(j).
$$
The dyadic averaging in TERMINAL `2 applies with the other group always present. Take a growing number of dyadic sizes slowly enough that even the smallest dominates $G+K+1$. The differences of conditional entropies telescope as there. Successive sizes rounded down to at most half the preceding one preserve the geometric sum bound.

For $i\in J$ let $z,r$ be the probabilities of zero and of an endpoint conditional on $J,U$, and put $x=z+ur$, $p=1/T$. In averages over $J$, uniform $i\in J$ and $U$, the reporting probability differs from $x$ by $o(1)$ in mean absolute value. Indeed the total conditional KL on $J$ given $X,U$ against the original channel is at most $K$ by the chain rule. It controls the sum of one-bit divergences. Pinsker gives the assertion and the same conclusion for the joint mass of any letter and bit. Binary entropy continuity allows replacing the old marginal divergence by $D_{\rm bin}(x\Vert p)$ in mean.

Keep $X,U$ fixed in law and reset $Y_J$ to the product channel with endpoint probabilities $w=u+uv(x-p)$ using each site's predictor. This increases $K$ by at most the sum of the expected $rD_{\rm bin}(w\Vert u)$. The new slack is nonnegative. Dropping the new conditional total correlation and paying the old one gives
$$
 \mathbb E[D_{\rm bin}(z+rw\Vert p)-D_{\rm bin}(x\Vert p)
             -2rD_{\rm bin}(w\Vert u)]\le o(1).
$$
As in TERMINAL, convexity and the chi-squared bound give $\mathbb E[r(x-p)^2]=o(1)$. Thus the predictors concentrate on the union of $r=0$ and $x=p$.

Each site can use its own draw of $J$ conditioned to contain that site. Averaging over sites then recovers the preceding experiment. The sets are independent of the code and outputs. Condition on all draws in the edge bound.

## 4. Paying for silent and reporting sites

Where $r\to0$, cover silent sites by edges $23,45$ equally except on a vanishing probability of endpoints. An extra endpoint indicator and sign on exceptions cost $o(1)$ per site by entropy continuity. These inactive sites cost $(1-x)\log2$ in the limit. On the active region $x=p$ put $\xi=Tu r\in[0,1]$. The mean silent class masses given $J,U$ and silence obey the [line in SILENCE](SILENCE.md)
$$
 X_1=\frac v{su}\xi,\qquad X_2=\frac2s(1/u-1-\xi\cos(2\pi/7)),\qquad X_3=1-X_1-X_2.
$$
Indeed the line is affine in the posterior endpoint probability, so average from the complete output down to $U$ and the current bit, weighted by silence. The endpoint probability given silence is $vr/(1-p)$ in the limit here, giving the displayed parameter. Total errors are $o(m)$ by the residual bound and the preceding conditional KL estimate.

For precision split at $r\le\epsilon_m$ with $\epsilon_m\downarrow0$ slowly enough that $\mathbb E[r(x-p)^2]/\epsilon_m\to0$. On the complement replace $x$ by $p$ and clip $Tu r$ to $[0,1]$ at vanishing mean cost since $ur\le x$. The active covering costs are bounded. These are averaged statements.

**Path.** Here $z=0$. Active sites have $\xi=1$ in the limit, hence $X_3=1/2$ by substitution. Choose $p_1=1/4,q=0$ there. Silent cost is $(3/2)\log2$. Inactive sites are silent up to vanishing error. The active fraction tends to $Tu/3$ since the mean of $r$ tends to $1/3$. Consequently the expected count of active silences is $su m/3+o(m)$. Including reports,
$$
 B_P-C_P=\frac m3[(3-u)\log s+h_2(u)-(3+su/2)\log2]+o(m)
 \ge0.21709\,m/3+o(m). \tag{3}
$$
Together with (2) this rules out $n_E\le1.15m$ since $1.15\cdot0.18870<0.21709$.

**Exterior.** For the remaining case $1.15m<n_E\le e\le1.32m$, apply `3 on the exterior too. Inactive sites have nonpositive excess cost because $\log 2<\log s$. On active sites choose $p_1=0.191,q=0.200$. With $L(\xi)$ the mean silent cost on the displayed masses, the excess per site is
$$
 \frac{s[L(\xi)-\log s]+\xi[\log2-h_2(u)/u]}{T}
 <0.0545.
$$
The expression is affine so both endpoints suffice. Thus $C_E-B_E\le0.0545e+o(m)$. Since $1.32\cdot0.0545<0.21709/3$, (1) and (3) contradict the hypothesis. This proves part 2 by taking the infimum. The [rational checks](checks/split.py) enclose the numerical comparisons.

These ranges are sufficient. A long exterior can pay positive cost on each active site. The argument gives no uniform cap on how many there are. No step invokes an improvement on the pentagon, W32.3 or the Haemers graph.
