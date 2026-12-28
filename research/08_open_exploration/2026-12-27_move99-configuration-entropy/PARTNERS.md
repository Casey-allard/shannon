# Partner counts at the verified rate and at the hypothetical theta rate

Use the notation of [BALANCE](BALANCE.md) and count **distinct original words**. We use a larger tilt than the one arising from fair binary masks. These conclusions do not require an equilibrium assumption on the code.

For any code $U$ and prescribed $k$-set $J$, let $\Delta=\log(T^n/|U|)$. As $k\to\infty$, all but an exponentially small fraction in $k$ of the words have at least the following numbers of partners in the same code. The exception may depend on $J$.

| Hypothesis | Partners per typical word | Ones anywhere | Twos, all in $J$ |
|---|---:|---:|---:|
| $\Delta\le0.018 k$ | $1.975^k$ | $\ge0.012k$ | $\ge0.03k$ |
| $\Delta=o(k)$ | $2.093^k$ | $\ge0.012k$ | between $0.080k$ and $0.365k$ |

No pair counted has a three. For $J=[n]$ the first line applies at every root rate at least $3.25884$ since $\log(T/3.25884)<0.018$. The second applies to every prescribed linear block on a hypothetical theta-rate sequence. These strengthen the [earlier partner and total distance estimates](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#exponentially-many-partners-at-linear-distance) in count and control of both types, with a different distance requirement.

## Kernels

Let $t=0.2269$, $v=0.106$, $a_z=1-dz$, $c_z=u-ez$ and $Q(z)=a_z I+c_z A+zB=P-zD$. Write $W_z$ for its tensor on $J$ with $P$ elsewhere. **Both** $t,v$ are interior to the interval where $0\preceq Q(z)\preceq P$. Indeed $Q(z)=P(I-z(2I-A)/u)$ and the bottom adjacency frequency is killed by $P$. The next smallest adjacency eigenvalue is $2\cos(4\pi/7)=1+2q-4q^2$, giving the admissible endpoint $u/(1+4q^2-2q)>0.2269$.

For any subset $S\subseteq U$, size $\sigma M$ with $M=|U|$, tensor comparison above and the constant mode below give
$$
 \sigma^2 e^{-\Delta}\le M^{-1}\sum_{x,y\in S}W_z(x,y)\le\sigma .
$$
In particular neither estimate uses enumeration of the code.

## Removing tails at positive deficit

First replace $c_t$ by $0.09$ and the exterior $u$ by $1/2$. The hypotheses of [PATH](PATH.md) hold since $a_t>2(0.09+t)$ and $r=a_t+\sqrt2t>2(0.09+\sqrt2t)$. Thus the total normalized modified mass on $U$ is at most $r^k$. Restoring the weights on pairs with fewer than $0.012k$ ones costs at most $(c_t/0.09)^{0.012k}$ since $2u<c_t/0.09$. Their normalized $W_t$ mass is below $e^{-0.023k}$.

For fewer than $0.03k$ twos the ratio to $W_v$ is at most
$$
 \left((c_t/c_v)^{0.97}(t/v)^{0.03}\right)^k<e^{-0.021k}
$$
since $a_t/a_v<c_t/c_v<1<t/v$. Thus the total discarded mass divided by $M$ is at most $2e^{-0.021k}$.

For each remaining pair,
$$
 W_t(x,y)^2\le 0.4875^k W_v(x,y)
$$
by comparing $a_t^2/a_v,c_t^2/c_v,t^2/v$ separately, with $u^2\le u$ outside. If $S$ consists of the words with fewer than $1.975^k$ remaining partners in $U$, Cauchy–Schwarz on remaining pairs in $S^2$ gives
$$
 \sigma^2 e^{-0.018k}\le 2e^{-0.021k}+
 \sigma(1.975\cdot0.4875)^{k/2}.
$$
Since $1.975\cdot0.4875<e^{-0.036}$, $\sigma$ is exponentially small.

## The vanishing-deficit regime

Use the slope argument of BALANCE at $z=t$. For any fixed positive tolerance, all pairs outside that tolerance from
$$
 j/t=d(k-i-j)/a_t+ei/c_t
$$
in units of $k$ have exponentially small total normalized mass. The normalized triples $(k-i-j,i,j)/k$ on this line form the segment between
$$
 (a_t,0,dt),\qquad (0,c_t/u,et/u).
$$
Both endpoints have last coordinate strictly between $0.080$ and $0.365$. At either endpoint $(p_0,p_1,p_2)$,
$$
 -p_0\log a_t-p_1\log c_t-p_2\log t>\log(2.093)
$$
by [rational bounds](checks/heat.py). By linearity and compactness both strict inequalities persist throughout some fixed neighborhood of the segment with a fixed positive margin. Thus after removing the slope tails and few-one pairs every entry is at most $2.093^{-k}e^{-\xi k}$ for some $\xi>0$. On the rows with too few partners the remaining sum is at most $e^{-\xi k}$. Applying the subset lower bound as before proves the second line.

These are necessary properties of codes, with no independence demanded among the partners of different centers beyond membership in $U$. Neither partner count exceeds the available code size. The capacity interval has not moved.
