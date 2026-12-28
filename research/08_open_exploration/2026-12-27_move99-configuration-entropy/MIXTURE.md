# Long contacts can coexist with the short-contact premise

[PADDING](PADDING.md) used an exceptional component of exponentially small relative size. [ROWLAW](ROWLAW.md) excludes concentration there for uniform inputs. A separate issue is that changing a small fraction of the **coordinates** can change the leading order of the two-step expectation. This example has no exceptional branch of labels. It uses the [feedback construction](WALKS.md) at a vanishing reset density, with a bound uniform enough to distinguish cases A and B of [LOCALIZED](LOCALIZED.md).

## Case A can always be arranged if theta is sharp

Suppose $p\to0$ and a sequence of length-$d$ codes of sizes $M$ has $pd\to\infty$ and $\Delta_d=\log(T^d/M)=o(pd)$. At every sufficiently large index and for any integer $r\ge6$, some feedback code of size $M^r$ in $n=rd$ dimensions satisfies
$$
 \frac1{M^r}\sum_{x,y:\ i(x,y)\le\epsilon n}
 L_p^{\otimes n}(x,y)\le e^{-bpn}
$$
for absolute $\epsilon,b>0$ and $L_p=(1-p)P+pQ$. Under sharpness one can take $p$ tending to zero sufficiently slowly. No claim at a predetermined speed follows.

Take the prefix tree of messages with one independent uniform translation of the base code at each internal node. The first differing message block uses the same translation for both messages, so the leaves form a code. Group pairs by the number $s$ of initial equal blocks. Each common block contributes $(1-\mu p)^d$ after normalization. When $s<r$ the splitting block costs at most one by restricting the PSD kernel to the base code. Every later pair of blocks uses independent translations. After averaging, each such block contributes $M/T^d\le1$, and its normalized letter law is the independent product with one-site distribution $L_p(a,b)/(7w)$. This follows by summing over fixed paths first. The indices of distinct nodes use independent translations regardless of the actual values of the words.

If $s\ge r/2$, including identical leaves, the common prefix alone costs at most $e^{-\mu pn/2}$. Otherwise at least $r/3$ trailing blocks have the independent law, whose single-site probability of a one is $2(L_p)_{01}/w$ bounded below by a positive constant. The binomial lower tail gives an $e^{-\Omega(n)}$ bound at small fixed $\epsilon$. The factor $r+1$ for all groups costs $e^{o(pn)}$ uniformly since $pd\to\infty$. Some realization meets the stated bound.

With uniform input and **every** $0\le z=o(p)$, its tilted energy is at least $e^{-r\Delta_d}(1-2z/w)^n=e^{-o(pn)}$ by the constant mode. The short mass can only decrease. Therefore $m\gtrsim n$, and ROWLAW gives $N\asymp pn$. In particular excluding this behavior on all theta-rate families would itself prove strictness.

## Case B cannot guarantee the ambient scale even after spreading the weights

Suppose a case B sequence exists. Use its base lengths $d$, $p=k_0/d$, log deficits $o(k_0)$ and uniform short mass at least $e^{-o(k_0)}$ on $i\le\epsilon_d d$, $\epsilon_d\to0$. Take $\delta\to0$ arbitrarily slowly with $\delta/p\to\infty$. Use a product of $r$ blocks of length $d$, with $s=\lfloor\delta r\rfloor$ taken together as the feedback code just constructed, and $r-s$ ordinary independent copies of the base code. Choose $r$ so $s\sim\delta r\to\infty$. Then $k=p n=r k_0$ and the log deficit is $o(k)$.

Before tilting, the feedback factor has total uniform mass at least $e^{-s\Delta_d}$ by the constant mode. Restrict to short contacts on all ordinary copies and allow every pair in the feedback factor. The resulting mass is $e^{-o(k)}$ or larger, and $i/n\le\epsilon_d+s/r\to0$. This gives case B. Choose the admissible tilt $z$ from that witness. For the resulting **uniform input** the stationary start and the transition factor exactly by products. The feedback coordinates alone contribute
$$
 N\ \ge\ c p s d\ \sim\ c\delta k,\qquad
 N/(np^2)\longrightarrow\infty .
$$
This retains $H_2(\pi)\ge n\log T-o(k)$ and all [conditional conclusions](ROWBLOCKS.md). The example works whenever B exists and leaves its existence unresolved. In particular a bound without a quantitative dependence on the fraction of long-contact axes is too strong to serve as a general intermediate step.

The next comparison must be stable to both changes, or select a code or set of axes where the two mechanisms can be excluded. Selecting axes only by small *unconditional* single-site marginals need not detect a product hidden by a random choice of coordinate ordering across different parts of a code.

## Equalize the axes

Make $r$ large enough that $d+\log n=o(k)$. Take $n$ copies of the mixture just built, using every cyclic permutation of the $n$ coordinates once, and distinguish the copies by unique tags in $\{0,3\}^l$ with $l=d\lceil(\log_2 n)/d\rceil=o(k)$. This is a union, so each word has length $n+l$ and $p(n+l)$ is integral. Different tags give zero interaction at every tilt. The deficit increases by $l\log T-\log n=o(k)$ and the uniform energy and short-pair mass have the additional factor $(1-\mu p)^l=e^{-o(k)}$. The stationary distribution is an equal mixture of the permuted laws. Every data axis now has the same unconditional gap statistics, including mutual-three probability at least a constant times $\delta p$. Counting on any positive-density set of axes in this fixed law preserves the obstruction. This argument allows selecting a single copy at log cost $\log n=o(k)$, or changing the kernel before evaluating the law. Neither operation is covered by the obstruction.
