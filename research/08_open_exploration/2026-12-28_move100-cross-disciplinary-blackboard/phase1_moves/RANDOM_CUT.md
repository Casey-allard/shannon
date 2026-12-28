# A typical exterior leaves exponentially fewer completions

[B92](SPLIT.md) lets small projected blocks look uniform after a short seed. Here we condition on the **complement** of a random block. [B53](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) uses a worst-case terminal independence number. We will need an exponential improvement over that number's theta bound on typical exterior observations. A prescribed cut of a product can leave a full independent factor, so randomizing the cut matters.

Let $C$ be a separated heptagon code of length $n$, size $M$ and $\Delta=n\log T-\log M=o(n)$. Draw $X$ uniformly, choose the missing set $J$ independently uniformly of size $k$, and write $E=J^c$, $m=n-k$, $r=\min(k,m)\to\infty$. Consider two experiments.

* Report $X_E$ exactly.
* At each exterior site report an independently chosen uniform incident cycle edge of the true letter.

In either case let $F$ consist of the restrictions to $J$ of all codewords compatible with the reports. These restrictions are distinct and separated because the exterior lists are cliques. There are absolute $c,c'>0$ such that eventually
$$
 \Pr\{|F|>T^k e^{-cr}\}\le e^{-c'r}. \tag{1}
$$
The scale is the smaller side of the cut. In particular no relation $\Delta=o(r)$ is needed in (1). Such a relation will be used to normalize [partner rows](OUTSIDE.md).

## Full output and a short prefix

Write $a=1$ or $2$ for the number of possible reports per letter and $Y$ for the reports if made at all sites. Since the code is separated, $Y$ is uniform on $M a^n$ strings. For each fixed cut and exterior report, the compatible output fiber has size $a^k|F|$, uniformly distributed conditional on the exterior.

For any prescribed word $z$, the empirical distribution of $X_i-z_i$ is exponentially concentrated at uniform for every fixed tolerance. Translate the code coordinatewise, and use [the one-letter diagonal perturbation](../../2026-12-27_move99-configuration-entropy/JOINTTYPE.md#step-1-uniform-marginals-with-exponential-errors) as in [BATCH](BATCH.md#simultaneous-predictions) on the seven indicators. This holds uniformly in $z$ since the code bound before dividing by $M$ is $T^n e^{-\Omega(n)}$.

Consequently for any fixed report word $y$, the fraction of sites with $Y_i=y_i$ exceeds $0.145$ only with probability $e^{-\Omega(n)}$. In the edge case take $z_i$ to be the left endpoint of $y_i$. The conditional mean match fraction is half the mass on offsets zero and one. Use the preceding concentration with a sufficiently small fixed tolerance and then bounded differences on the independent report choices.

For a random ordered prefix $I$ of $\ell$ distinct sites and an independent copy $Y'$, sample without replacement among the matching sites to obtain
$$
 \mathbb E_I\sum_t \Pr(Y_I=t\mid I)^2
 =\Pr(Y_I=Y'_I)\le 0.145^\ell+e^{-\Omega(n)} .
$$
Since $2T<1/0.145$, there exist fixed $\beta,\delta>0$ such that for $1\ll\ell\le\delta n$, the actual prefix surprisal exceeds $\ell(\log(aT)+3\beta)$ except with probability $e^{-\Omega(\ell)}$. This is Markov on the mass of the sampled prefix, choosing $\delta$ small relative to the concentration exponent. When $m\le\delta n$ use $I=E$ in random order. Then
$$
 a^k|F|=M a^n\Pr(Y_E\mid E)
 \le(aT)^k e^{-\Delta-3\beta m}
$$
with the claimed tail. Here the probability denotes the mass of the realized exterior.

## Charging the missing symbols

For $m>\delta n$ use $\ell=\lfloor\delta n\rfloor$. Draw a uniform order of all sites, then choose $J$ uniformly among the $k$-subsets **after** the first $\ell$ positions. This preserves the required law of $(J,Y)$. In that order use the true successive conditional probabilities of the next output letter given the previous ones. On impossible histories use any probability distribution. Mix each distribution with a fixed small weight $\epsilon$ of uniform, and write $l_i$ for the resulting negative log probability paid at position $i$ on $Y$.

* The sum of all losses is at most $n\log(aT)-\Delta-n\log(1-\epsilon)$, by the chain rule and uniformity on the support.
* The first $\ell$ losses sum to at least $\ell(\log(aT)+2\beta)$ except with probability $e^{-\Omega(n)}$. The smoothed prefix law is a probability measure, so its likelihood relative to the actual law exceeds $e^{\beta\ell}$ with probability at most $e^{-\beta\ell}$.
* Take $-\log(1-\epsilon)<\beta\delta/2$. The remaining mean loss is then below $\log(aT)$ by a fixed positive margin. Each loss lies in $[0,\log(7/\epsilon)]$.

Given the order and $Y$, sampling without replacement gives $\sum_{i\in J}l_i\le k(\log(aT)-2c)$ except with probability $e^{-\Omega(k)}$ for a sufficiently small $c>0$. For fixed order, cut and exterior reports, the product of the smoothed probabilities at the missing sites defines a probability distribution over completions. Indeed the exterior is available as side information, and missing symbols are generated in order. Hence at most $(aT)^k e^{-2ck}$ strings can satisfy the loss bound. If $|F|>T^k e^{-ck}$, their fraction in the uniform conditional output fiber is at most $e^{-ck}$. Combining with the sampling estimate proves (1).

The use of an all-site order independent of the word, smoothing before sampling, and the exponential prefix margin are essential in this argument. An average entropy inequality alone would leave a possibly large upper tail of fiber sizes.
