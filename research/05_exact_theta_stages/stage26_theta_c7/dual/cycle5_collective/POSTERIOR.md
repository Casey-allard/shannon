# What two words seen by the same observer must reveal

Take a uniform word $X$ from a physical code $C\subseteq\mathbb Z_7^n$, $M=|C|$. Add independent noise to its coordinates, with probabilities $1/v,a/v,a/v$ on $0,+1,-1$, where $0<a<1$ and $v=1+2a$. Write $Y$ for the resulting observer, $p=2a/v$, and $h_2$ for binary entropy in nats. The observation law is $P_Y(y)=L_C(y)/(Mv^n)$. Its posterior $\pi_y(x)=K_a(y,x)/L_C(y)$ is defined at every observer of positive probability.

## A pair observed together

For an axis $i$, let $r_i^+,r_i^-$ be the posterior probabilities of the two nonzero offsets $X_i-y_i$ and $m_i=\min(r_i^+,r_i^-)$. Choose a minority sign in each axis, breaking ties arbitrarily. The set of coordinates where a visible word uses a minority sign identifies that word uniquely. Indeed, any two distinct visible words must be physically separated, and each separating coordinate uses opposite nonzero signs. Entropy subadditivity now gives $H(\pi_y)\le\sum_i h_2(m_i)$.

For independent posterior draws $X,X'$ at the same observer, let $s(X,X')$ count physically separating coordinates. All such separations have circular distance two. Concavity of $h_2$ and the mean-square inequality give

$$\frac{\mathbb E[s(X,X')\mid Y=y]}n
=\frac{2}{n}\sum_i r_i^+r_i^-
\ \ge\ \frac{2}{n}\sum_i m_i^2
\ \ge\ 2\left[h_2^{-1}\!\left(\frac{H(\pi_y)}n\right)\right]^2,$$

where the inverse takes values in $[0,1/2]$.

At the Lovász weight $a_*=1/(2\cos(\pi/7))$, this gives an extensive pair distance for typical observers of **every** code of size $M\ge(16/5)^n$. In fact, with $W(y)=\max_x K_a(y,x)$,

$$\mathbb E_Y\max_x\pi_Y(x)=\frac{\sum_y W(y)}{Mv^n}
\le\left(\frac{\sqrt{(7/M^{1/n})(1+2a^2)}}{1+2a}\right)^n.$$

Use Cauchy–Schwarz and $\sum_y W(y)^2\le M(1+2a^2)^n$. At $a_*$ the bracket is below $9/10$, using $11/20<a_*<9/16$. Hence outside probability $(9/10)^{n/2}$ the posterior entropy per site is at least $-\tfrac12\log(9/10)$. The conclusion concerns the conditional mean distance between two draws and allows different distance distributions for different observers. [Exact rational check](check.py)

## Saturation and the information in the signs

Suppose quiet codes attain $M^{1/n}\to 7/v$. Their mean load $\bar L=Mv^n/7^n$ satisfies $-\log\bar L=o(n)$. With $U$ the uniform law on all observers,

$$\mathbb E_Y[-\log L_C(Y)]=-\log\bar L-D(P_Y\|U).$$

Both sides of the resulting decomposition of $-\log\bar L$ are nonnegative by quietness and the divergence inequality. Thus $D(P_Y\|U)=o(n)$. The identity $H(\pi_y)=\log L_C(y)-\log a\,\mathbb E[h(X,Y)\mid Y=y]$ and the binomial law of $h(X,Y)$ give $H(\pi_Y)/n\to-p\log a$ in mean absolute error. Indeed, conditioning can only reduce the mean absolute deviation of $h(X,Y)/n$ from $p$, which is at most $\sqrt{p(1-p)/n}$. At $a_*$, the preceding pair-distance lower bound at a typical observer therefore tends to $2[h_2^{-1}(-p\log a_*)]^2\approx0.0173545$.

Complete the sign of each zero noise symbol by a fair independent sign. The resulting sign vector $Z$ is iid fair, independent of $X$ and of the Bernoulli-$p$ indicators of nonzero noise. Given $Z=z$, each word produces an oriented binary cube of possible observations. The cubes of different words are disjoint, since their intersection would make the two words physically confusable. Therefore the word and the indicators can be recovered from $(Y,Z)$, giving exactly

$$H(Y\mid Z)=\log M+nh_2(p),\qquad
\log M=n\log7-nh_2(p)-D(P_Y\|U)-I(Y;Z).$$

Along a quiet sequence attaining $7/v$, this forces $I(Y;Z)/n\to\log v-h_2(p)=p\log(2a)$. At $a_*$ this is approximately $0.0548586$ nats per coordinate, conditional on $\Theta(C_7)=\vartheta(C_7)$. At $a=3/5$ existence follows unconditionally from the [quiet capacity theorem](README.md).

## Exact profile after independent sign errors

For $1/2<a<1$ suppose $\Theta(C_7)\ge7/v$. Flip each sign of $Z$ independently with probability $\delta\in[0,1/2]$, obtaining $Z_\delta$. **There exists a single sequence of quiet physical codes** of rate approaching $7/v$ for which, at every $\delta$,

$$\lim_{n\to\infty}\frac{I(Y;Z_\delta)}n
=p[\log(2a)-h_2(\delta)]_+.$$

Here and below limits run along the constructed dimensions. Every quiet sequence attaining that rate has at least the displayed limiting lower bound. Given $Z_\delta=z$ the noise is a product with masses $1-p,p(1-\delta),p\delta$ on zero, the specified sign and the opposite sign. Its entropy per site is $h_2(p)+p h_2(\delta)$. Thus $H(Y\mid Z_\delta)\le\min(n\log7,\log M+n[h_2(p)+p h_2(\delta)])$. The preceding saturation estimate gives the claimed lower bound.

For attainment, the following calculation applies to a finite physical block code of length $d$ and size $m$, with independent uniform translations at its message-prefix nodes as in the quiet coding theorem. Put $n=dt$ and $r=m^{1/d}$. Consider any fixed additive channel law $W$ on seven letters, permitting predetermined reflections at individual sites. Let $P_{C,z}$ be the output law for uniform messages in the full translated code for a reflection pattern $z$. Sample a message, its noise, and the shifts on its own path. Write

$$S_j=\sum_{k=1}^j\left(d\log7-\log m+\log P(W_k^d)\right),\quad S_0=0,$$

using the actual probabilities of the transmitted noise blocks, with reflections included. The mean increment is $\mu=d(\log7-\log r-H(W))$. Conditioning on these sampled variables and averaging over the other shifts gives

$$\mathbb E_{\rm other\ shifts}\!\left[7^n P_{C,z}(Y)\right]
\ \le\ 7^d\sum_{j=0}^t e^{S_j}.$$

To see this, group alternative messages according to the length $j<t$ of the common prefix. There are at most $m^{t-j}$ alternatives in the group. Each has the same first $j$ noise factors as the transmitted message. Bound the likelihood at the first different block by one. On its remaining $t-j-1$ blocks the fresh independent uniform shifts give average likelihood $7^{-d(t-j-1)}$. Divide by $m^t$ and multiply by $7^n$ to obtain $7^d e^{S_j}$. The transmitted message contributes $e^{S_t}$.

Fix $d,W$ and $\varepsilon>0$. On the noise support the increments are bounded, with the same law for each reflection. By the bounded-sum tail bound and a union over prefixes,

$$\Pr\!\left\{\max_{j\le t}S_j>t[\mu]_++\varepsilon n\right\}
\le e^{-c n}$$

for all sufficiently large $t$ and some $c>0$. Conditional Markov applied to the preceding first-divergence inequality gives an exponentially small joint probability of $\log(7^nP_{C,z}(Y))>t[\mu]_++2\varepsilon n$. This probability can also be averaged over any random reflection pattern independent of the message and the shifts.

For a fixed finite list of channels, Markov again selects a deterministic tree with exponentially small exceptional mass for each channel. It can simultaneously satisfy the raw-load event of the quiet theorem, whose probability is at least $1/2$. Expurgation and thinning in that theorem retain a fraction $f=e^{-o(n)}$ of its messages. Restricting the uniform input to this subset increases the exceptional mass by at most $1/f$ and each output density by at most $1/f$. The log density is always at most $n\log7$. Consequently the pruned output obeys

$$\frac1n\,\mathbb E_z D(P_{C',z}\|U)
\le [\log7-\log r-H(W)]_++2\varepsilon+o(1).$$

The reverse bound follows from $H(Y\mid z)\le\log|C'|+nH(W)$ and nonnegative divergence. Choose finite bases with $r\uparrow7/v$ strictly from below, then choose $t$ sufficiently large for each fixed base, error tolerance and finite list of sign-error channels. A diagonal choice handles a countable dense set of $\delta$ including the endpoints. The identity $I(Y;Z_\delta)=\mathbb E_z D(P_{C',z}\|U)-D(P_Y\|U)$ gives the displayed profile there. Independent extra flips degrade any earlier binary sign channel on $[0,1/2]$. Monotonicity of mutual information and continuity of the limiting expression extend the conclusion to every $\delta$.

This extremal profile is compatible with actual disjoint oriented cubes. Any improvement of the global heptagon bound at $a_*$ through the noisy signs would need information beyond a universally stronger lower bound for this scalar entropy curve. The simultaneous pair-separation inequality above remains available for tests retaining the posterior joint geometry.
