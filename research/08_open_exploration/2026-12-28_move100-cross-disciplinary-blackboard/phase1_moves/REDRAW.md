# Many mixed pairs around a single observation

[OBSERVER](OBSERVER.md) allowed different sites to use different partners. [SUPPORTS](SUPPORTS.md) allowed a different observation for each pair. Here we require the **same observation for an entire family**, and use the actual conditional sampling law. The cost is that this section requires full words and has no prescribed chords. We adapt the [Move 99 list transfer](../../2026-12-27_move99-configuration-entropy/LISTS.md) to a different statistic. The observation reports a noisy letter everywhere. The hidden assumption to avoid is that one-site uncertainty adds across coordinates. We give the decoder earlier answers in the conditional calculation and explicitly pay for them in the entropy identity.

Let $X$ be uniform on a separated full code $C\subseteq\mathbb Z_7^n$, with $\Delta=n\log T-\log|C|=o(n)$. Draw $Z_i$ independently uniformly from $X_i,X_i\pm1$. Then given $Z=z$, the word is uniform on
$$
 F_z=C\cap\prod_i\{z_i-1,z_i,z_i+1\}.
$$
Independently redraw $Y$ from this conditional distribution. Write $S_j(X,Y)$ for the sites at distance $j$.

**Theorem.** With probability $1-e^{-\Omega(n)}$, $X,Y$ have at least $0.0002n$ ones, at least $0.01n$ twos and no threes. Moreover some $c>0$ allows $\lfloor e^{cn}\rfloor$ independent conditional draws with the same simultaneous conclusion for **every pair** with exponentially small failure probability. For **each** word in that sample, the one-patterns of its partners are pairwise separated by at least $0.0002n$ in symmetric difference, and their two-patterns by at least $0.01n$. This concerns typical $Z$ under the channel, not uniform ambient $z$.

## The error mask cannot be listed

Write $E_i=\mathbf1_{X_i\ne Z_i}$ and $\ell=\log(3T/7)=0.351964\ldots$. The chain rule gives
$$
 n\ell-\Delta\le H(X\mid Z)=H(E\mid Z)+H(X\mid E,Z).
$$
For site $i$ and context $(Z_{-i},E_{<i})$ let $q$ be the conditional law of $X_i$. The channel at $i$ is still uniform on three letters given the word and this context. Write $s_v=q_{v-1}+q_{v+1}$. Choose an independent set of letters in this cycle leaving out mass $m$ with
$$
 m\le\sum_v\frac{q_v s_v}{q_v+s_v}
 \le \frac{3}{4\log 2} H(E_i\mid Z_i,\text{given context}).
$$
Zero denominators give zero. For the first inequality use independent exponential clocks of rates $q_v$ on the support, retaining strict local minima. Each $v$ wins with probability $q_v/(q_v+s_v)$ by integrating the density of its clock against its neighbors' survival probabilities. Fix an outcome at least as good as the mean. Unlike [Stage 33](../../../05_exact_theta_stages/stage33_c7_exact_solution/phase2_track2/S33_B_FACE_CAPTURE_ROUNDING.md), this uses no comparison between different replicas. For the second inequality the output $v$ has probability $(q_v+s_v)/3$ and conditional error probability $s_v/(q_v+s_v)$. Binary entropy satisfies $h(t)\ge4(\log 2)t(1-t)$. Indeed $\log 2-h((1+x)/2)=\sum_{k\ge1}x^{2k}/(2k(2k-1))\le x^2\log 2$ for $|x|\le1$, by integration of the power series and continuity at one.

For fixed $(E,Z)$ encode each word by the signs at the marked sites. At each such site use the [sine decoder](OBSERVER.md) on the retained independent set for the given context. Use a fair coin when neither endpoint was retained, and in all cases mix in a fair coin with weight $\delta=1/200$. These product probabilities sum to at most one over distinct compatible words at fixed $(E,Z)$. Although the decoder uses the previous bits of $E$, it does not use future bits to select the split. Thus averaging the two signs given the word and context is valid. Retained letters have mean cost per off-center letter at most $\log(\varphi/(1-\delta))$ with $\varphi=(1+\sqrt5)/2$, and removed letters cost at most $\log(2/\delta)$. Summing conditional entropies of the mask in order yields
$$
 n\ell-\Delta
 \le \tfrac23n\log(\varphi/(1-\delta))+
 \left(1+\frac{\log(2/\delta)}{2\log2}\right) H(E\mid Z).
$$
In particular $H(E\mid Z)>0.005n$ whenever $\Delta\le0.001n$. So far only distinct full words were needed.

For any rule listing at most $e^{0.003n}$ masks from $Z$, the success probability is at most $2e^{-\eta n}$ for all sufficiently large $n$, where $\eta=10^{-8}$. Fix any independent randomness. If success were larger, retain words of conditional success at least $e^{-\eta n}$. The retained fraction is at least $e^{-\eta n}$, so its deficit is below $0.001n$ eventually. Use the uniform law on this subcode.

For each retained word couple its channel output $Z$ to $\widetilde Z$ having its output law conditioned on success for that word. The relative entropy of the changed law against the original is at most $\eta n$. Sequentially couple each conditional changed symbol to the original uniform symbol with the maximum possible agreement. Given the word and both histories the original marginal remains the original channel, and the changed marginal uses its own history. The expected mismatch fraction is at most $\rho=\sqrt{\eta/2}$ by the divergence chain rule, Pinsker's inequality and concavity of the square root. At every mismatch there are at most six possible new output letters. Moreover the mask can change only on the mismatches. Hence
$$
 H(E\mid Z)\le H(\widetilde Z\mid Z)+H(\widetilde E\mid\widetilde Z)+
 H(E\mid\widetilde E,Z,\widetilde Z)
 \le n[h(\rho)+\rho\log6+0.003+\rho\log2]<0.005n,
$$
a contradiction. Here $\widetilde E$ is the mask for the changed observation. The last term explicitly pays for changed mask bits.

## Distances and shared patterns

For two words around $z$, $S_1$ is the symmetric difference of their error masks. Given $Z$, a target pattern for $S_1(X,Y)$ may be chosen using $Y$ and any further independent conditional draws. Invert the symmetric difference with the mask of $Y$ and list the ball of radius $0.0002n$. Since $h(0.0002)<0.003$, the preceding list bound applies. Taking the zero target gives many ones. Taking the target from another draw gives separation of their patterns relative to $Y$.

For twos, $|F_Z|\ge e^{(\ell-0.01)n}$ except with exponentially small probability. Sum $\Pr(Z=z)=|F_z|/(3^n|C|)$ over small fibers using at most $7^n$ outputs. Also $Y$ has at most $0.36n$ centers ($Y_i=Z_i$) except with exponentially small probability, by the original channel law for $(Y,Z)$. Given such $z,y$, fixing the pattern $S_2(X,y)$ leaves at most $2^{0.36n}$ choices of $X$. On sites with $y$ off-center, the pattern either forces its opposite or permits only its own letter and the center. No two candidates can separate there. On center sites the candidates therefore have disjoint binary cylinders as in [OBSERVER](OBSERVER.md). Even allowing a radius $0.01n$ around any target leaves conditional probability at most
$$
 \exp(n[0.36\log2+h(0.01)-\ell+0.01]),
$$
exponentially small. Again the target may be zero or the pattern from another independent conditional draw. Three-step differences are impossible. A union bound over ordered pairs and triples proves the sample statement.

## What is still missing

The argument constructs a distribution of dense families of mixed pairs, even after conditioning on one common observation. It does not compare their cost across different observations. Each pair with $s_1$ ones and $s_2$ twos lies in exactly $3^{n-s_1-s_2}2^{s_1}$ fibers. Each word lies in $3^n$. Counting the same family separately at each center can reuse both the words and the pairs exponentially often. [Numerical checks](../checks/observer.py) cover the margins, not the asymptotic transfer.

## What changes on moving the observation

There is already a concrete restriction on how the fibers meet. Given the same $X$, independently draw $Z,Z'$ by this channel, then $Y,Y'$ from the respective fibers. Both pairs from $X$ satisfy the theorem except with exponentially small probability. Yet
$$
 \mathbb E|S_3(Y,Y')|/n > 6\cdot 10^{-8}
$$
for all sufficiently large $n$. In particular the two families cannot always belong to a single larger family without threes. This is a constant-probability result, with no concentration claim.

To prove it, use $q$ given only $Z_{-i}$, without earlier mask bits. Retain letters with $q_v\ge\tau=0.003$. Use fair endpoint ties among retained letters, deterministically favor a sole retained endpoint, and otherwise split evenly. Mix each decision with a fair coin of weight $\delta=7\tau$. Let $f$ be the probability for a uniform site and the original sample that $X_i$ **and both letters at distance two** are retained. The disjoint binary cylinders in [OBSERVER](OBSERVER.md) now give
$$
 \ell-\Delta/n\le H(X\mid Z)/n
 \le (1+f)\log(2)/3+
 \tfrac23[-\log(1-\delta)+\delta\log(2/\delta)].
$$
Indeed each retained input faces at most one tie unless both competitors survive. Each possible sign of the noise costs with probability $1/3$. Removed inputs have total conditional probability at most $\delta$. Hence $f>0.18$ eventually.

Let $a_i(x)$ be the conditional probability of this retention event given the site and word. Given a qualifying exterior observation, each of the two signs of noise has probability $1/3$. For that sign the opposite endpoint has posterior mass at least $\tau$, since the uniform likelihood restricts $q$ to the three compatible letters and renormalizes. Thus each of $x_i\pm2$ has probability at least $\tau a_i(x)/3$ under one redraw from $x$. Two independent redraws taking opposite such steps have mutual distance three at that position. Averaging and applying Jensen gives at least $2(\tau f/3)^2$ as claimed. The independence here is **given the word**. Redrawing inside one fixed fiber instead makes any three impossible.
