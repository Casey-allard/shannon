# When the rotation chooses the next notes

[Time and dimension](HARMONIC_TIME.md) · [four real coordinates](POLAR_CONTACT.md) · [finite checks](../checks/rotating_phase.py)

The fixed twist in the earlier drawing preserves every decoding decision. Here the previous state rotates **before** choosing the transmitted pair. Unlike [translated trees](CAUSAL.md), the state can change the quantization itself. We also test all delayed schemes confined to the resulting strip of pairs, without assuming the receiver knows the state.

## A rotating fractal that actually transmits

Start at $z=0$. For each decimal digit d update $z'=(d+iz)/10$. Put $x=\Re z'$. Read the two complex phases $(e^{2\pi i x},e^{6\pi i x})$ in seven equal sectors each, numbered by $q(t)=\lfloor7\{t\}\rfloor$. Send $q(x),q(3x)$ in two successive uses. In particular $x=d/10-\Re z_{\rm two\ steps\ back}/100$ where the lag is measured from the new state. The histories 000 and 100 send different final pairs even though the current digit is identical.

The compact attractor of the ten maps is self-similar. First-level pieces have real projections in $[d/10-1/100,d/10]$ by the invariant unit disk and $|\Im z'|\le1/10$. Thus cylinders of depth m have diameter at most $2\cdot10^{-m}$ and separation at least $0.9\cdot10^{-m}$. Equal cylinder masses and the cylinder covers give Hausdorff dimension one. This describes the state with the newest digit first. Forward decoding uses the received history.

Given the same old state, two digit choices differ in phase by $h/10$ for nonzero h modulo ten. At least one of h and 3h has circular distance at least three from zero modulo ten. Since $3/10>2/7$, the two possible output boxes are disjoint. The receiver tests the ten branches and updates the known state after each pair. Thus the rate is $\sqrt{10}$, independent of measuring the real state at the receiver. This recovers the ten-square count in the supplied torus picture. It gives no rate improvement.

## An exact limit even with arbitrary memory

Write a transmitted pair as $(a,b)$ and its relative phase residue as $r=b-3a\pmod7$. Allow any **five consecutive residues** per pair, with the window start s fixed in advance for each time. This includes $q(x),q(3x+\delta)$ with arbitrary history-dependent $0\le7\delta\le2$ and arbitrary x. The effective graph has exactly the capacity of the 21-cycle per pair.

Indeed write $b=3a+s+j\pmod7$, $0\le j\le4$, and fold to
$$
 k=3a+j\pmod{21}.
$$
If two k values coincide or are adjacent then the b labels are confusable. Also $3(a-a')$ has a representative modulo 21 in $[-5,5]$. The only multiples of three there are $0,\pm3$, so a is confusable too. Folding therefore sends every code injectively to a cycle code. Conversely the subalphabet $0\le j\le2$ induces precisely the cycle. For confusable a choose their signed difference in $[-1,1]$. Then the signed k difference lies in $[-5,5]$, where confusability modulo seven forces $0,\pm1$. Every cycle label occurs. Both arguments apply coordinatewise across any number of pairs.

Put $V=21\cos(\pi/21)/(1+\cos(\pi/21))$. The kernel with diagonal one, neighbor entries $1/(2\cos(\pi/21))$ and other entries zero is PSD by the cycle Fourier eigenvalues. Its constant component is $1/V$. Tensoring and evaluating on a uniform code gives size at most $V^m$ in m pairs. Hence the per-use rate is at most $\sqrt V<3.232$, below the [existing lower bound](OCEAN_SLOTS.md). Sublinear extra frames cannot change this by the prefix argument in HARMONIC_TIME. Even $V<10.5$ suffices. This also rules out eleven free digits per pair with reliable delayed recovery inside these windows.

## A necessary amount of variation in the relative phase

For **any** m-pair C7 code, assign each word any sequence W of window starts covering its residues. With a uniform message X, each conditional support given W has size at most $V^m$. Hence in bits
$$
 H(W)\ge \log_2|\mathcal C|-m\log_2 V.
$$
The same holds for randomized assignments by mutual information. Reaching T requires at least $2\log_2(T/\sqrt V)\approx0.07615$ bits per pair of window information even for the cheapest assignment. A predetermined rotation schedule or a subexponential list cannot do this. This is a necessary condition on the code, with no side information supplied to the receiver.

The first failed extension is six residues. At s zero the pairs $(0,0)$ and $(5,6)$ fold to 0 and 20 yet their first notes distinguish them. The check finds precisely seven such unordered failures. Opening this sixth residue changes the graph. It does not prove a gain in capacity. The live design question is whether choices at these boundary pairs can carry information across scales while keeping every pair of messages distinguishable by the deadline.

## Two spirals, the selected strip and the unused strip

[Interactive decoder](../checks/dual_spiral.html). Interpret the suggestion as using **both** the three cells hit in each row by the harmonic curve and the four cells it misses. No extra flag is transmitted. Fix the origin s of the relative phase. Let $j=[b-3a-s]_7$ be in $0,\ldots,6$. The first path uses $j=0,1,2$. Its complement uses $j=3,4,5,6$. They cover the full channel. Each alone has the cycle ceiling, but that ceiling need not hold for mixtures. This differs from [vacancy projection](VACANCY_SPAN.md) because a previously unused cell becomes a competing message with its own possible received outputs.

Keep $k=3a+j\pmod{21}$ on both paths. At $s=0$, $(0,0)$ and $(5,0)$ both have k zero. Their first outputs lie respectively in $\{0,1\}$ and $\{5,6\}$. This is one recoverable binary choice at a fixed k. In the opposite direction, $(0,0)$ and $(0,6)$ have k values 0 and 6 yet share the observation $(0,0)$. One cannot count the path bit independently.

Here is the complete list of ways to separate an apparently confusable pair. Orient it with the larger j first. For adjacent or equal folded labels, the triples $(j,j',k'-k)$ giving physical separation are exactly
$$
 (6,0,0),\quad(5,0,1),\quad(6,1,1).
$$
Indeed b is confusable. The representative $k'-k+j-j'$ of $3(a'-a)$ must be a multiple of three in $[-1,7]$. Separation requires six. The three triples are exactly its solutions. Each goes between the two paths. This also sharpens the entropy statement above to the binary path record since each path lies in a five-residue window.

**Every high-rate code needs many such recoveries.** For any m-pair code of size M and any fixed schedule of origins, connect two distinct messages when their folded strings stay equal or adjacent at every step. Each edge needs one of the three recoveries somewhere. An independent set projects to a cycle code, so has size at most $V^m$. The mean degree is therefore at least $M/V^m-1$ by random ordering and Jensen. The same proof applies to every subset. In particular at least half the messages have degree at least $M/(2V^m)-1$. At the target rate that is exponential in m. A global binary choice between entire paths is insufficient.

There is also a test without an origin convention. For signed pair differences e and l in $[-3,3]$, a uniformly shifted origin makes k labels equal or adjacent with probability
$$
 p(e,l)=1_{|l|\le1}\max(0,1-|3e-l|/7).
$$
Indeed their difference must equal l modulo 21. The difference of the two j values must then equal $l-3e$ as an integer since the possible wrap is out of range. Exactly $\max(0,7-|3e-l|)$ origins do this. Independent shifts per pair therefore give
$$
 M^{-2}\sum_{x,y\in\mathcal C}\prod_t p(e_t,l_t)\ge V^{-m}.
$$
The diagonal contributes only $1/M$. This tests actual physical words. It does not prove a capacity gain. Any proposed coupling must preserve the recoveries without introducing genuine overlaps such as the second example. The [finite check](../checks/rotating_phase.py) enumerates all origins and all pairs.
