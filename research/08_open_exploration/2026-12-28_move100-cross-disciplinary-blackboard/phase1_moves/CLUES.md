# How much can the other notes tell us?

[Six binary clues](DIAMOND.md) · [Wave normalization](OCTAVE.md) · [Earlier redraw](REDRAW.md)

B92 hides information from small projections. Here each predictor sees **every other output**. We favor observations where two genuine words can coincide after adding noise. This pays simultaneously for overlapping tests. High entropy alone would fail. One parity equation on uniform letters determines every missing output at cost only $\log 7$.

Use OCTAVE notation, $s=7/T=1+2u$, $W=K/s$, $B=s W^2$ (matrix product). The channel $W$ has probabilities $1/s,u/s,u/s$ on the original note and its two neighbors. Subscript $n$ denotes tensor power. Logs are natural.

## Rate comparison

For a nonempty separated code $C$ of size $M$, take any nonnegative unit Euclidean vector $v$ supported there. Put
$$
 F=(7s)^{n/2} W_n v,\quad R=\mathbb E_U F^2=v^t B_n v,\quad g=-\log R
$$
with $U$ uniform on the torus. Sample $Z$ with density $F^2/R$ against $U$, then independently draw two words $X,Y$ with the same posterior
$$
 p(x\mid z)=v_x W_n(z-x)/(W_n v)_z.
$$
The joint pair weights are $v_x B_n(x,y)v_y/R$. Define
$$
 d_X=n\log T-H(X),\quad d_Z=n\log 7-H(Z),\quad
 e=\mathbb E_X D(P_{Z\mid X}\Vert W_n(\cdot-X)).
$$
Then
$$
 \boxed{d_X+D(P_X\Vert v^2)+2e=d_Z+g\le15g.} \tag{1}
$$
All left terms are nonnegative by the Lovász bound and relative entropy. In particular
$$
 M/T^n\le\lambda_{\max}(B_n[C,C])\le(M/T^n)^{1/15}.
$$
The lower bound uses uniform amplitudes and the constant Fourier mode. For the upper use (1) with a nonnegative maximizing vector, which also gives $P_X=v^2$ by the eigenvector equation. An exponential bound on these overlaps implies strictness. Subexponential loss on actual separated codes implies equality. Unlike the octave test, $B$ keeps both rotating planes and forbids distance three.

## Proof

Write $A=\sqrt W$ for the positive spectral square root. With uniform norms on seven notes, $\|Af\|_r\le\|f\|_2$ at $r=28/13$. For centered real $h$, $\|Ah\|_2^2\le .803\|h\|_2^2$ by the multiplier $b_1$. Its squared supremum is at most $2(b_1+b_2)\|h\|_2^2<2.32\|h\|_2^2$ by Fourier Cauchy–Schwarz and the bounds on $q$ in OCTAVE. Hence $(r-1)\|Ah\|_r^2\le\|h\|_2^2$ by interpolation since $(15/13)^{14}(.803)^{13}(2.32)<1$.

For real constant $a$ and centered $Y$, the second derivative of $\|a+tY\|_r^2$ is at most $2(r-1)\|Y\|_r^2$. Differentiate, discard the nonpositive squared first-moment term and apply Hölder to $\mathbb E |a+tY|^{r-2}Y^2$. The case $a=0$ follows directly by homogeneity. The first derivative at zero vanishes. Integrating up to one gives the claim with $Y=Ah$. Minkowski interchanges norms as in OCTAVE, so the estimate tensorizes. Now $\|(7s)^{n/2}A_n v\|_2^2=v^t K_n v=1$ by separation. Applying the other square root yields $\|F\|_r\le1$.

Under the tilted law, Jensen gives $(r-2)\mathbb E\log F\le g$, hence $d_Z=2\mathbb E\log F+g\le14g$. Divide the joint probability by $v_x^2 W_n(z-x)$. The ratio on positive mass is $s^n(W_nv)_z/(Rv_x)$. Taking logs and expectations gives (1).

In fact **every** joint law on $C$ and its noisy observations satisfies $d_Z\le(14/15)(d_X+2e)$. Take $v=\sqrt{P_X}$ and compare the given conditional law of $X$ given $Z$ to the posterior above. Nonnegativity of conditional divergence gives $d_Z\le e+d_X/2+\mathbb E_Z\log F$. Use $r\mathbb E_Z\log F\le d_Z$ from the norm bound. The tilted law is needed below for simultaneous tests.


## All the overlapping clues

Under the squared law, omit coordinate $i$ and fix $t=Z_{-i}$. Form a probability $\mu_{it}$ on the missing note by summing
$v_x W_{n-1}(t-x_{-i})$ according to $x_i$ and normalizing. This is the input to the last Bayes update, before the squared weighting of the output. Write $h=7 W\mu_{it}$ and $V=\mathbb E_{j\sim U_7}(h_j-1)^2$. The missing output has distribution proportional to $h_j^2$. At that output the common posterior on the note is proportional to $\mu_{it}(a)W(j-a)$. In particular
$$
 \boxed{\sum_i \mathbb E_{Z_{-i}}\frac{V}{1+V}
     \le \frac{g}{\log(1/b_1)}.} \tag{2}
$$
Indeed $F(t,j)$ is a multiple of $h_j$. Thus each averaged fraction equals the squared uniform norm of $F-\mathbb E_i F$ divided by $R$, where $\mathbb E_i$ averages out note $i$. On the Fourier law $|\widehat F(k)|^2/R$ their sum is the expected support size $m$. Replacing the second $A_n$ in the norm proof by the identity shows $\mathbb E b_1^{-m}\le1/R$ since the nonconstant squared multipliers are at most $b_1$. Jensen gives (2).

Since $0\le h_j\le T$, $1+V\le T$. With the unnormalized Fourier sum on probabilities this proves
$$
 \sum_i \mathbb E_{Z_{-i}}\sum_{k=\pm1,\pm2}
     |\widehat\mu_{it}(k)|^2\le\frac{Tg}{b_2^2\log(1/b_1)}.
$$
This is a test of the **four moving components** before using the final clue. It permits the third harmonic. For example $(1+\cos(6\pi a/7))/7$ is nonuniform and invisible to this test.

There is an exact improvement for the ordinary entropy of the hidden word under the tilted law. Put $a=-\log u$ and $m_0=\mathbb E|\{i:X_i\ne Z_i\}|$. The chain rule gives
$$
 H(X\mid Z)=a m_0-d_X+d_Z-e
            =a m_0-g+e+D(P_X\Vert v^2).
$$
For $g=o(n)$, (1) forces $m_0/n\to2u/s$ by the relative entropy chain rule and Pinsker. Consequently the posterior has $(2u/s)\log(1/u)+o(1)$ nats per note. The small missing-output errors do **not** imply independence of posterior notes. Correlations must respect the actual packing at each $z$. In particular two different possible words must take opposite ends of the same three-note window somewhere.

## A sharp false shortcut

One might try to improve the compression bound on each shift separately by charging every nonzero noise step a little extra. Delete residue zero. Put the odd positions of $1,\ldots,6$ on one side and the even positions on the other. Both are separated. The rectangular cross matrix of $K$ has norm exactly one. Together with its transpose it forms the weighted path adjacency with positive eigenvector $\sin(j\pi/7)$ and eigenvalue $2u\cos(\pi/7)=1$. Every contributing entry changes pitch. Tensor powers keep norm one even with every pitch changed. Increasing $u$ breaks the bound already on this path. The two sides are translates, with different optimizing amplitudes. This does not saturate the common observation experiment.

The entropy proof was independently checked, including the improved exponent $28/13$. It uses a spectral square root of this particular stochastic kernel, with numerical multiplier bounds specific to seven. It asserts no uniform loss for the pentagon or its keyed powers, W32.3 or the Haemers graph. Even the pentagon has the corresponding alternating path saturation. These are written arguments, without Lean certification.

## A balance law inside a single observation

Here is a further consequence of retaining both harmonics. Write
$$
 b=B(0)=(1+2u^2)/s,\quad \lambda=1-bs/2,\quad \tau=1-b.
$$
Charge zero for agreement, $\lambda$ for distance one and one for distance two. This score $f$ is exactly $1-bK/B$ wherever $B>0$. Write $N_j$ for the number of positions at distance $j$. For $0<\epsilon\le1$,
$$
 \Pr\big(|N_2+\lambda N_1-n\tau|\ge n\epsilon\big)
 \le 2\exp(g-n\epsilon^2/4). \tag{3}
$$
Indeed for $|t|\le1/2$, the one-letter matrix with entries $B(1+t(f-\tau))$ equals $(1+tb)B-tbK$, including zeros. On a Fourier mode of $W$ with multiplier $w\in[0,1]$, its multiplier is $sw[(1+tb)w-tb]$, bounded in modulus by $sw$. Consequently the expected product of these score factors under the joint pair law is at most $1/R$ by tensorization and $v^t K_n v=1$. Use $\log(1+y)\ge y-y^2$ on $[-1/2,1/2]$ with $t=\pm\epsilon/2$ and apply Markov on each tail.

In particular $\lambda\simeq0.19202147$, $\tau\simeq0.23411318$. Since $N_1+N_2\le n$, typical pairs under $g=o(n)$ have at least $(\tau-\lambda)/(1-\lambda)-o(1)$ of their sites at distance two, over five percent. For each fixed tolerance, some common $z$ carries $\lfloor e^{n\epsilon^2/10}\rfloor$ posterior words obeying (3)'s central interval on **every pair** for all sufficiently large $n$, by a union bound. Take $\epsilon<\tau$ to exclude repetitions.

The score need not be a squared Euclidean distance. In a three-point window the two adjacent lengths would sum to $2\sqrt\lambda<1$. A sphere packing argument that used this embedding would fail. Nor does the balance by itself imply separation at the required rate. Independent ternary samples around a common center with noise law $W$ already have mean score $\tau$, since their difference has law $B/s$ and $\sum_d(B(d)-bK(d))/s=1-b$. Those independent samples allow confusable pairs.
