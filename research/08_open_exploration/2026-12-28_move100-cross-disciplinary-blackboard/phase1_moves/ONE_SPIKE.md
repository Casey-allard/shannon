# One signed vector passes the mixed harmonic test

The [G138 obstruction](../G138.md#adjudication) concerns pure third modes. [Harmonic escape](HARMONIC_ESCAPE.md) even allows sparse exceptions. The missing assumption in extending these to all imitations is that their energy remains concentrated on a small set of frequencies. Use the [Stage 26 first-nonzero construction](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md#constructing-every-surviving-direction) in reverse order. Its square root can be put into **one** active cell. This changes how close the signed word weights can be to probabilities.

For any $k=o(n)$ there are real vectors $f$ of total mass one with all of these properties simultaneously. Write $R(h)=\sum_x f(x)f(x+h)$, $T=\vartheta(C_7)$, $w=7/T$.

1. $R$ is a probability, zero at every nonzero confusable displacement and $R(0)=T^{-n}e^{o(n)}$.
2. The total negative mass tends to zero faster than every inverse polynomial. Every adaptive sequence of at most $k$ affine field queries has a genuine transcript law.
3. The [last harmonic](LAST_NOTE.md) cost $D$ and [three-energy](THREE_ENERGIES.md) cost $T^n E_S$ are bounded. For the floored type, $T^n J=\Omega(1/n)$.
4. After uniform global translation the pair matrix $A=\mathbb E f_v f_v^\top$ is doubly nonnegative. For every fixed $\delta>0$, **every** orthogonal projector of rank at most $7^n e^{-\delta n}$ captures only $e^{-\Omega_\delta(n)}$ of its trace. In particular the specific near-band trace bounds of Harmonic escape hold for large $n$.
5. Clipping all negative entries and normalizing gives inverse collision rate at most $7/3+o(1)$ per letter. This particular repair loses even to the three-letter one-use code.

## The suffix square root

Use the unnormalized transform $\widehat g(\xi)=\sum_y g(y)e^{-2\pi i \xi\cdot y/7}$. On $b$ suffix letters, sample $h$ from $b_0(s)=(1+2u\cos(6\pi s/7))/7$ independently until the first nonzero letter, then uniformly and independently. Call its law $r$. It has $r(0)=T^{-b}$ and the first nonzero letter must separate. At a nonzero frequency with last active site $j$,
$$
 \widehat r(\xi)=T^{-(j-1)}u\,\mathbf1_{\xi_j=\pm3}.
$$
Earlier nonzero draws erase that frequency. Let $U$ denote uniform mass. The centered real vector
$$
 g(y)=\sum_{j=1}^b \sqrt{u}\,T^{-(j-1)/2}
 \mathbf1_{y_{<j}=0}\,\frac{2\cos(6\pi y_j/7)}7\,7^{-(b-j)}
$$
has $\widehat g(0)=0$, $\widehat g(\xi)=\sqrt{\widehat r(\xi)}$ elsewhere. Thus its autocorrelation is $r-U$ and $\|g\|_1\le 2\sqrt u/(1-T^{-1/2})$. The bounded absolute mass uses common phases and the order.

## One activation for both guarded copies

Take $k+\log n=o(m)$, $m=o(n)$ divisible by five, $b=n-1-m$. Use the [triangular prefix](../G138.md#global-linear-probes-still-miss-the-defect) of size $L=367^{m/5}$ with bounded $D$ and normalized $S$ cost. Prepend 0 and 2 to copies of the prefix, translating the second prefix by a common vector chosen below. The $N=2L$ cells form a separated set. Give each cell mass $1/N$ and suffix law $U$, except in one fixed cell where the signed suffix is $U+\sqrt N g$.

The change in absolute norm is $O(N^{-1/2})$. For any transcript, condition first on the guard. Row reduction leaves some prefix equations and $q\le k$ independent suffix equations. Every nonempty compatible prefix fiber has size at least $L/367^{6k}$ by the polynomial argument in G138. Before perturbation its transcript mass within that guard (including the guard probability) is at least $L7^{-k}/(N367^{6k})$. This dominates the entire perturbation. Empty fibers stay empty.

For any two distinct cells the suffix cross-correlation is uniform since at least one is uniform. For identical cells, **summed over the cells**, the suffix contribution is $N^{-2}(NU+N(r-U))=r/N$. Hence $R$ has property 1 pointwise, without averaging signs. Since every nonconstant mode of $r$ has a third harmonic, each partial suffix product of $TQ$ and the full normalized $TS$ product have expectation one under $r$ as under $U$ (the factors here are the displacement rows). Thus the costs reduce to the guarded prefix costs, bounded by convexity as in Last note. Averaging over translations of the second prefix makes cross-guard displacements uniform after the guard. Choosing at least the mean gives $T^n J\ge(Tt/2)\pi_n$ with the notation of Last note, since within-guard contributions are nonnegative.

For the clipping test the $N-1$ ordinary cells keep uniform suffixes and the normalization factor is $1+O(N^{-1/2})$. Their equal-cell pairs alone contribute at least $(1-o(1))(3/7)^b/N$ to closed collision. Also the translated moment has no representation by genuine probability squares. Condition on equality of guard and prefix, which reweights the hypothetical mixture by squared cell masses. On the first suffix site its probability of confusability would be at least $1/3$, whereas $r$ gives $1/T$.

## Almost full spectral dimension

Translation gives $A_{xy}=7^{-n}R(y-x)$ with eigenvalues $7^{-n}\widehat R(\xi)$. After normalizing by the trace, at nonzero suffix frequency the prefix including guard is uniform in frequency and the suffix has mass $\widehat r(\xi_{\rm suf})/w^b$ per frequency. At zero suffix frequency the total normalized mass is $w^{-b}$ by Fourier inversion on the prefix. For each suffix trailing zero the total remaining mass shrinks by $1/w$, since $\sum_{\xi:\,\mathrm{last}\le j}\widehat r(\xi)=w^j$ including zero.

Consequently, excluding suffixes with at least $s$ trailing zeros, each normalized eigenvalue is at most $7^{-n}T^s$. For every projector of rank $D_0$ and $1\le s\le b$,
$$
 \operatorname{tr}(\Pi A)/\operatorname{tr}A\le w^{-s}+D_0\,7^{-n}T^s .
$$
Use the diagonal of the projector in the Fourier basis, bounded by one with sum $D_0$. Choose $s$ proportional to $n$ with a sufficiently small coefficient. For the near-band test, the rank is at most $1000^{n/1000}(3+.004)^n<3.1^n$ by counting the four exceptional choices. Even $s=\lfloor n/4\rfloor$ gives decay faster than $1.001^{-n}$, including after the $e^{o(n)}$ trace normalization. An unaveraged arbitrary projector could select $f$ itself. Fourier projections commute with translations and give the same energy before averaging.

## How much negativity would suffice for a real code?

For arbitrary real mass-one $f=p-q$ with disjoint positive and negative parts, write $\eta=\sum q$, $a^2=E_C(p)$ and $e=E_C(f)\ge0$. Any closed neighborhood is partitioned into $2^n$ cliques by using offsets $\{-1,0\}$ and $\{1\}$ at each site. Their squared masses sum to at most $a^2$, so $p^\top C^{\otimes n}q\le 2^{n/2}\eta a$. Therefore
$$
 a\le 2^{n/2}\eta+\sqrt{2^n\eta^2+e},
 \qquad A_n\ge (1+\eta)^2/a^2 .
$$
The latter is ordinary collision extraction. Thus $\eta\le (2T)^{-n/2}e^{o(n)}$ would suffice at $e=T^{-n}e^{o(n)}$. The construction shows why qualitative vanishing, even with affine checks and broad spectral spread, cannot justify that clipping step. No necessity of this particular exponential threshold is claimed. The pentagon already admits positive optimal products. The argument assigns no new spectral point or bound on Haemers' graph or the W32.3 complement.

## A rate ceiling for every phase choice in this ordered support

The explicit clipping failure above used one particular square root. Here **all phases** are allowed. Let $f$ be real, total mass one, negative mass $o(1)$, with any first $o(n)$ positions unrestricted. Suppose every nonzero Fourier coefficient involving the remaining positions has last active frequency $\pm3$ in that order. This includes arbitrary phases with the autocorrelation above, since Fourier magnitudes squared equal $\widehat R$. If $p=f_+/\|f_+\|_1$, then
$$
 \limsup E_C(p)^{-1/n}\le T u^{7/100}<3.184.
$$
This is below the certified lower bound. A change of phases preserving this ordered support cannot make near-positive clipping competitive.

Indeed $\|p-f\|_1=o(1)$. At each suffix time, form the marginal through that site and fix all earlier letters. The resulting signed slice of $f$ has only modes $0,\pm3$, by taking the later frequencies zero. The sum of absolute marginal errors over histories is $o(1)$ uniformly in time. Equivalently, under $p$ the expected distance of its conditional probability vector to the linear band is $o(1)$: use the signed slice divided by the positive history probability as approximant. By compactness, continuity and [G138's one-site estimate](../G138.md#adjudication), the mean conditional entropy is at least $-\log\kappa-o(1)$, $\kappa=(1+2u^2)/7$. In detail, outside a vanishing probability of histories the distance is at most the square root of the error bound. Every limit of such probability vectors lies in the band, where squared norm is at most $\kappa$. The entropy chain rule gives $H(p)\ge -n\log\kappa-o(n)$.

Use the [optimizing $P$ coupling](../G140.md#adjudication), and let $x$ be its expected fraction of changes. With binary entropy $h$,
$$
 -\log(T\kappa)-o(1)\le g_P/n\le h(x)+x\log(2u).
$$
The right side increases through $.07$ and is strictly below $-\log(T\kappa)$ there. Hence eventually $x>.07$. Apply $g_C-g_P\ge nx\log(1/u)$ and $n\log T+\log E_C\ge G\ge g_C-g_P$ from [Soft cuts](SOFT_CUTS.md). The [checker](../checks/spike.py) compares the constants by integer powers.

More generally, the same conclusion holds for any genuine law with mean conditional distance to that band tending to zero over the sites and histories. A small number of unrestricted sites in arbitrary positions is harmless. This pinpoints a restriction specific to the last active mode, even when the normalized spectrum has near-full dimension.
