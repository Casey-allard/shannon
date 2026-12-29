# All seven frequencies on positive endpoint laws and capacity constructions

[G141](../G141.md#exact-asymptotic-obstruction-to-the-two-pair-price) found a two-pair price with root $2.20566\ldots>w=7/T$ for nonnegative convolution majorants. For genuine positive factors on the endpoint face one can use a different majorant: orthogonality in a **weighted** space. The resulting price is at most $2<w$ even with **six** frequencies allowed. Separately, at the true capacity one can impose a stronger six-frequency test on all amplitudes of a suitably chosen code. These quantifiers matter because the separated triple in G141 excludes an assertion for arbitrary codes.

Write $T=\vartheta(C_7)$, $q=\cos(\pi/7)$, $w=1+1/q$. Use unnormalized transforms on $\mathbb Z_7^n$. Put
$$
 B=\{0,\pm1,\pm2\},\qquad
 \mathcal F_n=\{p\ge0:\ \sum p=1,\ \widehat p=0\text{ on } B^n\setminus\{0\}\}.
$$
This includes all [physical theta diagonals](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md). Choose any $k$ sites $J$ and any prescribed symbol $s_i$ on each of them. Write $N(\xi)=\#\{i\in J:\xi_i=s_i\}$.

## Positive factors

For $p\in\mathcal F_n$ and arbitrary complex $g$ supported on its support put $D_p(g)=\sum_{p_x>0}|g(x)|^2/p_x$. Then
$$
 \sum_{N=0}|\widehat g|^2\le 2^k w^{n-k}D_p(g),\qquad
 \sum_{|N-k/7|\ge\epsilon k}|\widehat g|^2
 \le 2w^n e^{-c_\epsilon k}D_p(g)
 \tag{1}
$$
for every fixed $\epsilon>0$ and some $c_\epsilon>0$. In particular the full two-pair test on $g=hp$, $|h|\le1$, costs at most $2^n$. The same $2^k$ cost applies to a $k$-site marginal with an arbitrary modulation on all other sites by conditioning $h$ on the selected sites. The positive comparison in G141 is therefore strictly more expensive in exponential rate than the inequality it was designed to prove.

**Proof.** Choose separately at each site unit vectors $v_{i,j}$ orthogonal for labels differing by $\pm3$, and unit handles $a_i$. The functions
$$
 x\longmapsto \chi_\xi(x)\bigotimes_i v_{i,\xi_i}
$$
are orthonormal in the vector-valued $L^2(p)$ space. A third-mode difference gives a zero vector inner product. Otherwise distinct characters have zero scalar inner product by the definition of $\mathcal F_n$. Bessel applied to $(g/p)\bigotimes a_i$ bounds
$$
 \sum_\xi |\widehat g(\xi)|^2\prod_i |\langle a_i,v_{i,\xi_i}\rangle|^2\le D_p(g).
$$
On ordinary sites use squared height $1/w$ along the handle and planar angles $2\pi j/7$. Orthogonality holds by $\cos(6\pi/7)=-q$. To omit one symbol, partition the other six into two consecutive triples in natural cyclic order. On either triple give all three labels the handle and the other labels fresh mutually orthogonal directions. Sum over the $2^k$ choices. For $k=n$ this is just partition into orthogonal character families with no auxiliary vectors.

For concentration choose squared heights
$$
 h_j=w^{-1}\exp(t(\mathbf1_{j=s_i}-1/7)+b(t))
$$
at a selected site. Traverse the labels in steps of three. For each consecutive pair $j,l$ choose the planar angle increment
$$
 \arccos\big(-\sqrt{h_jh_l/((1-h_j)(1-h_l))}\big).
$$
The angles start at $6\pi/7$, summing to $6\pi$. The sum has positive derivative in the common shift $b$ at zero and zero derivative in $t$ by centering, since each height occurs twice with equal derivative coefficient. The implicit function theorem therefore gives a smooth $b(0)=b'(0)=0$ preserving the sum for small $t$. This closes the vectors and enforces the required orthogonality. Bessel with either sign of $t$ gives the second inequality by taking $|t|$ small compared with $\epsilon$.

## What this forces on a proposed optimal diagonal

If $H(p)\le n\log T+o(n)$, in particular if [graph entropy](CUT_INFORMATION.md) is sublinear, then $\sum|\widehat p|^2\ge 7^n e^{-H(p)}=w^n e^{-o(n)}$. Thus under normalized squared Fourier mass, all seven counts are within any fixed tolerance of uniform proportions with exponentially small failure on every prescribed linear-size set. This forces **each** of the three pairs to have frequency $(2/7+o(1))n$ in probability. It excludes the low-third-mode scenario left open by the single-pair estimate for these laws. The statement concerns the distribution of a sampled frequency, not the support of every character.

Stronger still, for $S=\{x:p_x\ge T^{-n}e^{-r}\}$ and **every** amplitude $g$ supported on $S$, (1) divided by $7^n\|g\|_2^2$ gives $(2/w)^ke^r$ and $2e^{r-c_\epsilon k}$ respectively. For any such low-entropy sequence one may choose $r=o(n)$ with $p(S)=1-o(1)$ since $p_x\le T^{-n}$ (apply (1)'s underlying Bessel inequality to a point mass with constant heights), then use Markov on $-\log(T^np_X)$. Equivalently the point bound follows from $P^{\otimes n}p=T^{-n}\mathbf1$.

## Real codes at the unknown capacity

There exist separated sets $C_n$ of size $\Theta(C_7)^{n-o(n)}$ for which **all** complex unit amplitudes $g$ on $C_n$ simultaneously obey
$$
 \frac1{7^n}\sum_\xi|\widehat g(\xi)|^2
 \prod_{i=1}^n m_i(\xi_i)\le e^{o(n)}
 \tag{2}
$$
for all nonnegative one-letter weights with mean one and inverse Fourier coefficients of total absolute value at most $w$ (inverse includes $1/7$). The remainder is independent of the weights and amplitudes. This assertion requires no equality assumption and no input from the physical face.

Indeed use [CAUSAL (2)](CAUSAL.md) with zero memory, growing block length $d=o(n)$ tending to infinity and maximum block alphabets. Fixed leftover positions can be padded at unit cost. The resulting bound on sums of products with factors in $[0,1]$ of row sum at most $w$ is $\exp(d\log T+O(\log(n+1)))$. The absolute inverse coefficients of each $m_i$ are such factors, also after arbitrary shifts, since the weights are nonnegative of mean one. The left side of (2) is a quadratic form with product convolution kernel. Every absolute row sum on $C_n$ obeys the bound, as does its operator norm by Hermitian symmetry.

Choose $m_i=7\mathbf1_{j\ne s_i}/6$ on the selected sites, one elsewhere. Each inverse has absolute sum two. Consequently the probability of avoiding the prescribed symbols is at most $(6/7)^k e^{o(n)}$. Using normalized weights proportional to $\exp(t\mathbf1_{j=s_i})$ gives the ordinary Bernoulli upper and lower Chernoff bounds up to $e^{o(n)}$ whenever the one-site inverse meets the price, in particular for both signs near zero. This proves the same concentration as above for all linear-size tests. The conclusion is simultaneous in the tests but the probability bound applies separately to each one.

**Consequence for upper bounds.** One can restrict a universal rate proof to supports obeying (2) without losing capacity. Conversely neither (1) nor (2) implies equality. Positive laws with entropy far above the target can have negligible total spectral mass on the $w^n$ scale. On the pentagon the same vector proof uses the step-two cycle, two pairs covering four labels and $w=\sqrt5>2$. The translated tree proof works there as well. This is consistent with both diagonal and keyed optimal products after re-encoding. No changed multiplicative invariant or Haemers bound is claimed.

## The same code works in every linear basis

The causal proof as stated assumes the test uses the same coordinate order as the encoder. That restriction would miss harmonics of differences or sums across the whole word. In (2) one can **simultaneously** replace $m_i(\xi_i)$ by $m_i((A\xi)_i)$ for every invertible matrix over $\mathbb F_7$, and replace the inverse price $w$ by $s=7/c$ where $c=\Theta(C_7)$. This does not require knowing $c$ to define the allowed code class at the smaller price $w$. No change of basis is applied to the channel.

Indeed the absolute kernel now has the form
$$
 L(y)=\prod_i\lambda_i((A^{-\top}(y-x))_i),\quad
 0\le\lambda_i\le1,\quad\sum_j\lambda_i(j)\le s.
$$
In [CAUSAL (1)](CAUSAL.md) condition on the first $h+1$ message blocks of the added path as well as the previous paths. Its fresh suffix of length $r=d(m-h-1)_+$ is uniform. The transformed word then ranges uniformly over an affine $r$-flat. Choose $r$ pivot coordinates giving a bijection onto the whole field power and drop all other factors. The conditional expectation is at most $(s/7)^r=c^{-r}$. Thus the moment estimate holds with $c$ in place of $T$, using $B\le c^d$. For $n=md+\ell$ pad the $\ell<d$ fixed letters before applying the matrix. The same affine argument is unchanged. There are at most $7^{n^2+n}V^n$ tests after taking row vertices as in CAUSAL, including all $x$, where $V$ bounds the number of vertices for one row. Taking moment $n^2$ gives a simultaneous bound $\exp(d\log c+O(\log(n+1)))$. Symmetry and the row norm argument prove the assertion. The original causal tests can be included in the same union bound.

For instance normalize $m(0)=s$, $m(j)=(7-s)/6$ for $j\ne0$. Its inverse is one at zero and $(s-1)/6$ elsewhere. Hence for every affine codimension-$k$ flat $F$, normalized Fourier mass on $F$ is at most $s^{-k}e^{o(n)}$ by completing its equations to a basis and shifting weights. This also implies that **every affine dimension-$k$ flat in word space contains at most $c^k e^{o(n)}$ codewords**. Take a unit constant amplitude on the intersection of size $M>0$ and use its direction's annihilator in frequency space, which has mass $M/7^k$. Conversely the latter count controls single flat tests by Cauchy on cosets. For a point in frequency space the bound is exponentially sharp by uniform amplitudes on the entire code. The avoidance and Chernoff conclusions above now apply to any independent list of linear forms, including successive differences along a path. Redundant equations cannot be counted twice.

Thus a proof excluding such a family at $T$ would disprove equality. The ordinary iid frequency law passes every one of these tests. The missing restriction is on what spectra **all amplitudes on the same separated support** can jointly realize.
