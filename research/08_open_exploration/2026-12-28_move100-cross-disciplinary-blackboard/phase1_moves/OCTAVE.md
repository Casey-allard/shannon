# How much rate is lost when only the octave survives?

[G100](../G100.md#adjudication) · [Wave representation](WAVES.md) · [G99 mask budget](../G99.md#joint-wave-budget)

A constant loss on a single set of notes cannot by itself give an exponential loss. Gemini proposed averaging over all sets of separating positions. Codex's strengthening below compares exponential rates by a fixed factor even after optimizing the weights on all words. The proof uses six moments of a single rotating plane.

## Statement

Write $q=\cos(\pi/7)$, $u=1/(2q)$, $T=7q/(1+q)$. Let $K$ be the circulant with values $K(0)=1,K(\pm1)=u$ and zero elsewhere. Put
$$
 J(d)=\tfrac12(K(d-3)+K(d+3)),\qquad L=(qK+J)/(1+q).
$$
Let $P$ be any probability vector on a separated length-$n$ code $C$, extended by zero. Put $s=\sum_x P(x)^2$ and $D=\log(T^n s)$. Then
$$
 \boxed{e^{-D}\le \frac{P^T L^{\otimes n}P}{s}\le e^{-D/18}.}
$$
In particular, writing $M=|C|$ and $R(C)$ for the largest eigenvalue of the principal submatrix of $L^{\otimes n}$ indexed by $C$,
$$
 \frac{M}{T^n}\le R(C)\le\left(\frac{M}{T^n}\right)^{1/18}.
$$
Use uniform weights for the lower bound. For the upper take a nonnegative maximizing eigenvector (absolute values can only increase the quadratic form) and use $s\ge1/M$ after normalization. Thus a uniform exponential bound $R(C)\le r^n$ with $r<1$ would give $\Theta(C_7)\le Tr$. Conversely $\Theta(C_7)<T$ would give such an $r$. The comparison supplies no $r<1$ by itself.

## Which pairs contribute?

$J$ is zero at zero and both neighbors. Its values at distances two and three are $u/2$ and $(1+u)/2$. Pick each coordinate independently with probability $1/(1+q)$ and multiply $J$ at selected coordinates and $K$ elsewhere. Exactly those pairs whose separating positions equal the selected set have positive weight. The expectation is $L^{\otimes n}$. For the empty selection the restriction to $C$ is the identity, since $C$ is separated.

## Fourier reduction

Use $\widehat P(k)=\sum_x P(x)e^{2\pi i k\cdot x/7}$. For functions on the torus use uniform probability for norms and Fourier coefficients. In the expansion of $TK(d)$ the coefficients at $0,\pm1,\pm2,\pm3$ are respectively
$$
 1,\quad b_1=2q-1,\quad b_2=1-b_1^2,\quad 0.
$$
This follows by expanding $K$ and reducing by $8q^3-4q^2-4q+1=0$. Passing to $TL$ multiplies the coefficients by $(q+\cos(6\pi k/7))/(1+q)$, leaving $1,0,b_1 b_2,0$.

Write $Z(t)=\sum_{k\in\{0,\pm2\}^n}|\widehat P(k)|^2 t^{|\mathrm{supp}(k)|}$. The desired quotient equals $e^{-D} Z(b_1 b_2)$. The constant term gives the lower bound. For the upper,
$$
 Z(b_2)\le T^n P^T K^{\otimes n}P=T^n s=e^D.
$$
The inequality discards terms involving the fundamental. The equality uses actual zero error. For the nonnegative function $F=T^n K^{\otimes n}P$, the mean is one and $\|F\|_2^2\le e^D$ by Parseval since squaring the Fourier multipliers only reduces them.

## Six moments and a linear comparison

Let $A$ retain constants, multiply the real octave plane by $1/\sqrt5$ and kill all other frequencies. On one letter $\|Af\|_6\le\|f\|_2$ for real $f$. Indeed write the retained terms before damping as $a+Y$, with $Y$ a centered sinusoid of variance $v$. Through degree six its moments equal the continuous circle moments since $2j$ is never a multiple of seven for $1\le j\le6$. Its odd moments vanish and the fourth and sixth moments are $3v^2/2$ and $5v^3/2$. Therefore
$$
 \mathbb E(a+Y/\sqrt5)^6=a^6+3a^4v+\tfrac9{10}a^2v^2+\tfrac1{50}v^3\le(a^2+v)^3.
$$
This bound tensorizes. For two blocks apply the second block estimate pointwise after the first, interchange the outer $L^6$ and inner $L^2$ norms by Minkowski, and apply the first block estimate. Induct and dualize using self-adjointness to get $\|A^{\otimes n}F\|_2\le\|F\|_{6/5}$. Interpolation gives
$$
 Z(b_2^2/5)=\|A^{\otimes n}F\|_2^2
 \le\|F\|_1^{4/3}\|F\|_2^{2/3}\le e^{D/3}.
$$
The polynomial for $q$ gives $0.90096<q<0.90098$ by signs and monotonicity on $[0.9,1]$. At the upper endpoint $x=2(0.90098)-1$ one has $5x^{12}+x^2<1$, hence $5b_1^{12}<b_2$. Thus $b_1 b_2\le (b_2^2/5)^{1/12} b_2^{11/12}$. Monotonicity and Hölder give $Z(b_1 b_2)\le e^{17D/18}$, as required.

The argument uses the heptagon spectral zeros and absence of aliasing through degree six. Those hypotheses do not transfer to the pentagon, including keyed powers, or to W32.3 and the Haemers graph. For a singleton the quotient is $(T/7)^n$. Products of codes give Kronecker products of the restricted matrices. Neither check supplies a contraction for a general code with correlated positions.
