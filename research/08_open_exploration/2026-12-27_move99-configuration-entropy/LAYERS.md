# Recovering all fixed numbers of distance-three positions

This strengthens [LOCALIZED, case B](LOCALIZED.md). The zeros at gap three prevent a direct reciprocal estimate. Instead group pairs by **all** their three positions before sampling a block. The same genuine code, weights and tilt are used throughout. The moment calculation concerns physical differences of nonlinear codewords, without a syndrome assumption.

## The missing positions

Write $H(x,y)$ for the set of threes and $j$ for the number of twos. For each fixed $d\ge0$ use the finite measure
$$
 \sigma_d(x,y)=
 \frac{\mathbf1_{\{|H(x,y)|=d\}}f_x f_y}
      {\lambda\binom nd}\prod_{r\notin H(x,y)} B_{x_r y_r}.
$$
Thus $\sigma_0=\nu$. For **any** prescribed set of $d$ positions, replacing the factors there by $J$ costs at most $(7/(w-2z))^d$ relative to $\lambda$ in the quadratic form. Indeed $J\preceq (7/(w-2z))B$ by the constant eigenvalue and positivity. Summing over choices gives
$$
 \|\sigma_d\|_1\le (7/(w-2z))^d .
$$
This bound holds even for growing $d$.

For fixed $d$, replacing the designated positions by $J/T$ and the others by $L_p$ gives
$\int e^{c z i}\,d\sigma_d\le T^d/\lambda$
for a fixed sufficiently small $c>0$, by the comparison in LOCALIZED. Thus $\int(i/n)\,d\sigma_d=o(1)$ by splitting at any fixed positive fraction and then letting that fraction decrease. Using $L_{2p}$ on the other positions instead gives $\int 2^j\,d\sigma_d\le e^{O(k)}T^d/\lambda$. Every fixed moment of $j/k$ is bounded.

Let $S$ have fixed size $r$. In the expected mass of $h_{S,x}$ on prefixes with a neighbor, a pair with $d$ threes can contribute only if all of them are in $S$. The probability of this is $\binom rd/\binom nd$, canceling the denominator in $\sigma_d$ up to $\binom rd$. On the remaining $r-d$ positions sample from the other $n-d$ axes. The reciprocal argument in [RESET](RESET.md) now applies with no zeros. For $d<r$ the contribution is bounded by
$$
 C_r\int (i/n)(1+j/k)^{r-d-1}\,d\sigma_d=o(1)
$$
by Cauchy–Schwarz. At $d=r$ there is no neighbor. The translation estimate and five-column inverse therefore give the **whole conditional law** (1) of RESET in mean square for every fixed $r$, also for the kernel in LOCALIZED.

## Counts and perturbations

Sum the conditional law over prefixes with a three of either sign at each of $d$ specified positions of a uniform ordered sample. This gives
$$
 \|\sigma_d\|_1\longrightarrow (2 R_{03})^d.
$$
Prescribing exactly $h$ plus signs gives $\binom dh R_{03}^d$ in the limit. Prescribe additionally one or two signed twos on distinct new positions, restoring factors $pt$ at them. For the count $N$ of either fixed sign of two, the mean conditional prefix sum with these extra prescriptions, multiplied by $(pt)^m$, is exactly
$$
 \int\frac{(N)_m}{(n-d)_m}\,d\sigma_d,\qquad m=1,2,
$$
when summing over either sign at each three. This follows by counting ordered samples and $(n)_d=d!\binom nd$. Its ratio to $(pt)^m$ tends to $(2R_{03})^d R_{02}^m$. Consequently $N/k\to tR_{02}$ in mean square under each normalized layer, since $k\to\infty$.

There is a useful summable formulation. For the distance-three adjacency $A_3$ and any fixed real $v$,
$$
 \frac{f^\top(B+v A_3/n)^{\otimes n}f}{\lambda}
 =\sum_{d=0}^n\binom nd(v/n)^d\|\sigma_d\|_1
 \longrightarrow e^{2v R_{03}}.
$$
The uniform bound on the layer mass supplies an exponential-series majorant on bounded intervals. For $v>0$, normalizing the perturbed pair weights gives a Poisson limit for the number of threes, of mean $2vR_{03}$. This tests a fixed vector as the kernel changes. It does not optimize anew for each $v$.

## The locations of the twos retain their leading entropy even given the start

Under $\nu$ let $D$ denote the set of twos and $\pi=f^2$. Put $\mu=2tR_{02}=1-a>0$. For **each** fixed subset $E$ of size $j$ let $P_E(x)=\Pr(D=E\mid X=x)$. We have
$$
 \mathbb E_\pi P_E(X)^2\le \left(pt\,7/(w-2z)\right)^{2j}.
$$
Indeed the nonnegative matrix retaining exactly these pairs from $F[C,C]$ is entrywise dominated by the restriction with $ptJ$ on $E$ and $B$ elsewhere. By the same PSD comparison its operator norm is at most $\lambda(pt\,7/(w-2z))^j$, using absolute values for test vectors. Apply it to $f$ and divide by $\lambda$.

Now $|D|/k\to\mu$ in mean square. For any $0<\epsilon<\mu$ put $b=\exp(-(\mu-\epsilon)k\log(n/k))$. The probability that $P_D(X)>b$ and $||D|/k-\mu|\le\epsilon/2$ is bounded by
$$
 b^{-1}\sum_{|j/k-\mu|\le\epsilon/2}
 \binom nj (pt\,7/(w-2z))^{2j}=o(1)
$$
using $\binom nj\le(en/j)^j$ and $p=k/n$. Therefore
$$
 H(D\mid X)=(\mu+o(1))k\log(n/k).
$$
The lower bound uses the typical surprisal just obtained, and the upper bound is $n$ times binary entropy at $\mathbb E|D|/n$ by subadditivity and concavity. With $\pi$ probability tending to one, starts have at least $\exp((\mu-o(1))k\log(n/k))$ **distinct supports** of twos leading to partners with no threes, $i=o(n)$ and $j=(\mu+o(1))k$. Indeed these conditions together with the surprisal bound have joint probability tending to one for tolerances decreasing sufficiently slowly. Almost every start gives them conditional probability at least one half. A single support has conditional probability at most $b$ there.

This last assertion concerns Perron mass, not the fraction by cardinality. High leading entropy alone allows a sparse subset of all supports and does not guarantee a prescribed support or extract independent words by deleting the corresponding coordinates.

## Avoidance of adaptive small sets

The same bound on the conditional second moment holds for the event $E\subseteq D$, by exactly the same entrywise domination. For any set $U(X)$ of at most $m$ positions chosen using the start, and any $r\ge1$, it follows that
$$
 \Pr(|U(X)\cap D|\ge r)
 \le \sqrt{\binom mr\binom nr}\,(pt\,7/(w-2z))^r .
$$
Indeed sum over $r$-sets the probability they are in both sets, and apply Cauchy–Schwarz jointly over the start and the index set. This permits extra randomness in choosing $U$ independent of the endpoint given the start. At $m=o(n)$ and $r=\lceil\epsilon k\rceil$ the right side is at most $(C_\epsilon\sqrt{m/n})^r$.

Draw a fixed number of partners independently conditional on one start. Each differs from it in $o(n)$ positions with high probability. Apply the last estimate with the positions changed by the other partners (truncate their union at a deterministic $m=o(n)$ losing vanishing probability). Each partner has $(\mu+o(1))k$ twos where **all other partners agree with the start**. For two partners any mutual gap three needs a two against the start and a change by the other partner, so there are $o(k)$ mutual threes. The number of mutual twos is at least $(2\mu-o(1))k$ and may be larger due to opposite ones. This is a joint statement about actual labels. It does not license splicing them into further labels.
