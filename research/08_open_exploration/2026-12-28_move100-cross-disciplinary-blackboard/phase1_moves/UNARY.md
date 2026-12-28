# Joint encoders must mix almost every ending letter

[Setup](MELODY.md#what-can-be-shared-between-phrases) · [Enumeration](../checks/unary.py) · [Prediction inequality](PREDICTION.md) · [Square theorem](COUPLING.md)

B109 concerns a map from a subset of first strings to the second board coordinates. Here the source consists of **all** board strings and the outputs are physical heptagon letters. We drop B108's assumption that one ending is kept and the other encoded separately. Even preserving a positive fraction of individual ending notes, while letting the rest read everything, costs rate. The proof classifies the functions invisible to the first Fourier test before applying a different argument to them.

## Statement

Let $X$ be uniform on the $49^m$ inputs to a valid joint encoder $F:G^m\to C_7^k$. Powers below are strong. Write
$$\Delta=m\log t+k\log T-m\log49,\qquad t=T^3/7.$$
At the target $k/m\to\log(49/t)/\log T$, we have $\Delta=o(m)$.

There exists a constant $\delta>0$ with the following property. Prescribe $L$ distinct output positions, each predicted by an arbitrary function $f:\mathbb F_7^2\to\mathbb F_7$ of **one** input position. The inputs may repeat. If $L\ge\epsilon m$ for fixed $\epsilon>0$, the probability of making at most $\delta L$ errors is exponentially small at the target. This remains true for a union of $\exp(o(m))$ such prescriptions. Even advice of entropy $o(m)$ choosing the prescription cannot achieve this error level with probability bounded away from zero.

No explicit useful numerical value of $\delta$ is claimed. The argument rules out keeping, permuting or accurately predicting many single letters. It leaves open encoders with genuinely distributed outputs.

## A gain for every single prediction

Use unit vectors with inner product zero for nonconfusable pairs and a unit handle $h$. The score of a symbol is the logarithm of its squared overlap with $h$. On an independent code the product vectors are orthonormal. Bessel and weighted AM–GM give
$$H(P)+\mathbb E_P\sum_{\rm blocks}\text{score}\le0$$
for any law $P$ on that code. The baseline scores for one input and one output are $-\log t$ and $-\log T$, using the constant Fourier handles of the [unit-diagonal kernels](MELODY.md#a-localized-requirement-on-every-joint-encoder).

For every prediction $y=f(x)$ we construct a representation on $G\boxtimes C_7$ with finite scores on all symbols and mean score on the 49 predicted points **strictly above** $-\log(tT)$ for uniform $x$.

First take the product of the baseline representations $v(x,y)$, with handle $h_0$ and constant positive overlap $c=1/\sqrt{tT}$. Put $w=\mathbb E_x v(x,f(x))-ch_0$. If $w\ne0$, the handle proportional to $h_0+\eta w$ gives derivative $2\|w\|^2/c>0$ of mean score at zero. Small positive $\eta$ preserves nonzero overlaps everywhere. This is the tilt behind the earlier prediction inequality.

When $w=0$, let $\omega=\exp(2\pi i/7)$ and write $x=(a,b)$. The input frequencies of positive weight are
$$A=\{(r,s):\max(|s|,|r+s|,|r-s|)\le2\}$$
in circular distance. The physical frequencies are $0,\pm1,\pm2$. Thus for each $\ell=\pm1,\pm2$ the Fourier transform of $\omega^{\ell f}$ vanishes on $A$. By the field automorphism $\omega\mapsto\omega^\ell$, a nonzero frequency $(r,s)$ of $\omega^f$ must have $(\ell r,\ell s)\notin A$ for all four $\ell$. This means exactly
$$\{2,3\}\subseteq\{|s|,|r+s|,|r-s|\}.$$
The constant coefficient vanishes too.

### Exact enumeration of the remaining functions

There are 20 allowed frequencies, all off both axes. Every row and column is a permutation because a sum of seven seventh roots vanishes precisely when all roots occur once. For each row $a$ store the two histograms of $f(a,b)\pm b$ over $b$. For either sign the corresponding sum of roots as a function of $a$ has only frequencies $\pm3$ (the allowed frequencies with $|s|=1$). Therefore each histogram $P_a$ obeys
$$P_{a+2}(j)=P_{a+1}(j-3)+P_{a+1}(j+3)-P_a(j).$$
The recurrence follows first for sums of roots, then for histograms because both sides have total seven and the only rational relation between the seven roots is their sum.

The checker groups all $7!$ rows by the two histograms. Normalize the first row by translating or reflecting $b$ and translating or reflecting the output. These preserve the test. Try every second signature and propagate, discarding absent signatures. Backtrack over the corresponding rows with distinct symbols in each column. For each forbidden frequency check that $f(a,b)-ra-sb$ takes each value seven times. The enumeration has 3669 signatures, 39 first rows, 146 surviving signature paths, 1588 Latin squares tested and 82 passes under this normalization. Ten passes are affine. Each of the other 72 is of the form
$$f(a,b)=\pi(b\pm3a)$$
for a permutation $\pi$. Undoing normalization preserves this classification.

### Why the exceptional functions still lose

In all cases the predicted graph has a fractional clique cover of cost $49/3<tT$. For affine rules the checker finds a triangle through the origin for each allowed slope. Translate it by all 49 inputs with weight $1/3$ per translate.

For the permutation case group points into seven layers by $b\pm3a$. Take two layers with consecutive outputs. After translation they are layers $0,h$ with $h\ne0$. The checker verifies a triangle with one point at zero and two points in layer $h$. Reflection through the midpoint of a displacement between layers swaps the layers and preserves conflicts on this pair. Translate both triangles by all seven shifts preserving the layer label. Each point is covered three times. Taking these families on all seven consecutive pairs with weight $1/6$ per triangle gives the stated cover.

For clarity, a fractional cover with exact coverage one gives unit vectors with coordinates $\sqrt{\text{weight}}$ on incident cliques, zero otherwise. A handle proportional to the square roots of all weights gives squared overlap equal to the reciprocal cost. Give off-graph vertices private orthogonal coordinates with small positive total handle mass. Predicted points retain a strict gain and every score is finite.

## Repeated reads, rare events and shared information

There are finitely many unary functions. Choose one representation for each. The mean predicted gain has a common positive lower bound, the gain on predicted points has bounded absolute value, and each error costs at most a common constant.

For an input read $d\ge2$ times, group the input and those outputs together. Assign distinct orthogonal unit vectors to all tuples. Use squared handle entries $1/49$ times the product of probabilities $1-\lambda$ for a predicted output and $\lambda/6$ for each wrong value. Per predicted output the gain before errors is at least
$$\log T-\tfrac12\log(49/t)+\log(1-\lambda)>0$$
for small fixed $\lambda>0$, since $tT^2>49$. Each error costs $\log(6(1-\lambda)/\lambda)$.

Let $P$ now be any input law and $U$ advice selecting $L$ predictions. Apply the block score inequality conditionally on $U$ using these groups and baseline representations elsewhere. Set $D=m\log49-H_P(X\mid U)$. By subadditivity, the summed expected relative entropies of individual input marginals given $U$ against uniform are at most $D$. For the at most $L$ singly read inputs use Pinsker and Cauchy–Schwarz to replace their marginals by uniform. Thus there are fixed constants $\gamma>0$, $B,C<\infty$ such that
$$\gamma L\le\Delta+D+C\sqrt{LD}+B\,\mathbb E_P[\#\text{errors}].$$
The output is deterministic and the input retained, so the conditional code entropy used here is exactly $H_P(X\mid U)$.

Take $\delta$ so that $B\delta<\gamma/2$. Conditioning uniform inputs on success of a fixed prescription with probability $p>0$ gives $D=\log(1/p)$. For linear $L$ the inequality forces $D=\Omega(L)$ at the target, proving the exponential bound and the union statement. For advice with $H(U)=o(m)$ and success probability bounded below, condition the joint law on success. The input entropy deficit is at most $\log(1/p)$ by data processing, and the conditional advice entropy on success is at most $H(U)/p$. This would give $D=o(m)$, again impossible.

**Design consequence.** At the endpoint there is no positive density of output notes that can be retained as local functions, even if a small shared message selects their roles. The next construction question is whether several inputs can jointly make all the required differences separate. The Fourier test alone misses 72 nonlinear normalized examples already at one input. Any extension must account for their clique geometry.
