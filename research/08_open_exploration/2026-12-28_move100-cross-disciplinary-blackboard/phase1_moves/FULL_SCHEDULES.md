# Full binary schedules and an arithmetic obstruction

[Distinct domains](FOREST_MASKS.md) allowed us to choose a subfamily. [G168](../G168.md#adjudication) exposed a problem with sampling that forgets the domains. We now require coverage of **every** input and price the partition explicitly. [Phase price](PHASE_PRICE.md) used global addition in the seven-letter group. Here the labels and the partition can be nonlinear. We use divisibility in the **input** bits, including after arbitrary parity queries.

## The exact problem with no discarded schedules

Let $c=\Theta(C_7), T=\vartheta(C_7)$, $m_i=\lfloor i\log_2 T\rfloor$, $m_0=0$. Site i has $2^{m_i-m_{i-1}}$ possible slots, two or four. Parse every string of $m_n$ bits into its n successive addresses $x_i$, one slot per site. Write $N=2^{m_n}$. For every schedule x choose a tag and letters $f_i(x)\in\mathbb Z_7$. Require two different schedules with the same tag to have some site i with
$$
 x_i=y_i,\qquad f_i(x)-f_i(y)\in\{\pm2,\pm3\}.
$$
Only common slots can separate. Write $r_n$ for the minimum number of tags. This is a partition cost. No extra side channel is assumed.

**Exact rate, including a restricted encoder.**
$$
 \lim_{n\to\infty} n^{-1}\log r_n=\log(T/c).
$$
Indeed each tag gives an ordinary separated length-n code by forgetting addresses, so $r_n\ge N/A_n$. Conversely take successive complete blocks of b sites and an incomplete tail. Each complete block has fewer than $2T^b$ possible address strings, by subtracting the two floors. Partition these strings into ordered bins of size at most $A_b$. Store the first block and tail addresses in the tag, plus the bin indices of all later complete blocks. On each complete block except the last emit the ordinary b-codeword indexing the **position in its bin of the next block's address string**. Fill unused labels arbitrarily. For equal tags, the first differing block has different indices in one bin and the entire preceding block has the same addresses. It witnesses separation. For $n\ge b$,
$$
 r_n\le 4T^{2b}\left\lceil 2T^b/A_b\right\rceil^{\lfloor n/b\rfloor-1}.
$$
Take n to infinity then b to infinity. Equivalently choose any $b\to\infty$ with $b=o(n)$. This also works with labels independent of their own address and reading only a sublinear number of subsequent bits, as slowly growing as desired. It uses optimal block codes as inputs. The converse via the largest tag is constructive given any labeling.

## Uniformity conditional on each slot

Use natural logs. Let X be uniform on the entire binary cube. Write $p_{ia}$ for the law of $f_i(X)$ conditional on $X_i=a$, u for the uniform law on seven letters, and r for the number of tags in any solution. Then
$$
 \boxed{\log r+n\log T-\log N\ \ge\
 \frac1{2704}\sum_i\mathbb E_{a=X_i}\|p_{ia}-u\|_2^2.} \tag{1}
$$
The extra term on the left is less than $\log 2$. We can even condition the laws on the tag as well and average over tag and slot. This stronger version follows by the same proof with representations chosen separately per tag.

Here are constants for the [diagonal perturbation](../../2026-12-27_move99-configuration-entropy/JOINTTYPE.md#step-1-uniform-marginals-with-exponential-errors). Put $P=I+A/(2\cos(\pi/7))$ for cycle adjacency A and J the all-ones matrix. $P-J/T$ vanishes on modes $V=\{0,\pm3\}$ and has eigenvalues greater than $1/2$ on the rest. For a given p set $d=u-p$, $D=\|d\|_2\le1$. Choose a symmetric matrix L with diagonal d, adjacent entries $b_j=L_{j,j+1}$, zero elsewhere and zero compression to V. For normalized Fourier coefficients and $\omega=\exp(2\pi i/7)$ take
$$
 \widehat b(3)=-\widehat d(3)/(1+\omega^{-3}),\qquad
 \widehat b(6)=-\widehat d(6)/(2\omega^{-3}),
$$
with conjugate opposite values and zeros elsewhere. The matrix element at modes r,s is $\widehat d(r-s)+(\omega^s+\omega^{-r})\widehat b(r-s)$. This verifies the compression. Since $|1+\omega^{-3}|>2/5$ and $|\widehat d|\le D$, $|b_j|\le6D$ and $\|L\|\le13D$.

Take $z=1/1352$. On $V^\perp$ the perturbed lower block still exceeds $I/4$. The off-diagonal block has norm at most $13zD$. The Schur complement thus gives
$$
 G=P+zL+676z^2D^2 I\succeq J/T .
$$
Realize G by vectors with common handle component $1/\sqrt T$ and residual Gram $G-J/T$. Normalizing gives orthogonality at separating gaps and squared handle scores $1/(TG_{jj})$. The mean log gain over $1/T$ is at least
$$
 -\sum_j p_j\log G_{jj}\ge -\sum_j p_j(G_{jj}-1)
 =(z-676z^2)D^2=D^2/2704 .
$$
At each site put all slot representations along the same handle, with separate residual spaces. Tensor along each schedule. Within a tag at least one factor vanishes in the inner product of each distinct pair. Bessel bounds the sum of squared scores by one per tag. Averaging log scores over all schedules and using Jensen proves (1).

## What fast binary computations cannot do

Fix i and an address a. On its fiber the remaining bits are independent and fair. Suppose just **one** of the seven indicator functions for the emitted letter has real multilinear degree at most k in some invertible affine binary basis of these remaining bits. Then its mean is a multiple of $2^{-k}$. Indeed the multilinear coefficients of a Boolean function are integers by inclusion-exclusion at cube vertices, and a monomial on j bits has mean $2^{-j}$. Therefore this probability misses $1/7$ by at least $1/(7\cdot2^k)$.

This conclusion about the mean also holds for an adaptive decision tree asking up to k parities of arbitrary bit sets. Each terminal event is an affine subspace of codimension at most k or empty. No degree preservation under XOR substitution is required. Alternatively approximate a letter indicator by either type of test with conditional error $\epsilon_{ia}$. For a chosen test at each slot equation (1) implies
$$
 \log r+\log2\ \ge\ \frac1{2704}\sum_i\mathbb E_{a=X_i}
 \left(\frac{2^{-k_{ia}}}{7}-\epsilon_{ia}\right)_+^2 . \tag{2}
$$
If a single common advice variable with L possible values is available to every test, the same conclusion with zero error for exact predictions need not follow by conditioning on advice, since that destroys the fair-bit premise. The unconditional test can instead include the cost of computing the advice.

At theta rate almost all site-slot choices must escape every fixed depth even for one letter's indicator. At a common exact depth k on a fraction $\alpha$ of site-slot mass, $r\ge\frac12\exp(\alpha n/(132496\cdot4^k))$. Thus polynomially many tags on a fixed positive fraction require $k\ge\frac12\log_2(n/\log n)-O(1)$. Here polynomially many tags is an extra assumption. A single parity may use all input bits, while a single arbitrary lookup of an entire string is outside the bound. The restriction concerns the functions computed, not the hardware.

**Limit of this approach.** Use two halves of the sites. Emit the other half's integer modulo seven on every site of a half. It has exponentially small marginal error and only 49 possible output strings, hence requires at least $N/49$ tags. This control shows the need for joint tests.

## Conditional harmonics without paying to reveal the addresses

The [fixed equations](FLOCK.md) used one right side on the whole code. Here both the tested equation and its likely residue can depend on the *joint* local address. Individual letters may each require the full schedule to evaluate.

For any set I of b sites, choose for each local address tuple a a vector $k(a)\in\{\pm1,\pm2\}^I$. Define
$$
 m_a=\mathbb E[\omega^{k(a)\cdot f_I(X)}\mid X_I=a],
 \qquad L_I=\mathbb E|m_{X_I}|^2 .
$$
For any disjoint collection of such sets,
$$
 \boxed{\log r+\log 2\ \ge\ \sum_I\frac{L_I}{2+16^{|I|}}.} \tag{3}
$$

To prove it, realize the physical rays by their Fourier coordinates. Their constant component is $T^{-1/2}h$. At a site create separate orthogonal copies of the four moving modes for each address, with one shared constant direction. Within each slot the component of mode j is $T^{-1/2}\sqrt{\gamma_j}\omega^{j f_i}$, with
$\gamma_j=(1+\cos(2\pi j/7)/\cos(\pi/7))/(1+1/\cos(\pi/7))>1/4$ for $j=\pm1,\pm2$. This Gram is exactly P within a slot. On the product over I pick the basis vector $e_a$ having slots a and modes $k(a)$. Since no selected frequency is zero these are mutually orthogonal and read only the designated address tuple.

With the conjugate-linear first argument convention put
$$
 g=\sum_a m_a e_a/\sqrt{\prod_i\gamma_{k_i(a)}},\qquad
 \|g\|^2\le 16^b L_I .
$$
Indeed there are at most $4^b$ equiprobable address tuples and each inverse product of weights is at most $4^b$.
The normalized handle along $h^{\otimes b}+t g$ gives a squared score relative to baseline of
$$
 \frac{|1+t\overline{m_a}\omega^{k(a)\cdot f_I}|^2}{1+t^2\|g\|^2}.
$$
For $|w|\le1/2$, $\log|1+w|\ge\Re w-|w|^2$ by the power series. Taking $t=1/(2+16^b)$ gives mean log gain at least $(2t-2t^2-16^bt^2)L_I=t L_I$. Tensor the tilted handles on disjoint blocks and use Bessel as before.

In particular if the chosen modular sum, conditional on a, has probabilities with denominator dividing $2^h$, then $|m_a|^2\ge 2^{-6h}$. Indeed $2^h m_a$ is a nonzero algebraic integer since seven cannot divide $2^h$ and the seventh cyclotomic polynomial is the only rational relation up to scale. Its norm has absolute value at least one, with four conjugates bounded by $2^h$ besides the conjugate pair of interest. This covers a sum evaluated by h adaptive parity queries even if the individual summands are complex functions of the input. Constant differences on pairs in the two-half example give $L_I=1$.

The precise remaining question is whether many disjoint conditional biases can always be forced. They cannot be inferred from the denominator of the entire schedule, which is exponential. The [three-code count](SCHEDULE_COUNT.md) gives an injective counterexample to sufficiency even for many growing blocks.

## A joint test with no degree premise

For any set I of sites and any fixed schedule restricted there, the symbols on I carry information about the remaining bits. Let $Y_I$ be **any** deterministic summary of the letters on I whose inverse images consist of pairwise confusable I-words. It may also use the input addresses in I, with the same condition on each address fiber. Given the tag, $X_I$ and $Y_I$, no two surviving schedules can separate inside I. Thus there are at most $A_{n-|I|}$ survivors. Even without fixing addresses, if the summary groups schedules with no possible separation on I the same conclusion holds. In particular for an ordinary clique-valued grouping of the I-words,
$$
 H(Y_I)\ge \log N-\log r-(n-|I|)\log T.
$$
This rejects the two-half control already for half the sites. More generally, the conditional version of (1) can be used on the surviving positions with arbitrary input law: for each summary fiber use entropy in place of log cardinality in Jensen's inequality. For a summary preventing separation on I without fixing addresses, this gives
$$
 \frac1{2704}\sum_{i\notin I}\mathbb E\|
 \mathcal L(f_i\mid X_i,Y_I)-u\|_2^2
 \le \log r+n\log T-\log N+H(Y_I)-|I|\log T.
$$
This accounts for excess summary entropy before using predictions on other sites. It has no automatic strict margin for arbitrary labels.

The proof of (1) is heptagon-specific. For the pentagon one can instead schedule five possible slots every second site and a singleton on the others. Encode each next five-way choice by the separated diagonal pair $(j,2j)$ and store the first choice. This is the bounded-block equality control. Even for a binary input schedule on the pentagon, approximating five equiprobable outputs with fair bits has a rounding cost. That cost by itself does not imply strictness. The block argument applies to W32.3 and Haemers with their own independence numbers and a schedule of the appropriate size. No heptagon perturbation constant is claimed there.
