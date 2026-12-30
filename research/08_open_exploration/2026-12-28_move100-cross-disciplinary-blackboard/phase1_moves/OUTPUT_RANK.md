# A likelihood obstruction even after binary noise

[Block affinity](BLOCK_AFFINITY.md) used integrality for product models and stationarity for hidden models. We can remove **both** hypotheses, assuming the [Switch continuation theorem](SWITCH.md#most-cuts-of-a-theta-rate-code-must-have-unbounded-width). [Soft cuts](SOFT_CUTS.md) tests weighted conflicts of the model itself. Here a model with arbitrary conflict energy tries to give high likelihood to the outputs of a genuine code. The key is a posterior distance estimate before applying the continuation theorem.

## Statement

Fix $d<\infty$ and $\rho>0$. Let R be any input probability law on n letters whose prefix versus suffix tables have **nonnegative rank** at most d on at least $\rho n$ cuts in some coordinate order. Write Q for R passed through independent uniform binary noise and $Y(C)=C+\{0,1\}^n$ for the output union of any separated code. There exists $\delta>0$ independent of the order, law and code such that for all sufficiently large n
$$
 \#\{y\in Y(C):Q(y)\ge (2T)^{-n}e^{-\delta n}\}
 \le (2T)^n e^{-\delta n}. \tag{1}
$$
The analogous input inequality holds with R, C and T. In particular the [adaptive repacking proof](BLOCK_AFFINITY.md#repacking-after-the-draws) applies to any preassigned small exponential library of such laws. Each may use a different order. Binary convolution and shifting preserve the rank caps. This includes arbitrary time-varying fixed-state transitions in each profile. Unlike the homogeneous case we have not removed the library requirement for adaptive sampling.

## A local law forced by high likelihood

If (1) fails, take sets E of $(2T)^n e^{-o(n)}$ qualifying outputs with thresholds $(2T)^{-n}e^{-o(n)}$, permuting coordinates into the chosen order. Under P uniform on E,
$$
 D(P\Vert Q)=o(n),\qquad Y=X+Z,\quad H(X)\ge n\log T-o(n),\quad H(Z\mid X)\ge n\log2-o(n).
$$
Indeed decoding gives unique X in C and binary Z. For the input statement, start uniform on qualifying codewords and apply independent uniform binary noise to both laws. Relative entropy cannot increase, and this gives the same hypotheses.

Fix large B. Partition into B-chunks and keep those with at least $\rho B/2$ marks, linearly many by counting. Take the interval between the first and last marked cuts of each. By pigeonhole and subsequence keep linearly many of the same length $\rho B/3\le b\le B$, each with at least $\rho b/3$ internal marks. Both endpoints are marked. Take n to infinity **first** at fixed B.

On these intervals i let $\pi_i$ be the X marginal. On average the true joint block law of X and Z is within vanishing total variation of $\pi_i$ times uniform noise by conditional entropy subadditivity and Pinsker. Moreover for $K=(I+u A_{C_7})^{\otimes b}$, $u=1/(2\cos(\pi/7))$,
$$
 \text{mean}_i\ \pi_i^\top K\pi_i=T^{-b}+o(1). \tag{2}
$$
To see this use the unit Gram vectors $v_x$ of K, with unit handle h of constant overlap $a=T^{-b/2}$ (normalize their sum). Set $m_i=\sum_x\pi_i(x)v_x$ and $w_i=m_i-ah$. Perturb the handle on each selected interval to the normalization of $h+t w_i$ with small fixed positive t. Elsewhere keep the one-letter handle. The product vectors on C are orthonormal. By Bessel, the mean log squared overlap for the product handle under X is at most $-H(X)$ by relative entropy. Its Taylor expansion is
$$
 -n\log T+(2t/a)\sum_i\|w_i\|^2+O_b(nt^2).
$$
The remainder is uniform since $\|w_i\|\le1$ and a is fixed. Let n grow then t decrease to zero. This proves (2) as every excess equals $\|w_i\|^2$.

The chain rule gives total expected divergence $o(n)$ from P's conditional block laws given earlier outputs to Q's corresponding conditionals. For each interval average Q's conditionals over the **P** past to obtain $R_i$. They are close to P's block marginals on average. Crucially, each $R_i$ is the binary convolution of an input law of nonnegative rank at most d at internal marked cuts. To obtain that input law, reweight R by the likelihood of the earlier outputs, normalize, average over P's past and marginalize exterior coordinates. The combined reweighting depends only on earlier input coordinates and is nonnegative. All operations preserve the indicated nonnegative rank.

Also the mean marginal output entropy is at most $b\log(2T)+2\log d+o(1)$. Partition into these intervals and the intervening gaps including the two ends. For each piece the conditional Q laws given the past lie in a space of dimension at most d by the starting cut. Among the finitely many such rows choose a basis of maximum absolute volume in their span. Each row has coefficients of modulus at most one by replacement of a basis vector. Thus every conditional is pointwise bounded by d times the uniform mixture of the basis rows. Cross entropy against that mixture bounds marginal entropy above by conditional entropy given the P past, plus the expected conditional divergence and $\log d$. Sum over all pieces. The first piece costs no rank term. Thus the sum of marginal entropies is at most $H(Y)+2m\log d+o(n)$ for m selected intervals. The sum over gaps is at least their **joint** entropy, at least $(n-mb)\log(2T)-o(n)$ by the output projection bound applied to all gap sites at once. Subtraction proves the claim.

By (2), continuity and averaging, for each B we can pass to a limit on one selected interval with input law $\pi$, independent binary noise, output law q of entropy at most $b\log(2T)+2\log d$, and $\pi^\top K\pi=T^{-b}$. Indeed discard a vanishing fraction of intervals with nonvanishing errors in (2) or either approximation, then take minimum output entropy among the rest. Pass to a subsequence with fixed internal marked positions. The input laws underlying $R_i$ converge to $\pi$ because the one-letter binary convolution is invertible on an odd cycle and b is fixed. Thus $\pi$ inherits nonnegative rank at most d at marked cuts by compactness of mixtures of d products. We only invert to identify the limit. Inverting an arbitrary low-rank output law would not justify this nonnegative factorization.

## Two possible histories of the same reading

Take two independent posterior draws $X,X'$ given $Y\sim q$. Let D count differing sites. Then
$$
 \mathbb E[q(Y)(2u)^D]=2^{-b}\pi^\top K\pi=(2T)^{-b}.
$$
Indeed two confusable words at distance D have $2^{b-D}$ common readings, each contributing the product of two channel probabilities $2^{-2b}$ after cancellation of the posterior denominators. Jensen yields
$$
 H(q)\ge b\log(2T)+\log(2u)\mathbb E D .
$$
Thus $\mathbb E D\le 2\log d/\log(2u)$ independently of b. Since $X'$ predicts X with this expected distance, $H(X\mid Y)\le H(X\mid X')\le b H_2(\mathbb E D/b)+\mathbb E D\log6=o(b)$ by encoding error positions and corrections, with binary entropy in nats. Yet $H(X)\ge H(q)-b\log2\ge b\log T$.

## Applying the continuation bound

As B grows, partition the b sites into chunks of a fixed large length l. As before a positive fraction of sites lies in disjoint subintervals J between marked cuts, of lengths at least $\rho l/9$ and internal mark density at least $\rho/9$. Condition each input interval on all its exterior inputs. Internal rank bounds are preserved. For fixed length and mark pattern the rank-constrained simplex is compact. If the conditional input entropy given its own noisy output is zero, the support is separated. At any marked cut at most $2^d$ row supports occur, since each is a union of some of the d right factor supports. By [Switch](SWITCH.md#most-cuts-of-a-theta-rate-code-must-have-unbounded-width) this bounds entropy by $|J|(\log T-\epsilon)$ for some $\epsilon(d,\rho)>0$ and all sufficiently large l. Choose l so large also that $2\log d\le\epsilon |J|/4$. At fixed l, continuity and compactness give a common positive threshold on equivocation below which the entropy bound holds with $\epsilon/2$.

The sum of these local equivocations averaged over exteriors is at most $H(X\mid Y)=o(b)$ by the chain rule and further conditioning on exterior inputs (exterior noises then add nothing). Hence the total expected number of above-threshold intervals is $o(b)$. Each costs at most $l\log 7$. Removing exterior conditioning costs at most $2\log d$ per interval by the two endpoint cuts. Indeed mutual information across each is at most $\log d$ by the latent mixture index, and $I(J;L,R)\le I(JR;L)+I(LJ;R)$ for left and right exteriors.

This forces at least one interval to have $H(X_J)<|J|\log T$. But **every** marginal of $\pi$ minimizes the corresponding K energy. Its b-site Gram mean equals $T^{-b/2}h$ by (2). Contract against the unit handles outside J and divide by $T^{-(b-|J|)/2}$ to obtain the same identity on J. The posterior inequality there gives $H(X_J)\ge H(Y_J)-|J|\log2\ge |J|\log T$, a contradiction. This proves (1).

The ordinary-rank shortcut fails at the support step. The bound on the number of row supports uses nonnegative factors. The pentagon admits a periodic two-letter construction, consistent with the absence of the required Switch gap there.

## What an arbitrary near-rate code must evade

For a hypothetical $|C|=T^n e^{-o(n)}$ let U be uniform on its output union. Splitting at (1) and applying Cauchy on the exceptional set gives
$$
 \sum_y\sqrt{U(y)Q(y)}\le e^{-\delta n/2+o(n)}+e^{-\delta n/2}.
$$
The analogous statement holds on the inputs. A mixture of N such laws costs at most a factor $\sqrt N$, even if the orders differ. Thus a reconstruction with nonvanishing affinity needs exponentially many components for any fixed d and positive cut density. This is a necessary condition for **every** candidate, unlike a conflict count tested only on the sampler.

An unrestricted library for the time-varying sampling claim would admit one deterministic one-state profile per desired word. Such a sampler can supply any codebook by design. The library restriction in that claim matters. The likelihood theorem itself holds uniformly for every individual law.

## Partial readings give an unrestricted finite test

Return to [one missing note](MISSING_NOTE.md), allowing any fixed set J of n-r observed sites. Use the uniform input on **any** code of size M. Let N be the realized list size given the observed binary-noise outputs and D the Hamming distance **on J** between two independent draws from that list. Then
$$
 \boxed{\mathbb E[N(2u)^D]\le T^r.}
$$
In fact the left side is exactly $M\pi_J^\top K_J\pi_J$ by the replica identity and $q(y)=N(y)/(M2^{|J|})$. On the omitted axes the Gram tensor dominates the constant matrix of entries $T^{-r}$ in PSD order. The full energy is exactly $1/M$ by separation, proving the inequality.

Consequently $\Pr(\log N+D\log(2u)\ge r\log T+s)\le e^{-s}$ and
$$
 H(X\mid Y_J)+\log(2u)\mathbb E D\le r\log T.
$$
For each fixed reading the hidden substrings themselves form a code. The extra term prices disagreement on **already observed** sites. For example if one missing coordinate leaves three choices with certainty then mean observed disagreement is at most $\log(T/3)/\log(2u)<1$. The exponential bound is averaged over readings, not pointwise. A code with a constant observed prefix has D zero and reduces this to the original hidden-block bound. A strict improvement would need simultaneous control across masks.

There is a stronger local conclusion for the three-choice example. More generally if every nonempty list has the same odd size k then D vanishes identically. On a line of readings varying one observed coordinate, let $a_i$ count compatible words with input i there, imposing only the other readings. Then $N_i=a_i+a_{i-1}$. If all seven N are divisible by k, cycling these equations gives $2a_i=0$ modulo k. Thus $k\mid a_i$ and two positive counts cannot share a reading of size k. Apply on every observed axis. The lists are therefore precisely fibers over separated observed prefixes. In particular if **each** one-site erasure always leaves three choices, each coordinate can be varied in three ways keeping all others fixed. This forces a single product of independent triples. Indeed any separated set with three words on every occupied coordinate line projects to a separated set on deleting one coordinate. Otherwise two distinct confusable projected words have maximal independent triples over them, and some cross pair of the triples must be confusable. In the projection every occupied line still has at least three words by lifting one and varying that axis, hence exactly three. Inductively each one-coordinate projection is an independent triple, and the set has size $3^n$ by the fiber counts. The next issue is stability when some lists have smaller size.

## Gemini's pair estimate extended to every length

For any b-site marginal $\pi$ minimizing K energy as above, write $E_s=\pi^\top (I+sA_{C_7})^{\otimes b}\pi$, and $A_b=\alpha(C_7^{\boxtimes b})$. Then $E_1\ge1/A_b$ by repeatedly merging two adjacent positive atoms onto whichever endpoint gives smaller energy. Energy is affine along each transfer and the final support is separated. Compare entries at each distance separately to obtain
$$
 \lambda_b=\min_{1\le j\le b}\frac{u^j-2^{-j}}{1-u^j},\qquad
 T^{-b}-2^b\|q\|_2^2=E_u-E_{1/2}\ge\lambda_b(E_1-E_u)
 \ge\lambda_b(1/A_b-T^{-b}).
$$
Here q is the block output law. Therefore
$$
 H(q)-b\log(2T)\ge-\log\left(1-\lambda_b(T^b/A_b-1)\right).
$$
For b=2 the second ratio is smaller. The [ten-square bound](WRAP23.md) gives a loss above 0.00847 nats per pair, sharpening Gemini's 0.00802 by pairing numerator and denominator at the same distance. For the pentagon diagonal the loss is zero. This applies to limiting marginals, not the gap in unrestricted capacity. The factor is at most $u^b/(1-u^b)$, so even the trivial $A_b\ge3^b$ bounds the guaranteed surplus by an exponentially vanishing quantity for large b.
