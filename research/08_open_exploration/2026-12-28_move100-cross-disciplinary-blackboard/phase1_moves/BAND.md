# A necessary escape frequency for the five-letter library

Let $S$ be the 1,017 distinct seed and public leaf blocks in [Champagne's sixty-round certificate](https://github.com/champagnej/c7-matching-9a/tree/57c1bb18934af4b8b1a687f8e63d58e58edd6140/sixty). The [clique cover](../checks/cover.py) can price codes always using the same dictionary. Here we allow the dictionary to **move with other letters of the message**. B90 exploits a path in a prescribed exposure order. We require no exposure order. We use the low-frequency idea of [Move 3c](../../2026-12-23_move3c-is-projection-and-noncrystal-weff/README.md) without postulating exact Fourier vanishing for a finite code.

**Result.** Partition the coordinates of a full code into five-letter targets (a bounded remainder is harmless). At each target allow an independent choice of permutation, reflections and translation of $S$. In addition, each translation coordinate can be a signed sum modulo seven of a bounded number of control letters outside that target. A control letter may enter at most one output coordinate of a given target. It may be reused across arbitrarily many different targets. All rules are specified before drawing a uniform codeword.

If the code rate tends to $T=\vartheta(C_7)$, the expected fraction of targets **inside** their specified dictionaries is at most
$$
 \beta+o(1), \qquad \beta=\frac{95611115605}{168064571339}<0.569.
$$
Thus more than 43.1% of the targets must escape on average. Any fixed excess above $\beta$ likewise has exponentially small probability over the codewords. This is a restriction on possible equality constructions. It gives no unrestricted improvement of either capacity bound.

For partial codes with whole free blocks, the same estimate holds per expected fixed block for disjoint groups of targets and controls, with missing control letters filled independently uniformly. We prove this first. The arbitrary-reuse argument below is for full codes.

## The certificate

[band.py](../checks/band.py) checks a function $f$ on $\mathbb Z_7^5$ with
$$
 f\ge {\bf1}_S,\quad \mu=\mathbb E_{\rm unif} f\le\beta,\qquad
 \operatorname{supp}\widehat f\subseteq\{0,\pm1,\pm2\}^5 .
$$
Run `python3 -B -W error checks/band.py /path/to/iter.json`. The [pinned input](https://raw.githubusercontent.com/champagnej/c7-matching-9a/57c1bb18934af4b8b1a687f8e63d58e58edd6140/sixty/iter.json) is authenticated by [cover.py](../checks/cover.py). Without the input the checker only runs the filter and pentagon controls.

Let $P$ be the real circulant projection dropping the two frequencies $\pm3$. Its convolution kernel is $\delta_{j0}-2\cos(6\pi j/7)/7$. The three distinct nontrivial cosines are the roots of $8z^3+4z^2-4z-1$ by the sum of seventh roots of unity. Rational sign changes and cosine order enclose every entry to $10^{-9}$. The absolute row sum is below two.

The integer iteration constructs a witness $v$. It alternates a rounded Fourier projection with enforcing the pointwise lower bounds, subtracting a constant to reward smaller mean. No convergence claim is needed. Only the last input $v$ and its projection matter. If the previous axis has error $e$ and integer output bounded by $B$, the next error is at most $2e+\lceil7B/10^9\rceil+1$ by the row sum, coefficient rounding and integer division. All products and intermediate sums in the projection fit signed 64-bit arithmetic by the checked bound. The final integer vector $y$ satisfies
$$
 \|y-P^{\otimes5}v\|_\infty\le62,\qquad b=\min y=-2045,\qquad d=\min_S y-b=9999677 .
$$
Take $f=(P^{\otimes5}v-b+62)/d$. The two pointwise inequalities follow immediately, and its mean is at most $(\sum y+7^5(124-b))/(7^5d)=\beta$.

## Why a bandlimited test constrains partial codes

Use unit vectors $u_j$ with Gram $K=I+(2\cos(\pi/7))^{-1}A(C_7)$ and unit handle $h=(\sqrt T/7)\sum_j u_j$, so $\langle h,u_j\rangle=1/\sqrt T$. The eigenvalues of $K$ vanish exactly at $\pm3$. A free letter is represented by $h$. A code of partial words separates each pair on a jointly fixed pair of nonconfusable letters. Its product vectors are therefore orthonormal.

For a group of $k$ letters write $U_x=\bigotimes_j u_{x_j}$ and $h_0=h^{\otimes k}$. A real mean-zero function $g$ whose Fourier support avoids $\pm3$ in every coordinate has a vector $v_g\perp h_0$ satisfying
$$
 \langle v_g,U_x\rangle=T^{-k/2}g(x).
$$
Indeed those functions lie in the image of $K^{\otimes k}$ and the mean fixes the handle component. With $r$ fixed letters and the other factors replaced by $h$, the overlap is $T^{-r/2}$ times the uniform filling average $\bar g$ of $g$. Test the group against the unit handle $(h_0+\epsilon v_g)/\sqrt{1+\epsilon^2\|v_g\|^2}$. Its squared overlap divided by $T^{-r}$ is
$$
 \frac{(1+\epsilon\bar g)^2}{1+\epsilon^2\|v_g\|^2}.
$$
For an entirely free group use a slightly different convention. Replace its codeword vector by the new group handle, which cannot destroy a separation within the group because none used it. This gives ratio one exactly.

Let $d(x)>0$ count fixed five-letter blocks and $t$ satisfy $\sum_x t^{-d(x)}=1$. Use probabilities $p_x=t^{-d(x)}$ and $A=T^5$. For disjoint groups of bounded size, choose $g=f(\text{transformed target})-\mu$. The Fourier condition survives the pullback because each control letter has coefficient $0,1$ or $-1$ in just one output, and each target letter appears once. Each $g$ has mean zero. On a free target its filling average is zero. Unused positions keep the original handle.

Tensor the test handles and apply Bessel, then Jensen with $p_x$. Each occupied group contains at least one fixed letter, so there are at most $5d(x)$ such groups. The logarithm of its ratio is bounded below by $2\epsilon\bar g-O(\epsilon^2)$ uniformly for sufficiently small $\epsilon>0$ since group size is bounded. Consequently
$$
 2\epsilon\,\mathbb E_p\sum_i\bar g_i
 \le [\log(A/t)+O(\epsilon^2)]\mathbb E_p d .
$$
Take $t\to A$ then $\epsilon\downarrow0$. If every block is a target with separate controls, this bounds the expected number of hits by $(\beta+o(1))\mathbb E_p d$. A control may also be a target in a different test. For bounded overlap partition the tests into boundedly many disjoint classes and add the inequalities. This proves the stated partial result.

## Full codes with unbounded control reuse

Let $n$ be the total number of letters, $C$ the code, $\Delta=n\log T-\log|C|=o(n)$, and $k$ a common bound on the number of letters used by each test including its target. Write $r_D$ for the number of letters used by more than $D$ tests. There is a dyadic $D\to\infty$ with $D(\Delta+r_D)=o(n)$. Indeed $\sum_{j\ge0}2^j r_{2^j}\le2kn$ by summing the incidences letter by letter. Choose a growing range of dyadic scales whose smallest value tends to infinity and whose largest is at most $\sqrt{n/(1+\Delta)}$. At some scale the normalized summand tends to zero.

Condition on the $r_D$ heavily used letters. Ignore targets meeting them, losing at most $r_D$ tests. Each remaining test still has the prescribed form since the fixed controls become constants. On the remaining letters greedily color the tests into at most $1+kD$ classes disjoint within each class. Each fiber is independent after deleting the conditioned letters. The expected log deficit of a fiber is at most $\Delta+r_D\log7$ by the entropy chain rule.

Apply the full-word version of the Bessel estimate separately to each class and fiber. The quadratic error counts only the groups tested, since all untested letters use the original handle. Thus
$$
 2\epsilon\,\mathbb E\sum_{i\ {\rm retained}} g_i
 \le (1+kD)(\Delta+r_D\log7)+O_k(\epsilon^2 n).
$$
Division by $n$, followed by the same two limits, proves the claim. For the tail statement, if a fixed excess occurred on a fraction $e^{-o(n)}$ along a subsequence, that subcode would itself have rate tending to $T$, a contradiction.

## Controls and limitations

The analogous visible frequencies on the pentagon are $0,\pm1$. The checker verifies exact cancellation of every nonconstant visible character on both the five-word diagonal and the 25-word nonlinear keyed fourth power. Any visible majorant of either entire code must have mean at least one. This argument introduces no new multiplicative graph functional for W32.3 and makes no inference that the Haemers control attains theta.

The pullback condition matters. A translation controlled by twice a source letter can turn frequency two into $4=-3$ modulo seven. The test then lacks the required handle. Likewise the bound on the number of controls ensures bounded perturbation costs. The open issue is whether a code can use such hidden controls while retaining enough independent choices for the Lovász rate.

### Why a universal measurement cannot reveal the controls for free

This channel question is distinct from choosing a scalar test on a joint block. For any $m$, a measurement on the optimal product vectors that preserves **every** nonconfusable pair in each outcome gives no information about the input. To see this, let $U$ have columns $U_x$ and let $E$ be the positive measurement effect of one outcome. Preserving orthogonality of post-measurement vectors implies
$B=U^*EU$ vanishes for every nonconfusable pair. Each row at $x$ is supported on $x+\{-1,0,1\}^m$ and belongs to the row space of $K^{\otimes m}$. On a single coordinate line, the two vanishing Fourier coefficients $\pm3$ give independent linear conditions on its three possible entries. They must therefore be proportional to $(u,1,u)$ with $u=1/(2\cos(\pi/7))$. Repeating on every axis gives $B_{xy}=c_x(K^{\otimes m})_{xy}$. Hermiticity and connectedness imply $c_x$ is constant. This is the outcome probability. The pentagon has the same obstruction with $\pm2$. A measurement preserving only pairs indispensable for an actual code need not obey these universal constraints.
