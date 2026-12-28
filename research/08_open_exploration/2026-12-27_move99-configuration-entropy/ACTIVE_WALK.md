# Following a class 1 explanation through fresh observations

[REDRAW](REDRAW.md) changes all outside reports at one word. [B85](G25-REVIEW.md) used the fact that the observer did not have to locate the block on failure. Here we stay in a single successful row by conditioning the posterior on class 1 at **each** step. All fixed observation times are active with high probability in this experiment. Yet a set of silent positions cannot persist arbitrarily well, even if the observer changes its proposal every time.

Use the escape hypothesis, sampled sets and conventions of [MATCHING_LIFT](MATCHING_LIFT.md). Write $c_i(U)=P(C_i=1\mid U)$, $c=1/(Tu)$ and $\nu_i(dU)=c_i(U)P_U(dU)$. Given $U$ draw $X$ from its posterior conditional on $C_i=1$, then draw $U'$ afresh at $X$. Call this operator $T_i$. Values at $c_i=0$ are immaterial. It is reversible and positive semidefinite in $\nu_i$ by the two independent reports representation. Take the direct sum over rows $i$ and their candidate sets $H$ of a fixed size $r\ge1$ and average over sampled sets. Norms below use this unnormalized sum.

An array $b_{i,H}(U)$ is admissible if nonnegative, supported on $H$ entirely silent, and satisfying the bounded incident squared loads of MATCHING_LIFT. In particular $\|b\|^2=O(k)$. There is **no** obligation to use the same candidates at different reports. Let $D$ multiply each entry by the indicator of silence on $H$.

## One step

Put $v=1-u$, $\tau=2/s$. For every fixed $t\ge0$ set
$$
 \kappa_r=\min\left\{v+2u^2\tau^r,\
 \left[2u\left(\frac{2+v^{2+t}}s\right)^r\right]^{1/(1+t)}\right\}.
$$
Then
$$
 \sum_{i,H}\langle b_{i,H},T_i b_{i,H}\rangle_{\nu_i}
       \le \kappa_r\|b\|^2+o(k). \tag{1}
$$
In particular $\kappa_1\le0.976574$. The factor $2u$ comes from the actual posterior class mass. Just conditioning an ordinary redraw inequality on the class without paying for it would be invalid.

**Proof.** We may first set the amplitudes to zero unless $F_i=1$ and $c_i\ge c/2$. Indeed by [PRODUCT_FLAGS](PRODUCT_FLAGS.md) we have $\sum_i\mathbb E|c_i-c F_i|=o(k)$. The discarded mass in $\nu$ is $o(k)$ per bounded row load, summed over rows. Stationarity and Cauchy–Schwarz recover the same conclusion on the original arrays. On the retained arrays $\|b\|^2=c\,\mathbb E\sum b_{i,H}^2+o(k)$.

Let $A_h$ be the contribution to the left side in the independent draws representation from words with exactly $h$ endpoints on $H$. It is the sum of squared word-conditional means with the class and count restrictions. A zero letter in $H$ gives zero contribution. Conditional Cauchy–Schwarz on the event of $h$ endpoint silences gives
$$
 \sum_{h=0}^r v^{-h}A_h\le\|b\|^2 .
$$
By MATCHING_LIFT, $A_0\le 2u\tau^r\|b\|^2+o(k)$. Thus $\sum A_h\le v\|b\|^2+u A_0$, giving the first constant.

For the second use the same matching proof with the silent edge representation of [G26 (2)](G26-REVIEW.md) at $p=v^{2+t}/(2+v^{2+t})$. Permit any nonzero letter on the word side of a matched outside site. Its squared overlap ratio on silence is $s/(2+v^{2+t})$ on interiors and $v^t$ times that at endpoints. The path still requires class 1 on the word side and activity on the test side. For each matched edge use the word amplitude equal to the conditional mean of the test amplitude times the actual overlap ratio, zero on ineligible words. This is legal since on every contributing pair that ratio depends on the word alone. The load bound is preserved by conditional Jensen and fixed $r$. The partition estimate therefore gives
$$
 \sum_h v^{th} A_h
 \le 2u\left(\frac{2+v^{2+t}}s\right)^r\|b\|^2+o(k).
$$
Interpolate this with the $v^{-h}$ estimate by Hölder, with powers $1/(1+t)$ and $t/(1+t)$. This proves (1).

## Several prescribed visits

For fixed times $0=n_0<n_1<\cdots<n_l$, start in measure $\nu_i$ and use the stationary walk. For two admissible arrays $b,d$, one has
$$
 \sum_{i,H}\mathbb E_{\nu_i}\left[
 b_{i,H}(U_0)d_{i,H}(U_{n_l})
 \prod_{j=1}^{l-1}\mathbf1_{\{H\ \mathrm{silent\ at}\ U_{n_j}\}}\right]
 \le\kappa_r^l\|b\|\,\|d\|+o(k). \tag{2}
$$
A visit need not be consecutive with the preceding visit. An untested time contributes no extra power.

Let $P$ be the indicator of $F_i=1,c_i\ge c/2$. Insert $P$ at every time, including the gaps. By stationarity, the row load bound and Cauchy–Schwarz over $H$ this loses $o(k)$ for fixed final time. Write $S=P T_i P$ on each component. The active cut ensures bounded loads at every fixed iteration. Indeed for $f\ge0$,
$$
 (Sf)^2\le (2/c)\, K(f^2)
$$
where $K$ here is the **same** ordinary posterior redraw for all rows. This follows by dropping the class restriction in the conditional expectation at $U$. Sum this inequality over any incident family before applying $K$. Thus no assumption of a common conditional law across different rows is needed.

For $m\ge1$ the operator $B_m=D S^m D$ is PSD and bounded above by $D S D$ by spectral calculus. By (1), $\langle b,B_m b\rangle\le\kappa_r\|b\|^2+o(k)$ for admissible arrays. Also $B_m b$ is admissible at any fixed $m$. Apply Cauchy–Schwarz for $B_m$ to $b,B_m b$ to get
$$
 \|B_m b\|^4\le
 (\kappa_r\|b\|^2+o(k))(\kappa_r\|B_m b\|^2+o(k)).
$$
After dividing by $k^2$ this implies $\|B_m b\|\le\kappa_r\|b\|+o(\sqrt k)$ even at small norms. Multiply the operators for successive gaps and use ordinary Cauchy–Schwarz. We do not claim operator norm contraction on vectors of unbounded load.

## Diffuse sets and arbitrary lists

Draw the sampled sets and a uniform row and condition jointly on $C_i=1$, so the normalization of the sum of the $\nu_i$ is asymptotic to $k/3$. Use any two admissible diffuse vectors $x_i(U),y_i(U)$ as defined in [WITNESS_MOMENTS](WITNESS_MOMENTS.md), supported on silent sites. Put $\sigma=0.945630$. For each fixed $\epsilon>0$,
$$
 \Pr\left(
 \sum_j x_{ij}(U_0)y_{ij}(U_{n_l})
     \prod_{h=1}^{l-1}\mathbf1_{\{U_{n_h,j}=0\}}
       >\sigma^l+\epsilon\right)=o(1). \tag{3}
$$
Take the $r$-subset amplitudes of WITNESS_MOMENTS on both sides of (2). Stationarity and diffuseness make repeated-index terms negligible at every fixed order. The $r$th moment is at most $\kappa_r^l+o(1)$. Take $t=9/25$ in the second bound, for which $[(2+v^{2+t})/s]^{1/(1+t)}<\sigma$ by [rational comparison](checks/walk.py). Take the limit in code size before sending $r$ to infinity in Markov's inequality.

The endpoints may use different selection rules. Only the silences at the prescribed intermediate times are tested. For fixed length $n\ge2$, the total endpoint weight $x_{ij}(U_0)y_{ij}(U_n)$ on sites silent at a fraction at least $\beta>\sigma$ of intermediate times is at most
$$
 \sigma\exp(-(n-1)D_{\rm bin}(\beta\Vert\sigma))+o_P(1).
$$
Indeed expand the exponential of $\theta>0$ times the number of intermediate silences over subsets of times. Each of the finitely many weighted terms at subset size $h$ is bounded simultaneously by (3) with $l=h+1$, up to vanishing error in probability. The sum is at most $\sigma(1+\sigma(e^\theta-1))^{n-1}+o_P(1)$. Optimize the exponential bound, or use (3) directly at $\beta=1$.

Alternatively let $\mathcal L_i(U)$ be any list of silent $r$-sets with uniformly bounded row sizes and total number of entries incident to each site. Put $M=\sum_i\mathbb E_{\nu_i}|\mathcal L_i|$. For $H$ in the starting list let $N_H$ count its appearances at times $1,\ldots,n$. For fixed $n$ and $\kappa_r<\alpha<1$,
$$
 \sum_i\mathbb E_{\nu_i}\#\{H\in\mathcal L_i(U_0):N_H\ge\alpha n\}
 \le M e^{-n D_{\rm bin}(\alpha\Vert\kappa_r)}+o(k).
$$
Expand $\exp(\theta N_H)$ over subsets of visits. For a nonempty subset keep only silence at its intermediate visits and use list indicators at time zero and the last visit. Apply (2) to give at most $M(1+\kappa_r(e^\theta-1))^n+o(k)$ after summation. Optimize for $\theta>0$.

**Scope.** The flag is active with probability $1-o(1)$ throughout any fixed trajectory, yet a fixed silent explanation must disperse under these tests. An arbitrary collection of new explanations at later observations can still support activity. This is the remaining distinction between persistence of the decision and persistence of its evidence.
