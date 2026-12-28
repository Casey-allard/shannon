# Forcing an endpoint to report

[B86](HIDDEN_ENDPOINT.md) defeats the inference from activity to persistent silence on the body. We keep a different quantity, the entropy of a hidden location when a report is forced. This uses the original physical slack, even when the change would destroy the observed flag laws.

## Any word-selected set of endpoints

Take any code, any input prior and the original observed channel of [SILENCE](SILENCE.md), allowing additional unobserved sites. Let $Y$ denote **all** observed reports, $g$ the initial slack, $s=T-1$, $v=1-u$. Given the word choose a set $A$ of observed endpoint positions, possibly at random independently of the reports. Let $Y^+$ replace all selected bits by reports. Put $r=\mathbb E|A|$. Then
$$
 \boxed{H(A\mid Y^+)-H(A\mid Y)
 \le g+r[2\log(1/u)-h_2(u)-v\log s].} \tag{1}
$$
The coefficient is less than $0.12$ nats. The addresses need not be recoverable from either observation.

Indeed, the conditional channel divergence after the replacement is at most $r\log(1/u)$ by convexity. Given $A$, the overwritten bits were independent Bernoulli $u$ independent of the others. Thus $H(Y,A)-H(Y^+,A)=rh_2(u)$. The reference cross entropy increases by $rv\log s$. Subtract the original divergence from the changed one and apply nonnegativity of the changed slack. This proves (1). For a partial replacement by fresh Bernoulli $q$ bits, the same proof gives coefficient
$$
 2D_{\rm bin}(q\Vert u)-h_2(u)+h_2(q)-(q-u)\log s .
$$
Here the two conditional entropies use the same selector law. It is essential that selection precede channel noise.

## A required entropy decrease

The deterministic overwrite in (1) is convenient for counting. For a general selector there is a stronger threshold. The partial-change coefficient is
$$
 D_{\rm bin}(q\Vert\beta)-\lambda,\qquad
 \beta=\frac{su^2}{v^2+su^2},\quad
 \lambda=h_2(u)-u\log s+\log(v^2+su^2)>0.12834.
$$
This follows by expanding the binary divergence. The optimizer is the shared-endpoint probability in [SILENCE](SILENCE.md), now used for **one** selected set. At $q=\beta\simeq0.78279$,
$$
 I(A;Y_{\beta})-I(A;Y)\ge \lambda r-g .
$$
Thus boosting an endpoint's report probability from about 0.555 to 0.783 must make the joint locations more identifiable at small loss. This is stronger than requiring that locations were initially hard to find. Both output laws include every observed guard. An argument using a subset of the reports alone must account for the change in the remaining conditional information.

## A quantitative test with arbitrary added observations

Suppose the body input marginal is the $k$ independent rows of B86, with any physical realization and any remaining observed reports $W$ (including any path reports). Write $Z$ for body reports, $Y=(Z,W)$. Let $A$ select all exceptional endpoints. These are recognized at the word by groups with just one endpoint and all other letters zero, since every free group has an interior. Then $r=2k$ by the three classes. Write $Z^+$ for the modified body. We claim
$$
 \boxed{g+I(Z;W)-I(Z^+;W)
 \ge 2kv\log(1+T^m)-4k\log(1/u)-O(kh),} \tag{2}
$$
where $h=2\lceil\log m\rceil$. Consequently even the *decrease* in dependence on the remaining observations must grow linearly in $km$ at small loss. This covers unobserved guards, silent guards, and added reports of entropy $o(km)$. Arbitrary informative guards remain a possibility.

For the proof compare body outputs to a product $R$ with group law
$\tfrac12(\mu_m+\delta_{\mathbf1})$, where $\mu_m$ is the product Bernoulli $1/T$ reference and $\delta_{\mathbf1}$ the all-report point mass. We have $D(P_Z\Vert R)=O(kh)$. Indeed, condition on the decoded bits, classes and outer exceptional blocks. In the stable implementation each bit costs $\log2$ for parity conditioning against independent fair masks. Each free group costs at most $-\log(1-p^m)$ against $\mu_m$ by the exact conditioning, so all $n$ groups cost $O(m^{-1/2})$ extra. For a random bit first compare to the stable law as in B86, keeping the virtual mask. Against the fair-mask reference with free groups of law $\mu_m$, the stable log density on its support is bounded by $\log2-n\log(1-p^m)$. The additional divergence is $O(m^{-1/2})$ by the likelihood average. Rounding changes these bounds by $o(1)$ per bit. Drop the conditioning and masks by convexity and data processing.

The log density of $R$ against the body reference is constant plus $\log(1+T^m)$ times the number of all-report groups. The expected count increases by $rv$. Expanding both divergences through $R$ and dropping the new nonnegative divergence to $R$ gives
$$
 D(P_{Z^+}\Vert\mu)-D(P_Z\Vert\mu)
 \ge rv\log(1+T^m)-O(kh).
$$
The other marginal is unchanged. Add the mutual information difference for the joint divergence and use the changed slack as in (1). This proves (2). For the G23 silent guards the path reports alone have entropy at most $k\log2$, so the body already forces $\Omega(km)$ loss independently of the guard length.

## What the added reports would need to reveal

The same entropy identity on $Z$ alone and on $Y$ shows that the information decrease in (2) equals
$$
 I(A;W\mid Z^+)-I(A;W\mid Z).
$$
In particular the additional observations must reveal $\Omega(km)$ nats about the selected addresses **given the modified body**, beyond what they revealed given the original body. It is insufficient just to store unrelated information about the body masks. This identity holds for any word-selected endpoint set, since given $A$ the replaced bits are independent of all remaining observations.

**Scope and control.** The calculation uses the heptagon projection budget and its reference density, with no assertion for a general graph. At $q=u$ the partial change has zero gain and at the empty selection (1) reduces to nonnegativity. The calibration suite checks the ambient controls. Neither the pentagon codes, complement tradeoff nor Haemers example is assumed to have the B86 input law. The missing step is a bound on *incremental* address information for genuine near-saturation, or a selection giving entropy growth in (1) on the full output directly.
