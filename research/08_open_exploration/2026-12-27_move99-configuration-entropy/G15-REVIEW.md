# G15 review · what the exterior boxes see

[Brief](G15.md) from `360d44a03`. Gemini returned an inline adversarial analysis through agy. The following are the checked implications, with strengthened forms and scope corrections. G15 did not settle selection at 2.8.

## A stronger midpoint weight

Gemini independently obtained the return estimate with an extra factor for common changes when the endpoints are confusable. In [MIDPOINT](MIDPOINT.md) write $a=a(x,y,z)$ for the number of exterior positions with $x_s=z_s\ne y_s$. For **every** set $D$ of endpoint twos we may replace the entry $(W^2)_{xz}$ in (1) by
$$
 \sum_y W_{xy}W_{yz}(2u^2)^{-a}.
$$
Indeed the changed weight on agreement sites is exactly $2^{-a}$, the inclusion probability in that proof. Thus (3) and (4) hold with the extra factor inside the expectation, keeping the **original** normalization. In particular the entropy bound improves by $\mathbb E a\log(1/(2u^2))$. At $D=\varnothing$ the weighted return probability is at most $L T^{-k}e^{o(k)}$.

## Signs and information at a single center

Fix $x$ with $W_x=\sum_y W_{xy}>0$, choose $Y$ with probabilities $W_{xy}/W_x$, and let $s=t_Y-t_x$ be the ternary exterior step, $d=|\operatorname{supp}s|$. Let $\sigma$ be any binary sign vector extending $s$ on its support. For the joint law of $s,\sigma$ draw $\sigma$ conditionally on $s$ alone. Every resulting box contains at most $L$ eligible words. Hence
$$
 I(s;\sigma)=I(Y;\sigma)\ge\log(W_x/L)+\mathbb E d\log(1/u),
$$
since $H(Y)=\log W_x+\mathbb E d\log(1/u)$ and $H(Y\mid\sigma)\le\log L$. This gives a direct entropy proof of G15's inequality. Filling zeros by independent fair signs bounds the divergence of $\sigma$ from uniform by $\mathbb E d\log(2u)-\log(W_x/L)$. Alternatively fill zeros independently conditional on $s$, using each site's own positive-sign frequency $q_i$ given activity. Then $I(s;\sigma)\le\sum_i\Pr(s_i\ne0)h_2(q_i)$ by subadditivity, with entropy in nats. The completed signs need not be independent. For long exterior steps these estimates allow substantial nonuniformity.

For uniform signs let $N_\sigma$ count eligible words in the incident box. Its hit indicator for each word is the product of $(1+s_i\sigma_i)/2$ over active sites. Parseval gives a stronger version of the proposed Walsh bound,
$$
 \sum_A \left(\mathbb E\!\left[(2u)^{-d}\mathbf1_{A\subseteq\operatorname{supp}s}
                    \prod_{i\in A}s_i\right]\right)^2
 =\mathbb E_{\sigma\ {\rm uniform}}N_\sigma^2/W_x^2
 \le (L/W_x)^2 .
$$
Each expectation on the left is over the weighted partner distribution. This proof needs only the one-center box bound.

## Completely positive tail kernels

Suppose all retained centers have $\alpha(S_x)\le L$. If the **unmasked** tail kernel $K$ is completely positive, write it as a sum of outer products of nonnegative columns. Every column support is a tail clique because zeros cannot cancel. The prefixes in it form a code. In the good-pair graph on this support every degree is at most $L$ by the independent selection hypothesis. Applying $2|v_xv_y|\le v_x^2+v_y^2$ on each good edge of a column and summing gives
$$
 \mathbf1^\top W\mathbf1\le L\operatorname{tr}K=LM.
$$
Even signed columns obey this estimate if their supports are actual tail cliques. This removes the need to assume complete positivity **after** masking. The estimate also holds if merely every tail clique has size at most $L$, as each clique lies in a product of edges. Thus near the theta rate with $L=2.8^k$ the full kernel on such a family cannot have this factorization. The [suffix construction](SUFFIX.md) can force the same obstruction even when independent selection is excellent.

The [random sample](SAMPLING.md) result controls independence. We do not infer an analogous bound on theta or independence of positions in a physical code. The surviving question concerns compatibility across many neighborhoods, encoded in [RECIPROCAL](RECIPROCAL.md).
