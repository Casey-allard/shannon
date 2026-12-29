# Partial fibers under board noise

[Physical target](../phase3_audit/RESET.md) · [B137 proof and notation](CORE.md) · [Principal partition](LOOPS.md#proper-spans)

**Written theorem.** Under B137 randomization, with probability tending to one the physical conflict graph satisfies
$$
 \alpha/343^m\le \exp(-\Omega_\kappa(s)).
$$
Here $k=\rho m+o(m)$, $r\ge\kappa m$ rows of a prescribed board matrix receive independent uniform coefficient pairs with probability $\beta$ per board and row (zero increment otherwise), and $s=\beta m\gg\log m$. Constant positive resampling defeats arbitrary partial fibers and nonlinear sublinear repair. For vanishing $\beta$ this estimate alone allows sublinear repair.

B137 restricted selection to entire fibers. A random row still sees only the board. Dropping the physical loop equation after projection would cost $7^m$. We keep a common character on the hidden coordinate across all dual pieces. For general finite group multilinear inequalities see [Christ](https://arxiv.org/abs/1307.8442). Here the basis argument suffices.

## Slices

Split each physical triple into board $d=(v+w,u+v-w)$ and hidden letter $t=w$. Write $N=49^m$, $M=7^m$. Replace the board input product in B137 by the product of $L$ on physical letters, keeping untouched-row factors and normalization. The result $f(d,t)$ has marginal $\sum_t f(d,t)=F(d)$ exactly by [B129](ANNEAL.md). Truncate by **board** weight as there to get $f'$. Use
$$
 U_h(x)=\widehat f(x,h)/T^r,\qquad
 Y_{v,h}=\left(\sum_x U_h(x)^v\right)\left(\sum W^v\right)^r,\qquad Y_v=\sum_h Y_{v,h}.
$$
Frequencies are nonnegative by product and pullback, with maximum one. Slice zero recovers the board transform. Parseval in $x$ and triangle inequality on each fiber give $Y_{2,h}\le Y_{2,0}=ND_2\le Ne^{-am}$. Thus (1) of B137 holds for total $Y$ with $n_0=\log343$ since $Y_2\le NM$ and $Y_q\ge1$. Use this larger constant throughout the choice of fixed even $q$, retaining board constants $a,\delta,d_*$. In particular
$$
 D_2(Y_{q-1}/Y_q)^2,\quad
 \frac{\sum_h Y_{q/2,h}^2}{N Y_q}
 \le e^{-am/2}.
$$
Each square in the sum is at most $Y_{2,h}Y_{q-2,h}$ by Cauchy-Schwarz.

## Loops with a hidden sum

Let $G$ transform $f'(d,t)L^{\otimes r}(Hd)$. Expand its even moment with factor $NM$. The board short relations and noisy output estimates of B137 are unchanged. A full span costs at most $Y_q$ before relative noise error by ordinary inversion on the physical group, since both sums are zero.

For a proper span fix the short right sides. Partition as in B133. Successive size/rank ratios are nonincreasing, since a larger ratio after contraction would improve the previous choice by taking the union (ranks add under contraction). Hence pieces of rank at most half their size come first. For each such primal piece bound the remaining sum uniformly over affine translations and the remaining hidden sum. Summing this piece's hidden variables freely gives the truncated marginal and exactly the primal bound of B137. Write $p$ for total primal size. With no dual piece drop the hidden constraint entirely since $NM e^{-d_*qm}$ is exponentially small.

Otherwise remove all remaining cuts together by positivity in physical space. Write $E$ for the contracted board span, $j$ for its codimension in the remaining slots. Their hidden variables have prescribed sum. Fourier inversion on these affine constraints gives a factor $1/(MN^j)$ with a **single** common hidden frequency $h$ and board frequencies in $E^\perp$ for each scalar column. Drop translation phases by nonnegativity. The output average on $E$ likewise sums over $E^\perp$ with factors $W$, cancelling input normalization since $TB/7=1$ per row and slot.

Projection of $E^\perp$ onto the last piece is the annihilator of the kernel of projecting $E$ onto all earlier pieces. Its fiber is a translate of the annihilator of that earlier projection. Iterate backwards. On each affine piece complementary bases are free coordinates, so weighted Hölder in B133 applies to $U_h$ and $W$. A piece of length $l$ and rank $b$ contributes $l-b$ copies of order $v=l/(l-b)$. The dual cost is at most
$$
 \frac1M\sum_h\prod_{i=1}^j\frac{Y_{v_i,h}}N
 \le \frac1{MN}D_2^{j-1}Y_{q-p-2(j-1)}.
$$
Use log convexity **within each slice**, moving excess order to one factor before summing. Keeping only the last piece and bounding others at order two prematurely would lose excess order. Multiplying by $NM e^{-d_*pm}$ gives B137's proper-span exponential saving relative to total $Y_q$, since $p\ge2$ or $j\ge2$. Choose the short-relation radius small enough to absorb the same board ball counts.

## Folding and pairing

Use B137 labels with $x$ replaced by $(x,h)$ and fold only $x$. In the overlap calculation shifts preserve $h$. For each small board difference $d$, summing the squared transform of $J=U^{q/2}$ over all hidden letters gives at most
$$
 M\sum_h\left(\sum_x U_h(x)^{q/2}\right)^2
$$
by Parseval. The denominator contains $NM$. After summing output correlations the small-ball bound is its board volume times $\sum_h Y_{q/2,h}^2/(N Y_q)$. Large board weights have the identical noise multiplier and full Parseval bound.

In the pairing take $S$ on the physical group. It is nonnegative and bounded by $\sum_{x,h}U_h(x)^{q-1}$. The uniform first moment before truncation is $Y_q$ by inversion. For discarded mass sum $f$ over hidden letters after bounding $S$ by its maximum, recovering the same small board ball bound with total $Y_{q-1}/Y_q$. In the exceptional second moment the relation fixes the second board from the first. Sum both hidden letters independently after the same maximum bound. The remaining input correlation is bounded by $\sum_d F'(d)^2$ by Cauchy-Schwarz. Thus the error per relation is at most $(1+O(\epsilon))D_2Y_{q-1}^2$. All other pairs use joint uniformity on boards. Young, Markov and the [signed norm inequality](SPECTRAL_MASS.md) on the physical group give the assertion as in B137.

At zero noise the large-weight overlap estimate loses decay and the uniform output step fails. This gives no exclusion of unperturbed B131, no multiplicative parameter subject to W32.3 and no unrestricted bound for C5, keyed C5 codes, G27 or C7. The unperturbed pentagon diagonal is already zero error.
