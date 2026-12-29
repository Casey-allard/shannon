# Comparing channels without a global code

[Five-note laws](FIVE_WINDOWS.md) · [Physical comparison](RESISTANCE.md) · [G105](../G105.md#adjudication)

B6 warns that positivity after permuting tensor slots need not survive taking products. We compare one site at a time. Exterior factors are sums of **nonnegative** columns times their transposes on small supports, and each comparison uses the full remaining lists. The local laws need not glue to a physical code. This tests an entire family of delayed-split models suggested in G105.

## A five-letter inequality for nonnegative inputs

Take jointly distributed nonnegative $x_j$ on each five-arc with consistent pairs and finite second moments. Let
$$
 a=2/\sqrt{161},\quad b=1/4-a/8,\quad e=1/4-a/2,\quad
 \kappa=(\sqrt{161}-1)/16=.73053609\ldots .
$$
In arc order let $z=x_0+x_4$, $d=x_1-x_3$, $m=x_2$. Then
$$
 Q=a z^2+a(x_0-x_4)d+(a/4)d^2+(b^2/a)m^2-2bzm+2e(x_1+x_3)m
 \ge a(z-|d|/2-bm/a)^2.
$$
The difference is $a[(x_0-x_4)d+z|d|]+m[2e(x_1+x_3)-b|d|]\ge0$. Sum expectations over the seven arcs. Terms of cyclic distance three cancel between ordinary distances three and four. Coefficients by cyclic distance are $5a/2+b^2/a=\kappa$, $2a+4e=1$, $-a/2-4b=-1$, and zero. Thus
$$
 \sum_j\mathbb E[x_j x_{j+2}-x_j x_{j+1}]\le\kappa\sum_j\mathbb E x_j^2. \tag{1}
$$
A cutting-plane calculation on Wick suggested the form. The displayed proof and independent review need no solver. Optimality is not asserted.

## Entropy transfer

For arbitrary nonnegative masses $\lambda_j$ on these arcs use $x_j(v)=1-\exp(-v\lambda_j)$. Integrating products against $dv/v^2$ on $(0,\infty)$ gives the homogeneous binary entropy $G(\lambda_i,\lambda_j)$ of RESISTANCE. Indeed write each factor as $\int_0^\lambda v e^{-vr}dr$, then integrate $1/(r+r')$ over the rectangle. Compare [Fuglede and Topsøe on Hilbert embedding](https://web.math.ku.dk/~topsoe/ISIT2004JSD.pdf). Here pointwise nonnegativity of the coordinates is essential.

There is a small strict gain in this integral, supplied by independent review. Normalize $\lambda_2=1$ by homogeneity, the zero case being trivial. If either adjacent mass exceeds .001, the remainder above integrates to at least $(2e-b)G(1,.001)>.0006$. Otherwise for $6\le v\le24$,
$$
 1.45<(b/a)m+|d|/2<1.48.
$$
If $z(v)\ge1.39$, then $z(2v)\ge1+2(.39)-(.39)^2>1.62$ by $x_j(2v)=2x_j(v)-x_j(v)^2$ and concavity. At one of $v,2v$ the squared discrepancy is therefore at least $.06^2$. Integrating $Q(v)+Q(2v)$ for $6\le v\le12$ shows $\int Q(v)dv/v^2\ge a(.06)^2/36>10^{-5}$. Restoring scale, (1) gives
$$
 \sum_j\mathbb E[G(\lambda_j,\lambda_{j+2})-G(\lambda_j,\lambda_{j+1})]
 \le 2C\sum_j\mathbb E\lambda_j,\qquad C=\kappa\log2-5\cdot10^{-6}.
$$

Let $M>0$ be the total inclusion mass. Fix a mask of $k$ active sites. At each active observation use a pair of letters of distance one or two, with each of the seven such pairs indexed once. Use singleton letters elsewhere. For each output draw the corresponding local packing, giving each retained word mass equal to its probability of that packing divided by $2^k M$. This is a probability law by counting the outputs containing each word. If $L$ is the size of a local packing, the entropy of the word given the output and packing is the sum of $\mathbb E[L\log L]/(2^k M)$ over outputs.

Replace one adjacent channel by a distance-two channel. For fixed exterior output let $\lambda_j$ count words above letter $j$ in the exterior box. These counts have exactly the required joint laws on five-arcs. A pair list has size $\lambda_i+\lambda_j$. The single-letter terms cancel because each letter occurs twice. The entropy increase is at most $C$, since the sum over exterior outputs of $\sum_j\mathbb E\lambda_j$ is $2^{k-1}M$. All adjacent channels give lists of size at most one, hence final sign ambiguity is at most $kC$.

Now draw a center and a local triple-box family, giving each retained word mass equal to its family probability times $K_n(z-x)/(Ms^n)$. This plants a word under ordinary $W$ noise. Given the mask of changed sites the posterior is uniform on the corresponding restricted list. Restriction consistency gives precisely the experiment above and the larger family supplies no additional information given the list. On the other hand, entropy before revealing the mask is $\mathbb E_{\rm planted}\log F_z+nt\log(1/u)$, where $t=2u/s$. The first term is at least $\log(M/T^n)$ by Jensen under size bias. Thus
$$
 H(\mathrm{mask}\mid z,\mathrm{family})\ge\log(M/T^n)+nt(\log(1/u)-C).
$$
The last coefficient exceeds .04339 nats per site. In particular a construction making the mask deterministic has root at most $7/(1+2e^{-C})<3.175$ after optimizing the symmetric noise as in FIRST_MASK. This covers arbitrarily thinned laws with no simultaneous adjacent pitches even just inside triple boxes. An exact tensor of the one-letter theta pair table with zeros whenever any pitch pair is adjacent has this defect. A perturbation must restore substantial mask ambiguity. The inequality does not show this is impossible.

## Quadratic transfer

Write $\beta=B(0)$, $\ell=B(1)$, $\gamma=B(2)$ and $D(v)=\beta I+v\ell A_1+\gamma A_2$ for $0\le v\le1$. Let
$$
 \rho=\beta+2\gamma\kappa,\qquad v_*=(\rho/2-\gamma)/\ell .
$$
Then (1) says that $\rho(I+A_1/2)-D(v_*)$ gives nonnegative expected quadratic form under every such local law. Both compared matrices split into nonnegative outer products on at most three consecutive sites. For $D(v)$ use interpolation between $B$ and the singleton and distance-two factors of NEIGHBORS. Tensor telescoping is valid: fix each exterior column product, contract the local occupancy indicator against it, and use (1) on the resulting nonnegative five-arc variables. The last adjacent kernel evaluates to $M$ by separation. Consequently for pair matrix $P$,
$$
 \langle P,D(v)^{\otimes n}\rangle/M\le\rho^n
 \quad(0\le v\le v_*),\qquad
 \rho<.97916,\quad v_*>.6531.
$$
At $v=0$ the physical estimate is sharper. This argument is specific to the five-arc overlap geometry of seven. The pentagon has a different alias of distance four, and W32.3 and Haemers controls have no such coordinate assumption.

## Recovering the physical first-order slope

The previous bound uses a fixed suppression. There is a stronger test close to the original kernel. In the notation of [NEIGHBORS](NEIGHBORS.md), put $D_t=B-tA_1$, $K_t=K-tA_1$, $J=K-B$, $0\le t\le\ell$ and
$$
 R=\langle P,D_t^{\otimes n}\rangle/M,\qquad g(t)=-\log R.
$$
Then **even without global positive semidefiniteness of $P$**,
$$
 g(t)/n\ge [2(1-u)/s]t-O(t^{3/2}).
$$
This gives the same exponential lower tail below $0.221917\ldots$ for the fraction of adjacent sites in a squared redraw when $g(0)=o(n)$. Thus the adjacent-site test alone cannot distinguish global extension from five-window consistency.

Here are the changes needed to the physical proof. In FIVE_WINDOWS notation both $J$ and $D_t-\epsilon J$ are sums of translated outer products on five-arcs for a common $\epsilon>0$. For $t=0$ put $h=2q+1/2$. The multiplier of the latter is
$$
 (c+q)^2[1/(q^2s)-2\epsilon Dh+\epsilon Dh(1+c)+\epsilon D(1-c^2)].
$$
Choose $\epsilon$ small enough for the constant to be nonnegative. The last two polynomials are squared magnitudes of filters of spans one and two, up to constants. Multiplication by $(c+q)^2$ increases the span by two. At $t=\ell$ use the singleton component $I/s$ and
$$
 I/s-\epsilon J=(1/s-\epsilon s)I+\epsilon u\Delta^t\Delta+\epsilon B.
$$
Interpolate. This only needs local squares, without a global Fourier measure.

Write $L_i(H)$ for replacement of factor $i$ of $D_t^{\otimes n}$ by $H$ in the pairing, divided by $MR$. Expand each factor as $(D_t-\epsilon J)+\epsilon J$. By local positivity the normalized contributions form a probability distribution on marked subsets, marking the second summand. The number $N$ of marks has mean $\epsilon\sum_i L_i(J)$ and $\mathbb E(1+1/\epsilon)^N=1/R$ because replacing all factors by $K_t$ gives $M$. Thus $\sum_i L_i(J)=O(g(t))$ by Jensen.

Fix a site and split the other $D_t$ factors into **nonnegative** columns as in the quadratic transfer. For each exterior column contract the indicators to seven nonnegative masses $y_j$ with only five-arc laws. In the following estimates integrate over these laws and sum over columns with measure divided by $MR$. Total integrated squared norm is at most $1/\beta$ by entrywise positivity. To assemble a comparison vector, glue the five consecutive windows on the unrolled string $0,1,\ldots,8$ by conditional sampling given the previous four entries. Positions 7 and 8 are new copies of 0 and 1. The procedure preserves each of these five windows exactly.

On the nine entries take the six successive differences of the seven interior convolutions by $(u,1,u)$. The integrated sum of their squares is $O(L_i(J))$ by the strictly positive first-difference coefficient of FIVE_WINDOWS. This six-row linear map has independent rows by its nonzero leading coefficient. Its kernel is exactly the span of the constant and the two real third harmonics, which are seven-periodic. By finite-dimensional norm equivalence, squared distance to that kernel has integral $O(L_i(J))$. In particular the two repeated entries differ from their originals by this amount in mean square. For the nonnegative vector $Y$ of the first seven entries, integrated $Y^t JY$ is $O(L_i(J))$ by the same distance estimate. Integrated $Y^t A_1Y$ and $Y^t D_tY$ differ from $L_i(A_1)$ and 1 respectively by $O(\sqrt{L_i(J)})$ by Cauchy–Schwarz on the wrap terms. No consistency of the glued laws across different exterior columns is needed.

The one-site harmonic estimate in NEIGHBORS, homogeneously scaled, gives
$$
 Y^t A_1Y\ge [2(1-u)/s]Y^t D_tY-O(\|Y\|\sqrt{Y^t JY}).
$$
Integrating and summing yields $g'(t)=\sum_i L_i(A_1)\ge 2n(1-u)/s-O(\sqrt{ng(t)})$. Monotonicity and integration give the claim. For the tail, weight pairs by $P_{xy}B_n(x,y)/(MR(0))$ and use the generating function $\exp(g(0)-g(t))$ of $(1-t/\ell)^{N_1}$ as in NEIGHBORS. For near-target $M$, FIVE_WINDOWS gives $M/T^n\le R(0)\le1$.

The local square decompositions, mark accounting and unrolled recurrence were independently audited. These steps circumvent the undefined covariance in G105. They do not assert that the original laws on seven positions can be glued exactly.

## Exponential list bounds without any global realization

For $1<p<2$ replace $G$ by $G_p(a,b)=(a+b)^p-a^p-b^p$. It too is a nonnegative inner product:
$$
 G_p(a,b)=\frac{p(p-1)}{\Gamma(2-p)}
 \int_0^\infty (1-e^{-va})(1-e^{-vb})\,\frac{dv}{v^{p+1}}.
$$
Integrate the mixed derivative $p(p-1)(a+b)^{p-2}$ using the gamma integral. Apply (1) and use $G_p(a,a)=(2^p-2)a^p$. The increase in the sum of list powers when switching a site is at most $\kappa(2^p-2)\sum_j\mathbb E\lambda_j^p$. The old sum is at least $2\sum_j\mathbb E\lambda_j^p$. This works at $p=2$ directly. Set $b_p=1+\kappa(2^{p-1}-1)$.

For uniform center and ordinary unweighted local family write $F_m=u^{|m|}L_m$ for the weight of all words with mask $m$. The all-adjacent experiment has lists of size at most one, so by switching exactly the sites of each mask and summing,
$$
 \mathbb E\sum_m F_m^p
 \le \frac M{7^n}\sum_m(2u^p b_p)^{|m|}
 =\mu\left(\frac{1+2u^p b_p}{s}\right)^n,\qquad \mu=M/T^n.
$$
Under the planted law the success probability of any list of at most $\exp(nh)$ masks, chosen using the center and family, is bounded by
$$
 \mu^{1/p-1}\left(e^{(p-1)h}\frac{1+2u^p b_p}{s}\right)^{n/p}.
$$
Use Hölder on the list and Jensen. For $\mu=e^{-o(n)}$ the probability is exponentially small whenever $h<t(\log(1/u)-\kappa\log2)$ by the right derivative at one. This proves the exponential version below .043395 nats even though the entropy-only constant is slightly stronger. For genuine codes use the optimal single-site ratio in RESISTANCE in place of $b_p$ and recover .056629 nats.

At $p=2$ the bracket without the list exponent is exactly $\rho$. For the squared tilt the list success is at most
$$
 \sqrt{e^{nh}\rho^n/R(0)}
$$
by Cauchy–Schwarz against the total weight $F$, using $\mathbb E F^2=\mu R(0)$. This gives the smaller threshold $-\log\rho$ at near-target density without a local version of the CLUES change-of-measure estimate. The higher-moment argument for a single global vector cannot just be applied to a different random family in each box.
