# A square coupling two pairs rejects the four-vertex witness

**Decision test.** The [anchored obstruction of Stage 26](../../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_ANCHORED_MOTIF.md) uses exact theta saturation. B44 concerns tests with one anchor. Here we allow a constant factor of slack at every length and mix different pairs in the same square. On the $r=4$ family of [LOCALIZERS](LOCALIZERS.md) the result is **strictly negative** for all sufficiently large dimensions. This rejects that particular completion, even though all the signed degree-one localizers there pass. We have no proof that every completion fails.

Use uniform probability averages throughout. Put $H=1-G$, and write $q=T^d$. Normalize the following even rows separately to have mean square one in the order $0,1,\ldots,6$.
$$
 v=(0,0,1,-1,-1,1,0),\quad
 w=(0,1,1,0,0,1,1),\quad b=(1,1,0,0,0,0,1).
$$
Let $a=v\otimes w\otimes b^{\otimes(d-2)}$ after normalization. Then $Ea=0$, $Ea^2=1$, and $H\ge 1-|g(2)|>0$ on its support because the first site separates. Define $f=a/H$, zero elsewhere. The first site contrasts distances two and three, and all sites after the second are confusable. Thus this test returns to [localized pairs](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) without thinning a code to avoid them.

Consider $Z=\sum_{x\ne y} f(x-y)X_x X_y$ over ordered pairs. If $E_4$ denotes the normalized four-vertex law with density proportional to the product of all six $H$ factors, expansion using its marginals gives
$$
 \mathcal E Z^2=(k)_4 E_4 f_{12}f_{34}+4(k)_3 E_4 f_{12}f_{13}
                 +2(k)_2 E_4 f_{12}^2 .
$$
Write $Z_4=1+o(1)$ for the density normalization before division.

## The term with four distinct vertices

In $Z_4 E_4 f_{12}f_{34}$ cancel the two corresponding factors of $H$. Expand the four remaining $1-G$ factors between the pairs. Any choice of $G$ edges leaving an isolated vertex vanishes by centering $a$. A proper choice without isolated vertices is a matching or a three-edge path. Integrate over opposite leaves incident to different $a$ factors. This gives two convolutions of $a$ by $G$, each of normalized $L^2$ norm at most $1/q$ by [the Fourier calculation](TRACIAL.md). The remaining edge, if present, has magnitude at most one. Cauchy–Schwarz bounds each term by $1/q^2$.

With all four cross edges present, the expectation factors by coordinate. The one-coordinate factor on an unnormalized row $h$ is
$$
 C(h)=\frac{\sum_{i,j,z} h_i h_j\,g_z g_{z+i}g_{z+j}g_{z+i+j}}{49\sum_i h_i^2}.
$$
Choose the two differences and one cross displacement uniformly to obtain this formula. Thus
$$
 Z_4 E_4 f_{12}f_{34}=C(v)C(w)C(b)^{d-2}+O(q^{-2}).
$$
The [interval verifier](../checks/council.py) proves $C(v)>.0219$, $C(w)<-.0531$, $C(b)>.1011$ and **$T^2 C(b)>1.11$**.

## The repeated vertices

For $f_{12}f_{13}$ fix vertices $x_1=x,x_4=z$. The inner average after cancellation is
$$
 H(x-z)\left[(E_y h(y))^2-E_{y,u}h(y)G(y-u)h(u)\right],
 \qquad h(y)=a(x-y)H(y-z).
$$
The first square averages at most $q^{-2}$ before the bounded outside factor, by centering $a$ and convolving. The second term has absolute value at most $4/q$. The remaining $f_{12}^2$ expectation is bounded by a constant since every density factor is bounded by two and $E a^2=1$. Hence only $O(k^3/q+k^2)$ is available to offset the four-edge term.

For $k=\lfloor q/4096\rfloor$ the negative contribution dominates by an exponential factor. The same calculation works whenever $k^{1/d}\to T$. There is no assertion that the same four-vertex distribution comes from the ordered laws with more vertices.

## What a repair must do

Hold the moments through triples fixed. Encode a proposed fourth layer by its normalized ordered array $D$ on separated quadruples (multiply by $(k)_4$ to get Boolean moments). It must have the same triple marginals. Write $\Delta=D-D_4$ where $D_4$ is the original ordered law. Positivity requires, in **every** choice of the two marked sites,
$$
 \sum_{x_1,\ldots,x_4}\Delta(x_1,\ldots,x_4)f_{12}f_{34}
 \ \ge\ (1-o(1))\, C(v)|C(w)|C(b)^{d-2}.
$$
The same array must work for every linear combination, all pairings, and every other square. Ordinary moment positivity for a genuine code is automatic, including the keyed pentagon. The pentagon has only one separating distance, so this specific contrast is unavailable. That observation alone gives no separation theorem for the cycle. The effective question is whether the forced correction can be paid while retaining nonnegative fourth moments, all lower marginals and the full PSD condition. The next section settles the marked tests only. A failure of full completion would still require a proof for variable lower moments before any unrestricted bound.

## Adversarial repair of the entire marked span

The necessary inequalities above **can all be satisfied together**, even for squares of every linear combination of the ordered site choices $f_{ij}$, while preserving the lower moments and all of (1) in LOCALIZERS. The repair below is for $r=4$. It changes the question from one orbit of tests to simultaneous control of the full space of pair coefficients.

Write $v_0=(0,0,1,-1,-1,1,0)$ before normalization. Add the following to the four-word probability **density relative to uniform**, averaging over a uniform site $i$ and the three perfect matchings. In a term with matching $xy|zu$ put $D_\ell(x,y)=\mathbf1_{x_\ell\ne y_\ell}$ and add
$$
 4^{-d} v_0(x_i-y_i)v_0(z_i-u_i)
 \mathbf1_E\ \frac1{d-1}\sum_{\ell\ne i}D_\ell(x,y)D_\ell(z,u).
$$
Event $E$ requires both matched pairs confusable off $i$ and all four cross pairs separated at least three times off $i$. Every triple marginal of this correction is zero by summing the missing letter at $i$. On its support all six pairs are separated, so the original density is bounded below by a positive absolute constant. The corrected density stays nonnegative. The relative change is $O(4^{-d})$. Lower moments and cardinality are unchanged. Fourth-order Boolean probabilities remain nonnegative by the prefix-ratio bounds in LOCALIZERS, with at most a constant multiplier on the fourth-order terms.

For localizers only distinct-pair terms with two pins can change. In the proof of LOCALIZERS the conditional first moments, hence the centering, are unchanged. For each term in inclusion-exclusion the absolute change is bounded by $O(4^{-d} k^2)V$ after dividing by its positive prefix mass. Indeed apply $2|f(x)f(y)|\le f(x)^2+f(y)^2$ to the original nonnegative pair law, then its single marginal estimate with at most two pins. The total change is $o(kV)$ since $k/4^d\to0$. This preserves the proved margin.

For the Gram matrix of the ordered-pair sums divide by $(k)_4$. The correction to a disjoint-pair product can come only from its own matching, since a cross pair separates at least three times. It can come only from the common first marker $i$, since a matched pair separates only there. Hence it is block diagonal in $i$. Temporarily omit the cross condition when evaluating this surviving contribution. The two tails have probability $(3/7)^{2(d-1)}$ to be confusable, and the normalized bulk factors together give $(7/3)^{d-2}$. The first-site averages of $v_0 v/H$ are positive constants as every other difference is confusable. At each second marker $w$ is a positive constant times its nonzero mark. Conditional on confusable tails, these marks are independent Bernoulli variables of mean $2/3$ within and between pairs. The block is therefore a fixed positive constant times
$$
 \frac{(3/28)^d}{d(d-1)}\,R R^\top,\qquad R_{j\ell}=E[D_j D_\ell]\quad(j,\ell\ne i).
$$
Here $R=(2/9)I+(4/9)J$. Restoring the cross condition changes each entry by exponentially little relative to the common prefactor, even after polynomial factors. Each cross difference off $i$ is uniform independently across sites, so the probability of fewer than three separations is $O(d^2(3/7)^{d-1})$ per cross pair. Thus the minimum gain is $\Omega((3/28)^d/d^2)$.

Each original mixed entry is $O(C(b)^d+q^{-2})$. The same proof as for one square uses centering and Cauchy–Schwarz on the two possibly different functions, and all but at most four sites still contribute $C(b)$ in the cycle term. There are only $d(d-1)$ rows and $C(b)<.1012<3/28$. This proves the asserted simultaneous repair. It gives no positivity statement about couplings to the other pair coefficients or the whole degree-two moment matrix.
