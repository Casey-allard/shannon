# Testing unused positions with several coordinates at once

[Contact odds](CONTACT_ODDS.md) changed vectors on occupied words. [Gemini's control](../G164.md#adjudication) shows why one-site vacancies can vanish in ordinary powers. The change here is to **add** a symbol for an exterior packing, allowing a joint vector across all removed coordinates. Its direction can be orthogonal to every label it touches even if those labels meet every product of triples.

Write $T=\vartheta(C_7)$, $q=\cos(\pi/7)$ and use the physical unit vectors $v_a$ of Gram $P=I+A/(2q)$ with common unit handle h along their sum. Thus $\langle h,v_a\rangle=1/\sqrt T$. On a block J of b main sites write $V_z=\bigotimes_{j\in J}v_{z_j}$ and $h_b=h^{\otimes b}$.

## The list seen from outside

Delete J temporarily. For **any** residual vertex y, let $D_y$ be the set of labels z on J of old words whose residual parts are confusable with y, including equality. Define
$$
 \rho(D)=\|\operatorname{proj}_{\operatorname{span}\{V_z:z\in D\}^{\perp}}h_b\|^2.
$$
This is squared distance from a span, with no sign restriction on the coefficients in the span.

**Weighted conclusion.** If capacity equals T there are weighted optimizing families as in [the extremal comparison](CONTACT_ODDS.md#why-the-local-test-is-compulsory) for which, simultaneously for every fixed b, every choice J and every independent set S of residual vertices,
$$
 \frac1M\sum_{y\in S}w(y)\rho(D_y)
 \ \le\ \frac{e^\epsilon}{t^b}-T^{-b}=o(1). \tag{1}
$$
Here $t\uparrow T$, $\epsilon\downarrow0$, M is the original total weight, and w is the product of the old auxiliary weights. In particular the maximum independent weight of vertices failing the span test is $o(M)$ for each fixed b. Finite lists give a positive minimum among strictly positive distances at fixed b. No such uniform minimum in b is assumed.

**Proof.** At stage B allow auxiliary alphabets of at most $K_B=7^B+2^{7^B}$ vertices. For fixed B the old optimization over $n\le L$ and k extra sites of $M t^{-n}e^{-\epsilon k}$ still has a maximizer. Indeed $M\le T^n$ by Bessel. Against the ordinary optimum $A_L$ we still have
$$
 (L-n)\log(T/t)+\epsilon k\le L\log T-\log A_L.
$$
Under equality take L sufficiently large at each B to make $n/L\to1$ and $k\log K_B=o(n)$ as B increases, even as the two parameters approach their limits. Fixing all auxiliary letters retains at least $M/K_B^k$ ordinary words in some fiber. The span conclusion concerns the original weighted optimum, without passing to that fiber.

For $b\le B$ move the block into one auxiliary alphabet. Give the old labels their product vectors and separations. Add one symbol per list D of positive distance, with vector the normalized projection in the definition of $\rho$. Make it separated from the old labels in D. Leave new symbols mutually confusable. Add each y in S with positive distance using its list symbol. This is a code since S is independent and every old-new pair confusable on the residual graph separates on the new symbol. The weight is $M T^{-b}+\sum_S w(y)\rho(D_y)$. Comparing objectives proves (1). This also works when some y already occurs as an exterior.

**Pure conclusion.** Given any sequence of ordinary codes of rate tending to T, keep every message and replace $o(n)$ sites by $o(n)$ ordinary sites in total. For each fixed b, uniformly on blocks J of b untouched sites, all but $o(M)$ messages have their exterior y passing the span test. The exceptional messages may depend on J.

To see this, group messages by their J label x and exterior list D. For a message in such a group, $x\in D$ and $V_x$ is orthogonal to all $V_z$ for $z\in D\setminus\{x\}$ by separation. The best squared overlap with $h_b$ perpendicular to these latter vectors is exactly $T^{-b}+\rho(D)$. For one group use the maximizing unit vector on a new symbol, keeping the old labels for everyone else. Group members already separate outside J. Against the other words require separation from labels $D\setminus\{x\}$, which covers every exterior conflict. Thus the mean log gain equals the group's fraction times $\log(1+T^b\rho(D))$.

Apply the [uniform Bessel procedure](CONTACT_ODDS.md#why-the-local-test-is-compulsory) to blocks of at most B untouched sites, recomputing exterior lists each time. Each gain above $\sqrt{(\Delta+1)/n}$, with $\Delta=n\log T-\log M$, consumes a disjoint block and the sum of gains cannot exceed $\Delta$. For fixed B the number of processing steps is $o(n)$. Realize each resulting alphabet exactly with at most $\binom{7^B+1}{2}$ sites by one coordinate per separated pair. This preserves the lists on untouched blocks. Take B growing sufficiently slowly that both total sites consumed and realization cost are $o(n)$. At termination the finitely many positive-distance types at any fixed b have vanishing total fraction. The one-site tests of Contact odds can be included in the same procedure.

## A stricter ceiling on two-anchor vacancies

In the weighted version take one main site. Let S be an independent packing of exterior vertices free of a specified set of layers, meaning separated from **every** member of those layers. Pass to a subsequence on which its relative weight tends to x. We claim
$$
 x\le \frac1T-\frac{2}{7(1+g_d)}
$$
for two layers at distance d, where $g_d=(q+\cos(6\pi d/7))/(1+q)$. For distance three this is $0.09085197\ldots$, below the [previous comparison](../G163.md#adjudication) $0.10255945\ldots$. With three distinct layers $x=0$.

Use the auxiliary graph H consisting of the seven-cycle and a new symbol adjacent exactly to the specified layers. Use it for S. Keep old labels on old occurrences. For **every** choice of auxiliary unit vectors orthogonal on distinct nonedges of H and unit handle, the weighted sum of squared overlaps with weights $p=(1/7,\ldots,1/7,x)$ is at most $1/T$ in the limit, by optimality and [balance](CONTACT_ODDS.md#local-test-and-missing-rectangles).

For clarity, the dual uses the **opposite** orthogonality convention. Put $r_i=\sqrt{p_i}$. Any PSD matrix X of trace one vanishing on distinct nonedges is the Gram matrix of vectors with squared lengths summing to one. Normalize each nonzero vector and take the handle along the r-weighted sum of the original vectors. Cauchy gives $r^\top Xr\le1/T$. Zero vectors may use private perpendicular directions. By finite SDP duality there is a matrix G of diagonal one, vanishing on edges of H, with $G\succeq Trr^\top$. Indeed the primal has strictly feasible $I/8$, and the dual majorant of $rr^\top$ has constant diagonal at most $1/T$ and free distinct nonedge entries. Increase its diagonal to $1/T$ and multiply by T.

The seven original rays in G have a handle with overlaps $\sqrt{T/7}$ by the PSD inequality. Their Gram minus $(T/7)\mathbf1\mathbf1^\top$ is PSD with trace pairing zero against P, because the Gram vanishes on cycle edges. Hence the remainder lives in the two frequency modes $\pm3$. Constant diagonal forces a scalar multiple of the orthogonal projector there (the sine and cosine of twice the angle are independent of the constant). Thus the seven rays have Gram entries $g_d$, and are points on a circle in a three-dimensional space containing the handle. Any three span this space. Two capture squared handle norm $2T/(7(1+g_d))$ by projecting onto their sum. The new unit ray is perpendicular to the specified rays and needs squared handle overlap $Tx$. This proves the bounds.

## A frequency test that distinguishes the linear control

Let $\zeta=\exp(2\pi i/7)$. In the Fourier representation of P all five frequencies $-2,\ldots,2$ have positive weight, and h is the zero mode. Therefore $h_b$ belongs to the span exactly when some real coefficients on D of sum one satisfy
$$
 \sum_{z\in D}c_z\zeta^{\xi\cdot z}=0\qquad
 (0\ne\xi\in\{-2,-1,0,1,2\}^b).
$$
Indeed the zero mode of each vector is the same nonzero constant. Rescale to fix that coefficient. The mode set is closed under negation, so complex solutions can be averaged with their conjugates. The coefficients need not be probabilities.

Two quick consequences show what coverage alone misses.

* D hits every product of triples. In one coordinate take a polynomial vanishing at the four excluded roots, namely their four linear factors multiplied by $z^{-2}$. Its constant term is a sum of six seventh roots, nonzero since an integer polynomial of degree at most six vanishing at $\zeta$ has all coefficients equal. Multiply across coordinates. If D misses that product, the displayed identity evaluates a nonzero constant as zero.
* For $b\ge1$, $|D|>3^b$. On the characters indexed by $\{0,1,2\}^b$ let $F_z$ be the column of values at z. Then $\sum c_z F_z F_z^*=I$ by taking differences of frequencies. Rank gives the weak inequality. At equality the square evaluation matrix would be invertible with orthogonal columns by multiplying through by its inverse and adjoint inverse. No two columns are orthogonal, since each factor of their inner product is a sum of three seventh roots.

For the [343-word linear code](../checks/contact_odds.py) the five parity columns are $(1,0),(0,1),(1,2),(1,4),(3,1)$. The [checker](../checks/vacancy_span.py) evaluates the ternary sums of the remaining columns after removing one. Each residual list contains at least five labels, and every pair at distance three meets the list. Indeed a label a belongs precisely when the negative residual syndrome minus a times the removed column is a ternary sum. All syndromes occur as ternary sums on a full block, so other product factors never create a vacancy. In every power all single-site distance-three vacancies are empty, even before optimizing occupancy. Five distinct physical rays span by the Vandermonde determinant.

Remove the first two sites instead. For any exterior the list is a translate of the 23 ternary sums of the last three columns. It hits **all 1,225** products of triples. Nevertheless the evaluation matrix on those 23 points using just the 24 nonconstant frequencies has rank 23. Row reduction modulo 29 at the primitive seventh root 16 proves a nonzero minor over the cyclotomic field, since reduction is a ring homomorphism. Translation only scales the columns. Thus **no** choice of coefficients can reproduce the constant mode on this list. The failure holds for every exterior and in every copy of the product code.

This is a test on a deliberately lower-rate family. An intact copy keeps this failure even if other disjoint copies have their exterior labels changed independently. There is no inference that every near-rate code contains such a copy. Under equality a normalized ordinary family must pass for every fixed block size, with the stated per-block exceptions. A sufficient next step for strictness would be a fixed b and positive fraction of failing words on a block among any $n-o(n)$ sites of every near-theta family. In the other direction, passing these tests gives no construction at theta rate.
