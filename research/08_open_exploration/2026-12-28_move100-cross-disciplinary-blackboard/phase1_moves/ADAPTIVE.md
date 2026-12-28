# Changing the final two observations reaches 1% on every pair

[ENDPOINTS](ENDPOINTS.md) clears 1% on seven pairs at theta. [SAVINGS](SAVINGS.md) finds a likelihood surplus if one of the other pairs misses. That surplus was computed under a specified law. Transferring it unchanged to a new observation would be unjustified. Here each proposed observation certifies its own likelihood and distance estimates. The switch depends only on a short label known before that observation.

## Theorem

Let $C\subset\mathbb Z_7^n$ be separated, with $M=|C|$ and $M^{1/n}\to R$. Use the kernel $K$ of [SHIFT](SHIFT.md) and $W(x_1,\ldots,x_5)=\prod_{i<j}K(x_i,x_j)$. For ordered codewords put $D_{ij}=\#\{s:\operatorname{dist}(X_{is},X_{js})=2\}$ using cyclic distance. Let
$$
 Z_\rho(C)=M^{-1}\sum_{X_1,\ldots,X_5\in C}
 \mathbf1_{\{\forall i<j,\ D_{ij}\ge n\rho_i\}}
 \prod_{s=1}^n W(X_{1s},\ldots,X_{5s}).
$$
The following thresholds work simultaneously in each row.

| Limiting rate | $\rho_1$ (4 pairs) | $\rho_2$ (3 pairs) | $\rho_3$ (2 pairs) | $\rho_4$ (1 pair) |
|---|---:|---:|---:|---:|
| $R\ge 3.30$ | .0274 | .0116 | .010 | .010 |
| $R=\vartheta(C_7)$ | .02925 | .01315 | .011 | .011 |

For both rows,
$$
 \boxed{\displaystyle \liminf Z_\rho(C)^{1/n}\ge
 L_*(R)=R^4\,\frac{\sum W}{7^5}.} \tag{1}
$$
Thus at hypothetical theta attainment even a 1.1% threshold throughout gives the discrete benchmark, above $0.0089423476$. The [older pinned lower bound](PINNING.md) at 1% was above $0.00891524$ there. The theorem requires neither output overlap nor any assumed capacity lower bound of 3.30. It is conditional on sequences in the stated rate ranges existing. It gives no new bound on capacity. For 1% the [typical tree count](SPLITS.md) at theta is still larger.

## Accounting for a changed channel

Use $P=\pi^{\otimes n}$ for $\pi=W/\sum W$. The first word is uniform in $C$. Each step $i$ extends $H,X$ to $H,X,Y$, where $H$ contains $i-1$ words. Write $q_H$ for the actual conditional distribution of the active word given $H$, and $p_H$ for the corresponding reference. Define
$$
 a_n=\log7-\log(M)/n,\qquad s_H(X)=a_n-n^{-1}\log(q_H(X)/p_H(X)).
$$
Thus $s_\emptyset=0$. Denote the realized $s_{X_1\cdots X_i}(X_{i+1})$ by $s_i$. All estimates below for the sampled tuple hold jointly with probability tending to one, with additive errors $o(1)$ in per-site units. Use $\bar a=\log(7/3.30)$ or $\log(7/\vartheta)$ respectively, so $a_n\le\bar a+o(1)$.

Steps 1 and 2 are unchanged from [HISTORY](HISTORY.md). Its equation (2) gives $s_1\ge-o(1)$ and $s_2\ge-o(1)$. The [center tests](ENDPOINTS.md) give the stated $\rho_1,\rho_2$ with strict slack. The verifier rechecks them using each row's $\bar a$.

At steps 3 and 4 disclose a label $L=L(H,X)$ of polynomial range, described below. On that cell use independent site channels $V(f\mid x)$, depending on history, site and label. The unmodified channel is the one in HISTORY. The modified one has the same support. At a site write $p(x,y)$ for the reference pair given the letter history $h$, $p(x)$ for its marginal, $m(f)=\sum_x p(x)V(f\mid x)$ and $v_f(x)=p(x)V(f\mid x)/m(f)$. Given the product output $F$, disclose greedy pins $U$ as in HISTORY, selected at fixed $H,L$. Draw $Y$ independently from the actual posterior given $H,L,F,U$. In particular $H,Y$ has the old law of $H,X$, and $Y$ has the same label as $X$. This exact property protects all earlier separations.

Let $A=Q(F\mid H,L)/\prod_s m_s(F_s)$, where $Q$ denotes the actual sampling law. Write $B=Q(F\mid H,X,Y)$, a probability here, and
$$
 b_f(x,y)=\frac{p(x)p(y)V(f\mid x)V(f\mid y)}{m(f)p(x,y)}
$$
on supported pairs. Its sum over $f$ need not be one. Write $J=-\log Q(Y\mid H,L,F,U)$ and $P_{\rm aux}=Q(L\mid H)Q(U\mid H,L,F)$. Bayes' rule gives
$$
\begin{aligned}
 ns_i &= ns_H(Y)+\log A+\log B-\sum_s\log b_{f_s}(x_s,y_s)+\log P_{\rm aux},\\
 J &= n(s_H(Y)-a_n)+\log A-\sum_s\log v_{f_s}(y_s)+\log P_{\rm aux}.
\end{aligned} \tag{2}
$$
Indeed multiply $q_H(X)V(F\mid X)$ by $q_H(Y)V(F\mid Y)/(P_{\rm aux}Q(F\mid H,L))$ on the shared label and pins, then divide by $B$ to forget the frame. Both auxiliary surprises are sublinear by counting. No denominator uses a likelihood from a different channel.

## Two local estimates

Write $\langle f\rangle$ for the average over sites of the indicated local function on a sampled tuple. The following estimates use only finite tables. They hold simultaneously over a fixed finite collection of tests. At every node use $r(f)$ with $\sum m(f)e^{r(f)}\le1$.

1. **Distance.** Use $\lambda=4.25$ throughout. Let $w(y,f)$ be the [penalty from ENDPOINTS](ENDPOINTS.md#a-tangent-for-partial-signs), namely $d$ on every full triple plus $c$ on its center, zero on shorter supports. Define the local score
$$
 e(y)=\mathbb E_{f\mid y}[r(f)-\log v_f(y)-w(y,f)]-\bar a-\lambda\rho_3 .
$$
By the sampled surprise bound (2) of ENDPOINTS and the second identity above,
$$
 \lambda(D_{i,i+1}/n-\rho_3)\ \ge\ s_H(Y)+\langle e(Y)\rangle-o(1). \tag{3}
$$
Here $\rho_3=\rho_4$. The same reasoning works for mixed site channels because the slope multiplying the distance is common.

2. **Likelihood with continuation.** For a prescribed next score $f(hx,y)$ (now $f$ denotes a function, and we write $z$ for the frame), choose $g$ with
$$
 \sum_z b_z(x,y)\exp[(g(x,z)+g(y,z))/2]
 \le \exp[(f(hx,y)+f(hy,x))/2]. \tag{4}
$$
Set $k_f(y)=\mathbb E_{z\mid y}[r(z)+g(y,z)]$. Then
$$
 s_i+\langle f(HX,Y)\rangle
 \ge s_H(Y)+\langle k_f(Y)\rangle-o(1). \tag{5}
$$
In particular $k_0$ prices the savings themselves. For the unmodified channel one can use $r=g=0$ for this purpose. At the first two steps we can subtract $\mu\mathbf1_{\rm two}(x,y)$ in the exponent on the right of (4) and then add $\mu D_{i,i+1}/n$ to the right of (5).

For both estimates, $\log A\ge\sum r-o(n)$ by conditional Markov. For (5), test $\log B$ with the product of the summands in (4) divided by its right sides. Conditional on $H,X,Y$ this product divided by $B$ has expectation at most one, even though $b$ need not sum to one. The empirical swap argument of HISTORY removes the symmetrization in probability. Finally the conditional law of the frames given $H,Y$ is the product channel selected by the shared label, yielding the conditional means by concentration. Site choices and table indices used in the swap must be fixed by $H,L$ before the observation.

## Mixing two observations on disjoint sets of sites

At a step record the empirical table of letter histories and active letters in the label. Include the previous step's mask bit in each table cell at step 4. Also record the bin of $s_H(X)$ to precision $1/n$ on a fixed bounded interval. This takes polynomially many labels. One overflow bin on each side suffices. Indeed $q_H(X)<e^{-3n}$ has exponentially small probability by counting, while positive reference conditional probabilities are bounded below by a fixed constant to the power $n$. Thus on typical cells $s_H(Y)=s_H(X)+o(1)$. Scores computed with the binned value have $o(1)$ error.

At fixed $H,L$ choose a fraction $\alpha$ of sites for the modified channel, using the original on the rest. Take a deterministic subset of the nearest integer size such that under $X\mid H,L$ each table cell splits in these proportions up to $o(n)$ with high probability. This exists by averaging a uniform subset and using sampling concentration for each fixed input. For example tolerance $n^{2/3}$ works. Choose deterministically among qualifying subsets by a fixed rule. The same typical split holds for $Y$ by the preserved marginal. Therefore averages of lower scores computed on the two channels interpolate linearly to $o(1)$. This does not assume that the realized distance interpolates continuously. The mask at step 3 can be recovered at step 4 from the retained first three words, since the label and subset rule use only these words. There is no per-site mask disclosure cost.

Use the following elementary rule. Suppose an affine budget $S(t)$ and affine goals $T_i(t)$ on $[0,1]$ satisfy $S(0)\ge0$, $T_i(1)\ge\epsilon$, and
$$
 p_i T_i(b)+(1-p_i)S(b)\ge\epsilon,\quad b=0,1,\quad 0<p_i<1.
$$
At the **largest** $t$ with $S(t)\ge0$ all the goals are strictly positive by a uniform margin. Either $t=1$ or the budget binds. The same conclusion holds when these premises have $o(1)$ errors, by replacing $S(0)$ by its positive part when needed. On exceptional labels use the original channel. This rule interpolates certified lower scores before the draw.

### Choose the last mask first on paper

Use mode 0 for the original channel and 1 for the modified one. For each mode $c$ at step 4 let $\nu_c$ be the largest empirical mean of a distance score $e^c$, and $\kappa_c$ the largest empirical mean of a savings score $k^c_0$. Take maxima separately over the finite witnesses in the certificate, allowing different witnesses on the two parts of the step 3 mask. Include $k^0_0=0$. All these quantities are known from the step 4 label. Use binned savings below, suppressing vanishing errors.

By (3) and (5), for a fraction $t$ of modified sites the affine functions with endpoints
$$
 T_c=s_3+\nu_c,\qquad S_c=s_3+\kappa_c/2
$$
lower bound $\lambda(D_{45}/n-\rho_4)$ and $(s_3+s_4)/2$ respectively. We therefore ask step 3 for
$$
 \begin{array}{ll}
 s_3\ge-o(1),& D:\ s_3+\nu_1\ge\epsilon,\\
 F:\ s_3+.6\nu_0+.2\kappa_0\ge\epsilon,&
 G:\ s_3+.6\nu_1+.2\kappa_1\ge\epsilon .
 \end{array} \tag{6}
$$
Indeed $S_0\ge s_3$ and the last two inequalities bound $.6 T_c+.4 S_c$. The rule above now gives the final distance and $s_3+s_4\ge-o(1)$. A negative $s_4$ alone is harmless.

### Choose the penultimate mask

At step 3, in each mode $b$, form the following bounds by adding $s_2$ to the maximum empirical mean of the indicated local scores. Maximize separately for each row using the supplied witnesses. The step 4 functions in the right column are evaluated at the resulting extended history and new letter.

| Bound | Step 3 score | Step 4 continuation $f$ |
|---|---|---|
| $S_b$ for $s_3$ | $k^b_0$ | zero, with the zero score available in mode 0 |
| $T^E_b$ for $\lambda(D_{34}/n-\rho_3)$ | $e^b$ | none |
| $T^D_b$ for $D$ in (6) | $k^b_f$ | $e^1$ |
| $T^F_b$ for $F$ in (6) | $k^b_f$ | $.6 e^0+.2 k^0_0$ |
| $T^G_b$ for $G$ in (6) | $k^b_f$ | $.6 e^1+.2 k^1_0$ |

For any chosen fraction, paste the two endpoint tests on their respective sets of sites. The resulting right sides in (3) and (5) interpolate to vanishing error by the label split. For $D,F,G$ the continuation on the left of (5) can differ on the two sets. Its mean is bounded **above** by the corresponding combination of step 4 maxima because the previous mask is included in the new type. Thus these affine bounds hold for the actual goals. This argument uses one common channel per site for all the tests. In particular an entropy witness and a savings witness in the same combination must each be valid on that channel.

Here $S_0\ge s_2\ge-o(1)$. The twelve tests below prove, for each $J=E,D,F,G$,
$$
 T^J_1\ge\epsilon,\qquad
 p_JT^J_b+(1-p_J)S_b\ge\epsilon\quad(b=0,1),\qquad
 (p_E,p_D,p_F,p_G)=(.55,.55,.72,.65).
$$
Apply the affine rule with this single budget and four goals. It gives (6) and the distance for pair 34. The preserved marginal at step 4 also gives pair 35. All seven earlier pairs pass by the same deletion argument. All uses of high probability involve only a fixed number of simultaneous estimates, including the ones on labels before the next observation.

### Checking the twelve premises

For each goal the `+` job uses the modified observation directly. Jobs `0` and `1` take the stated weighted sum of two separately valid scores in that mode. Denote the resulting local function by $z$, excluding the common $s_2$. Apply (5) at steps 2 and 1 in reverse order, with continuation $z$ then $k_z$ and the two nonnegative distance prices $\mu_2,\mu_1$. The preceding law is preserved at each deletion, so with high probability before choosing the step 3 mask,
$$
 s_2+\langle z\rangle\ge
 \min_x k_{k_z}(x)+\mu_1\rho_1+\mu_2\rho_2-o(1).
$$
The maxima used above dominate each supplied test. The minimum certified right side before the vanishing error exceeds $0.000098$ at the general thresholds and $0.00145$ at theta. Thus a common positive $\epsilon$ exists, with room to decrease it again for (6).

Finally the sampled log likelihood $\log(Q_5/P)$ is exactly $5na_n-n(s_1+s_2+s_3+s_4)$. On an event of probability tending to one all ten distances pass and the sum of savings is at least $-o(1)$. Changing measure proves (1).

## Replay and audit

[adaptive.py](../checks/adaptive.py) reads [adaptive_dual.txt](../checks/adaptive_dual.txt) and uses [history.py](../checks/history.py) for outward interval arithmetic, factors and the first two distance tests. Histories follow the orientation convention of HISTORY. `V` gives positive decimal weights in row-major order on the original nonzero support. Normalize each row to obtain the modified channel. The other entries use units of $10^{-7}$. Each job begins with three prices. Rows give $r$ in column order followed, for likelihood tests, by $g$ on the nonzero support in row-major order. `E,S,P` denote the step 3 distance, savings and continuation tests. `D` gives the direct step 4 distance test, `U,A` its distance and savings tests for the two blends, and `R` the two earlier recursions. Subtract the log moment from $r$ and an upper bound on the worst positive log violation of (4) from $g$ at each node.

An initial search credited a third price using a whole-word distance on a subset of coordinates. That inference is invalid. The verifier retains the extra nonnegative penalty in the feasibility check, which only strengthens (4), and credits **zero** for it at the root. All displayed margins are after this correction. The numerical optimizer supplies candidate coefficients only. See the [independent review and obstruction to direct interpolation](../phase3_audit/G44.md).


## What equality would cost

The first two steps remain unmodified. For $i=1,2$ define the expected divergence per site
$$
 \Delta_i=\frac1n\left(
 \mathbb E D_{\rm KL}(Q(F\mid H)\Vert m_H)
 +\mathbb E D_{\rm KL}(Q(F\mid H,X,Y)\Vert b_H(\cdot\mid X,Y))\right)
$$
using the normalized product laws of HISTORY at that step. Write $R_n=M^{1/n}$. In fact
$$
 \frac1n\log\frac{Z_\rho(C)}{L_*(R_n)^n}
 \ \ge\ 2\Delta_1+\Delta_2-o(1). \tag{7}
$$
Indeed (2) of HISTORY and the preserved marginal give $\mathbb E s_i=\mathbb E s_{i-1}+\Delta_i-O(n^{-1/2})$ since the pin entropy is at most $\lceil\sqrt n\rceil\log7$. The $s_i$ are uniformly integrable. Their negative parts are bounded by the product reference bound, and for $t>3$ the conditional probability of $-\log q_H(X)>nt$ is at most $7^n e^{-nt}$.

Restrict to the good event of probability $1-o(1)$ used above, on which $s_3+s_4\ge-o(1)$. The normalized count on the left before taking logs is at least the expectation on this event of $\exp(n\sum s_i)$ including its event probability. Apply Jensen conditionally and remove the conditioning from the first two savings by uniform integrability. This proves (7). Equality in exponential rate therefore forces all four expected divergences to be sublinear along the saturating subsequence for every allowed choice of the initial pin rules. The converse is unproved. In particular no universal positive excess follows from (7) alone.

[SATURATION](SATURATION.md) derives the corresponding necessary conditions at the final two draws and identifies the resulting conditional block distributions.
