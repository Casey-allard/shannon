# Localized mixed partners from independent translations

[BRANCHES](BRANCHES.md) allows an unrestricted exterior on small blocks. Here we use the actual Lovász kernel. [B70](../../2026-12-27_move99-configuration-entropy/WALKS.md) permits fixed trees to look like product laws. [B72](../../2026-12-27_move99-configuration-entropy/PARITY.md) shows that a small reset probability can give strongly correlated displacements. We use orthogonality of **each translated code separately**. This avoids transferring the direct quadratic-form comparison of [COMPOSITION](../../2026-12-27_move99-configuration-entropy/COMPOSITION.md) to entries of a two-step walk.

## Statement

Let $C$ be a separated full code of size $M$ in length $n$, $J$ any block of $k$ sites, $k\to\infty$, $\Delta=n\log T-\log M=o(k)$. Allow $k/n\to0$. Write
$$
 u=1/(2\cos(\pi/7)),\quad P=I+uA,\quad
 v=2/5,\quad a=1-2v,\quad N=aI+vA,
$$
where $A$ is cycle adjacency. On $J$ use $K=NP$, elsewhere $P$, and denote the resulting product restricted to $C$ by $W$. Draw $X$ uniformly from $C$ and independently conditional on $X$ draw partners from the row $W(X,\cdot)/r_X$, $r_x=\sum_yW(x,y)$.

For some $c>0$, an entire sample of $\lfloor e^{ck}\rfloor$ partners has the following properties with failure probability $e^{-\Omega(k)}$.

* Relative to $X$ every partner has at least $0.012k$ ones anywhere, at least $0.079k$ twos, **all twos inside $J$**, and no threes. Thus they are genuine localized mixed partners.
* Between any two partners there are at least $0.051k$ twos and $0.063k$ threes **inside $J$**. All their mutual threes are in $J$ automatically. Twos between partners may also occur outside it.
* Relative to each partner the other partners' two-patterns on $J$ have pairwise symmetric differences at least $0.036k$. For three-patterns the corresponding bound is $0.098k$.

One can further prescribe any target for the three-pattern between a first and second partner using $X$ and the entire first partner. The pattern differs from its target in at least $0.014k$ places except with exponentially small probability. This is uniform over rules, not simultaneous over all rules for the same sample.

## Lifting a row by a translation

Write $B$ for distance-two adjacency. On $J$,
$$
 K=bI+c_1 A+tB,\quad b=a+2uv,\quad c_1=au+v,\quad t=uv.
$$
The eigenvalues of $N$ are $a+2v\cos(2\pi j/7)$. At the two modes with negative eigenvalue $P$ vanishes. Thus $0\preceq K\preceq P$ and $K$ retains the constant eigenvalue $7/T$. Consequently $0\preceq W\preceq I$ by code orthogonality. For $f_x=1/r_x$ the constant mode and $2f_xf_y\le f_x^2+f_y^2$ give
$$
 e^{-\Delta}(\mathbb E f_X)^2\le M^{-1}f^\top W f\le\mathbb E f_X,
 \qquad\mathbb E (1/r_X)\le e^\Delta.
$$

Let $D$ be a shift supported on $J$ with independent probabilities $(v,a,v)$ for $(-1,0,1)$ there, law $\nu$. For each fixed shift $d$ define
$$
 h(x,d)=\sum_{y\in C}P^{\otimes n}(x+d,y),\qquad
 \frac1M\sum_x h(x,d)^2\le1. \tag{1}
$$
Indeed write $P^{\otimes n}$ as a Gram matrix of unit vectors. Both $C$ and $C+d$ are orthonormal families. Project the sum over the first onto the second and apply Bessel. This bound works without any loss in the exterior length. The finite measure
$$
 \mu(x,d,y)=M^{-1}\nu(d)P^{\otimes n}(x+d,y)
$$
has $(x,y)$ marginal $M^{-1}W(x,y)$. Divide it by $r_x$ to obtain the experiment, giving each branch its own shift.

Let $Q$ condition a fixed number of branches on an event of probability $e^{-d_*}$ involving the words only. Its divergence from the unconditioned experiment is $d_*$. For any one branch
$$
 D_{\rm KL}(Q_{X,D,Y}\|\mu)\le d_*+\mathbb E_Q[-\log r_X]\le 2d_*+\Delta
$$
by the entropy inequality and the reciprocal bound above. Here divergence against a finite measure uses the log density ratio without renormalization. Put $F=D_{\rm KL}(Q_{X,D}\|{\rm Unif}(C)\times\nu)$. Dropping $Y$ gives $F-\mathbb E_Q\log h\le2d_*+\Delta$. By (1) and the entropy inequality $2\mathbb E_Q\log h\le F$. Therefore
$$
 \boxed{F\le4d_*+2\Delta.} \tag{2}
$$
Adding all the other partners as side information in the conditional shift law given $X$ costs at most $d_*$ more. Indeed their conditional mutual information with this branch given $X$ is at most $d_*$ by the original conditional independence.

## Five possible extreme laws

Assume $d_*=o(k)$. Use the [transcript argument](BRANCHES.md#a-common-reference) for the partners given $X$, obtaining $U$ of entropy $o(k)$ given $X$ that makes their site laws product up to $o(1)$ in mean total variation. By (2), adding $U$ to the conditional shift law still leaves $o(k)$ average divergence for the whole shift. The sum of the site divergences is no larger. Thus at a typical site given $X,U$ the shift distribution is close to $(v,a,v)$.

Write $p_j$ for the conditional probability of offset $Y_i-X_i=j$ and set $s=p_0/b$, $q_\pm=p_{\pm1}/c_1$. The conditional shift law given the words is unchanged since all conditioning and disclosures use only words. At offset zero it has probabilities $(uv,a,uv)/b$. At offset $+1$ it gives zero shift probability $au/c_1$ and positive shift probability $v/c_1$. At offset $+2$ it forces a positive shift. Reflect for the other signs. Equating with the preceding marginal yields, up to $o(1)$ in mean,
$$
 q_++q_-=(1-s)/u,\qquad p_{\pm2}=v(1-us-q_\pm). \tag{3}
$$
The corresponding exact probability vectors form a polygon with vertices
$$
 (s,q_+,q_-)=(1,0,0),\quad(0,1,1/u-1),\quad
 (1/(1+u),1/(1+u),0)
$$
and the last two reflected. Indeed $s\in[0,1]$ and each $q$ is between zero and $1-us$. The allowed interval for $q_+$ at each $s$ changes formula only at $s=1/(1+u)$. Compactness of the simplex gives mean distance $o(1)$ from the polygon when the equations hold with the stated errors.

For any bounded site statistic of the offsets of a fixed number of partners, its conditional mean averaged over $J$ under $Q$ lies between the extreme product means up to $o(1)$. Multilinearity reduces these extrema to vertex tuples. The [interval replay](../checks/branches.py) gives the following strict lower estimates.

| Event at a site | Probability lower bound at vertex tuples |
|---|---:|
| A single offset has absolute value two | 0.079 |
| Two offsets have Lee distance two | 0.051 |
| Two offsets have Lee distance three | 0.063 |
| Indicators of distance two to a common third offset differ | 0.036 |
| Indicators of distance three to a common third offset differ | 0.098 |

These are uniform strict inequalities on finite lists. A failure of exponential suppression below any displayed threshold would give an event with $d_*=o(k)$ along a subsequence contradicting that inequality. For the adaptive target take $Q$ conditioning on failure and use (2) with the first partner as side information for the second. At the at least $(0.079-o(1))k$ expected first twos, the probability of a three to the second partner is between $0.178-o(1)$ and $0.512+o(1)$ in the sense of mean errors. Indeed use (3) with this side information and evaluate on the five vertices. Any target there pays at least $0.178$ up to the same errors, and $0.079\cdot0.178>0.014$.

Finally the one-count uses the [two-sided nonnegative decomposition](../../2026-12-27_move99-configuration-entropy/PATH.md). Replace $c_1$ by $0.09$ and exterior $u$ by $1/2$. We have $b>2(0.09+t)$ and $r=b+\sqrt2t>2(0.09+\sqrt2t)$. The modified total pair weight divided by $M$ is at most $r^k$. Restoring weights on pairs with at most $0.012k$ ones costs at most $(c_1/0.09)^{0.012k}$ since $2u<c_1/0.09$. The resulting base is below $0.979$. Rows below $e^{-0.01k}$ have probability at most $e^{\Delta-0.01k}$, and division on the remaining rows still leaves exponential decay. The union bound over all singletons, pairs and triples proves the claim. This argument does not locate the ones inside $J$.

## A finite estimate with vanishing shift probability

Keep the same definitions but allow $0<v\le 0.4$ and no restriction on $\Delta$. The PSD comparison still holds. If $H$ is the number of mutual threes between two partners, then
$$
 \Pr\{H\le 0.025v^2 k\}\le
 \sqrt{2}\exp\{\Delta/2-0.0002v^2 k\}. \tag{4}
$$
This is useful when $\Delta=o(v^2 k)$ and $v^2 k\to\infty$. The earlier regime $\Delta=o(vk)$ alone does not suffice for this conclusion.

For the first branch use $g_0(d)=\mathbf1_{d\ne0}-[v/(au)]\mathbf1_{d=0}$. For the second, on a site where the first has offset $\pm2$, use
$g_1(d)=\mathbf1_{d=\mp1}-(uv/a)\mathbf1_{d=0}$.
From the exact conditional shift table the respective conditional means given the words are at most the indicators of a first two and a mutual three. For instance on a first-branch offset of absolute value one the $g_0$ mean is zero, and on offset zero it is $v(2u-1/u)/b<0$. For $g_1$ the offset-zero mean vanishes, and a positive contribution requires an opposite nonzero offset.

Under the fresh shift law the means are $v(2-1/u)$ and $v(1-u)$, second moments at most $9.4v$ and $1.7v$, absolute maxima at most $4.1$ and $1.26$. For $\lambda=0.005,0.05$ respectively and $\beta=0.1,0.25$,
$$
 \tfrac12\log\mathbb E_\nu e^{-2\lambda(g-\beta v)}
 \le -\lambda(\mathbb E_\nu g-\beta v)+
  \lambda^2 e^{2\lambda\max|g|}\mathbb E_\nu g^2
 < -c_*v
$$
with $c_*=0.00024,0.004$ respectively, by Taylor's inequality.

Weight the experiment by $r_X$ without normalizing. For the first branch the joint law of $X,D$ then has density $h$ against a uniform start and fresh shifts. For the second branch, retain the first partner as side information under its ordinary row law. The joint measure of start, first partner and second shift again has density $h$ at the start and second shift. Its squared norm is at most one by (1).

On the event of at most $0.1vk$ first twos, Jensen given the words gives conditional expectation at least one for the exponential of $-\lambda\sum_i(g_0(D_i)-0.1v)$. Cauchy–Schwarz and the fresh shift bound therefore give weighted event mass at most $e^{-0.00024vk}$. Otherwise, on the first partner's set of more than $0.1vk$ twos, $H\le0.025v^2k$ allows the second score with cutoff $0.25v$ per selected site. Use the same argument with the set-size restriction inside Cauchy–Schwarz. The weighted mass is at most $e^{-0.0004v^2k}$. Since $v\le0.4$, their sum is at most $2e^{-0.0004v^2k}$. Return to the uniform start by Cauchy–Schwarz with $\mathbb E(1/r_X)\le e^\Delta$, proving (4).

The theorem forces a large family of localized mixed neighbors whose mutual threes are also localized. It gives a **lower** estimate on two-step contacts. It does not establish the missing comparison with an upper estimate in [COMPOSITION](../../2026-12-27_move99-configuration-entropy/COMPOSITION.md) or a new capacity bound.
