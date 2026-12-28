# S2 closes for the six Move 95 blocks

**Written proof.** For the precise continuous relaxation in [Move 95](../../2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md) on $C_7^{\boxtimes d}$, write $k_d^*$ for its supremum and $T=\vartheta(C_7)$. Then

$$
 \liminf_{d\to\infty} k_d^*/T^d\ge 0.591009,\qquad
 \lim_{d\to\infty}(k_d^*)^{1/d}=\sup_d(k_d^*)^{1/d}=T.
$$

B49's finite exclusions hold. B44's original moments miss the fixed-size sums. We take only the [flat pair kernel from S5(a)](../../2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md), then normalize the *triangle* as in Move 95. This gives one feasible point per sufficiently large dimension without assuming product closure, an optimizer or any numerical threshold. These pseudo-moments provide no classical code or quantum strategy.

## Model and upper bound

Use $N=7^d$, $q=T^d$, $W=\mathbb Z_7^d\setminus\{0,\pm1\}^d$. We use [the rescaled constraints](../../2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/checks/verify_move95.py#L501-L526). The even probability row $p'$ is supported on $W$, with convolution matrix $P'$. Put $D'=\operatorname{diag}(p')$, $A=P'[W,W]$, restricting $D'$ likewise in the four smaller tests. The anchored triple $L$ on $W$ vanishes off $i-j\in W$, has row sums $p'$ and is invariant under permuting and reanchoring the three vertices. All data have signed coordinate permutation symmetry. The six PSD tests are

$$
 I+(k-1)P',\quad I-P',\quad
 D'+(k-2)L,\quad D'-L,\quad
 I-D'+(k-2)(A-L),\quad I-D'-(A-L).
$$

Dividing the first matrix by $N$ gives a trace-one Lovász primal with sum $k$, so $k\le q$. We check the full matrices below, including any multiplicity spaces that numerical symmetry reduction might omit.

## A probability row and an exact triangle

Put $s=\cos(\pi/7)$, $\alpha=s/(1+s)=T/7$ and
$$
 g(0)=1,\quad g(j)=-\cos(6\pi j/7)/s\quad(j\ne0),\qquad
 G(x)=\prod_i g(x_i),\quad p_x=\frac{1-G(x)}{N(1-1/q)}.
$$
Indeed $g(j)=\alpha^{-1}\mathbf1_{j=0}-\cos(6\pi j/7)/s$. With unnormalized Fourier transform, $\alpha\widehat g$ equals one except at $\pm3$, where it is $1-7/(2(1+s))\in(-1,0)$. Thus $\sum G=N/q$ and its convolution operator norm is $N/q$. Also $g(0)=g(\pm1)=1$, $-1<g(2)<0<g(3)<1$. Hence $p$ is a probability on $W$, its convolution $P\succeq-I/(q-1)$ and $N\max p\le b/(1-1/q)$ where $b=1-g(2)$ and $1/b>.591009$.

Let $u=p*p$, $c=(\sum p_i u_i)^{-1}$. Uniformly in $i$,
$$
 Nu_i=\frac{1-2/q+(G*G)_i/N}{(1-1/q)^2}=1+o(1),
 \qquad |(G*G)_i|/N\le \eta^d,\quad \eta=\tfrac17\sum g^2<1 .
$$
This is Cauchy–Schwarz. Thus $c/N\to1$. For sufficiently large $d$ take
$$
 p'_i=c p_i u_i,\qquad P'=c(P\circ P^2),\qquad L_{ij}=c p_i p_j p_{i-j}
$$
on the full group first. These formulas give normalization, exact row sums, support and all symmetries directly. In particular $\max p'=O(1/N)$.

## Six checks

Fix $k=\delta q$, $0<\delta<1/b$, so eventually $k>2$.

1. Schur multiply $P+I/(q-1)\succeq0$ by the PSD matrix $P^2$. Then $P'\succeq-c u_0 I/(q-1)$ and $c u_0\to1$.
2. $I-P'$ is a nonnegative weighted graph Laplacian in the sense of its edge weights.
3. Congruence by $\operatorname{diag}p$ gives $L\succeq-c\operatorname{diag}(p_i^2)/(q-1)\succeq-(b+o(1))D'/(q-1)$, since $p_i/u_i\le b+o(1)$.
4. $D'-L$ is a Laplacian by the exact row sums.
5. $\|L\|\le\max p'$ by symmetry and nonnegativity. The fifth block is bounded below by the identity times $1-\max p'-(k-2)(c u_0/(q-1)+\max p')=1-\delta-o(1)$, using $q/N\to0$.
6. On the full group $0\le L_{ij}\le P'_{ij}$ because $p_i p_j$ is one summand of $u_{i-j}$ by evenness. The difference has row sums $1-p'_i$. Its Laplacian restricts to exactly the last block. Taking row sums only after restricting would miss boundary terms.

All six pass. Let $\delta$ approach $1/b$. Integer floors also work. This settles the stated root limit, leaving the ratio limit, higher moment systems and actual capacities separate.

**Checks and controls.** [Interval check](../checks/council.py). On $C_5$ the same formula with frequency 2 has the same Fourier contraction. The known pentagon diagonal and nonlinear keyed fourth power remain feasible as genuine codes. On the Schläfli complement the analogous $S=I+\overline A/2$ has a nonconstant eigenvalue 3, so $I-S$ has eigenvalue $-2$ and this contraction fails. No conclusion on that relaxation for $G_{27}$ or a W32.3 spectral point follows. The construction below the root threshold extends to [many conditioned tests](LOCALIZERS.md).
