# Sparse resets on an actual code force a conditional alternative

[B71](SHADOW.md) drops the original conflicts. We use $P^{\otimes n}[C,C]=I$ **and** its analogue for every smaller positive adjacency weight on the same code. The test below keeps distance three, which is invisible in [PERRON](PERRON.md). [Move 91](../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md) worked on an exact marginal face. We derive a conditional statement on arbitrary fixed blocks from subexponentially large mass at the scale of the reset count. The extra premise is a small fraction of distance-one letters.

## Statement

Use $P,u,w,T$ as in [TILT](TILT.md), $J$ the all-ones matrix and
$$
 L_p=(1-p)P+pJ/T,\qquad p\to0,\quad pn\to\infty .
$$
Call $i(x,y)$ the number of gaps one and $j(x,y)$ the number of gaps two **or** three. Give a pair mass $a_x a_y L_p^{\otimes n}(x,y)$ for a nonnegative unit vector $a$ on a genuine code $C$. Total mass is at most one since $J/T\preceq P$. For uniform weights it is at least $|C|/T^n$. In the expansion over subsets of reset coordinates using $J/T$, all separated letters must occur on reset sites.

Suppose for some such codes and vectors the mass with $i\le\epsilon_n n$ is at least $e^{-o(pn)}$, with $\epsilon_n\to0$. Then on **these same codes** there exist $0<z=o(p)$ and a nonnegative unit Perron vector $f$ of $F=B^{\otimes n}$ restricted to $C$, where
$$
 B=L_p-zA,\qquad \lambda=\|F[C,C]\|=e^{-o(pn)} .
$$
For $x\sim f^2$, a uniform independent $k$-set $S$ of positions with $k$ fixed, and any prefix $b$ on $S$, put
$$
 h_{S,x}(b)=
 \frac{\sum_{y\in C:\ y_S=b} f_y B^{\otimes(n-k)}(x_{S^c},y_{S^c})}{\lambda f_x}.
$$
Then for $R_{ab}=(1+q^{-1}\cos(6\pi(a-b)/7))/w$, $q=\cos(\pi/7)$,
$$
 \mathbb E_{S,x}\max_b\left| h_{S,x}(b)-\prod_{r\in S}R_{x_r b_r}\right|\longrightarrow0. \tag{1}
$$
This removes the small prefix factors from the conditional probability, including the $p/T$ factor for **each** separation, before taking the limit. In particular $R$ must lie in the closure of the Move 91 Gram family, up to normalization. The conditional assertion additionally constrains the same vector on all typical fixed-size blocks.

## Choose the tilt and control shifts

Write the assumed mass as at least $e^{-d_n}$, $d_n=o(pn)$. Choose $z=o(p)$ positive with $d_n=o(zn)$, e.g. $z=p\sqrt{(1+d_n)/(pn)}$. Decreasing the adjacency entry by $z$ costs a factor at most $e^{O(z\epsilon_n n)}$ in reciprocal mass on the indicated pairs. Hence $-\log\lambda=o(zn)$ because
$$
 0\preceq B=(1-p-z/u)P+(z/u)I+pJ/T
 \preceq P-zA,
$$
whose upper majorant tensors to identity **on the code**. The entries of $B$ are strictly positive eventually. Under the probability law $\nu(x,y)=f_x f_y F(x,y)/\lambda$, both marginals are $f^2$, and $\mathbb E_\nu i=o(n)$. Indeed restoring $z$ costs at most $1/\lambda$ in total normalized mass by the code bound for $L_p$, and each gap one increases its factor by a ratio at least $1+c z$ with constant $c>0$. Apply Jensen.

For $v=F^{1/2}f/\sqrt\lambda$ the Fourier law $|\widehat v|^2$ has mean weight $o(n)$. Compare each factor with $P-2zA$. At constant frequency the eigenvalue ratio of this comparison matrix to $B$ is $(w-4z)/(w-2z)\ge e^{-O(z)}$. At the two zeros of $P$ the ratio is two. At all remaining nonconstant frequencies it is at least $1+c'p$ for some $c'>0$ since $z=o(p)$. These are positive ratios. Their product has expectation $1/\lambda$ by the exact code identity for $P-2zA$. Taking logs and applying Jensen gives the claim.

In fact the premise forces $|C|=T^{n-o(n)}$. At least half the Fourier mass of $v$ lies at weights at most $o(n)$ by Markov, on $e^{o(n)}$ modes. Each squared coefficient is at most $w^n|C|/(7^n\lambda)$ by Cauchy–Schwarz on the support of $f$. Use $\lambda=e^{-o(pn)}$ and the theta bound.

As in PERRON, restricting $F^{1/2}$ to rows of $C$ costs $\sqrt\lambda$. A shift supported on $S$ changes $v$ in squared norm by at most four times its Fourier mass meeting $S$. This applies to the Perron optimum **on this one code**. Summing over the $7^k$ shifts and averaging gives
$$
 \mathbb E_{S,x}\|B^{\otimes k}h_{S,x}-\mathbf1\|_\infty^2=o(1).
$$
The column sums of $B$ are $w-2z$, so nonnegativity gives a uniform second moment for $\|h_{S,x}\|_1$.

## Recover even the rare entries

Every fixed moment of $j/(pn)$ under $\nu$ is bounded. Replacing $B$ by $L_{2p}$ multiplies separated entries by two and all other entries by at least $e^{-O(p)}$. Thus $\mathbb E_\nu 2^j\le e^{O(pn)}/\lambda$ by the code bound, giving the moment claim by exponential tails above a sufficiently large multiple of $pn$.

The expected sum of $h_{S,x}(b)$ over prefixes with at least one neighbor of the starting letter equals
$$
 \mathbb E_{\nu,S}\mathbf1_{\{\text{some gap one in } S\}}
 \prod_{r\in S} B_{x_r y_r}^{-1}.
$$
For a fixed pair, designate one of the $k$ positions as a gap one, at bounded inverse cost. The remaining factors cost a constant each or $T/p$ on one of $j$ sites. Counting ordered choices without replacement, bounding the numerator by sampling with replacement and using $(n)_k\sim n^k$, gives the upper bound
$$
 C_k\,\mathbb E_\nu\left[\frac{i}{n}\left(1+\frac j{pn}\right)^{k-1}\right]=o(1)
$$
by Cauchy–Schwarz. This is where positivity on **both** kinds of separated letters matters.

For a starting letter $a$, the five columns of $P$ outside $a\pm1$ are independent. A null vector would have only frequencies $\pm3$ and vanish at both omitted positions, impossible for a nonzero real sinusoid on seven points. The corresponding restricted tensor therefore has a fixed left inverse. The vector $R_{a,\cdot}$ vanishes at the two neighbors and solves $P R_{a,\cdot}^\top=\mathbf1$ by the Fourier formula. Replace $B$ by $P$ on the fixed block using the bounded first moment, remove the neighbor entries using the previous estimate, and apply the left inverse. This proves (1). It even holds in mean square. The error is at most $C_k(1+Y)$ for $Y=\|B^{\otimes k}h-\mathbf1\|_\infty$ with second moment $o(1)$. Split at $Y=1$ and use the first moment on the bounded part.

## What this forces

For a typical single axis, let $G$ be the Gram of the seven slices of $f$ in the exterior kernel $B^{\otimes(n-1)}$, divided by $\lambda$. Then $G_{ab}=\pi_a R_{ab}+o(1)$ with $\pi_a$ the $f^2$ mass at letter $a$, by (1). Symmetry and connectivity through gaps two force $\pi_a=1/7+o(1)$. Thus $7G\to R$. The same argument works for every fixed $k$ with $7^k$ and $R^{\otimes k}$, since changing one coordinate by two connects the product.

These are Gram matrices of nonnegative combinations of tensor powers of $P$. Indeed $P$ is immediate, $I$ is obtained from seven independent tags in a sufficiently long power (already two letters using $\{0,2,4\}^2$ suffice), and $J/T$ by repeating a scaled single vector. Sums use separate orthogonal tags, with padding by a common letter, and tensor products preserve the representation. Apply this to the decomposition of $B$ above. Normalizing the trace instead gives the trace-one convention. Mere inclusion of tensor powers in the closed Gram family would already follow from inclusion of $R$. The extra evidence is the **common code and conditional formula**.

Moreover for each signed $d\in\{\pm2,\pm3\}$ the number $N_d$ of differences $y_r-x_r=d$ satisfies
$$
 \frac{N_d}{pn}\ \longrightarrow\ R_{0d}/T
$$
in mean square under $\nu$. Use (1) at $k=1,2$ for the first and second factorial moments with the factors $p/T$ restored. The diagonal contribution vanishes since $pn\to\infty$. In total $j/(pn)\to1-1/T$.

## The alternative and its limit

If the premise is impossible along every sequence, there are fixed $\epsilon,c,p_0>0$ and $K$ such that for all $0<p<p_0$ and $pn>K$ the mass with $i\le\epsilon n$ is at most $e^{-cpn}$, uniformly on codes and unit weights. Otherwise taking $\epsilon=c=p_0=1/m$, $K=m$ along failures gives the premise. Exclusion of $R$ from the closed Gram family would suffice. On a hypothetical theta-rate family choose $pn$ growing faster than the log deficit. Uniform weights then force contacts with linearly many ones and $O(pn)=o(n)$ separations by the same exponential tail argument. This is a different scale from [PARTNERS](PARTNERS.md), which requires counts proportional to the chosen block.

Neither exclusion of the Gram limit nor impossibility of the long contacts is proved. In particular the first alone would not establish strictness. On the pentagon, an optimal diagonal square and its products have the physical complement representation by relabeling, so a universal rank or positivity contradiction would fail that control.
