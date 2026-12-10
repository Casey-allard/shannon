# Subexponential local lifts attain the rational observer rate

At weight $a=9/16$, the maximum pseudo-objective in the relaxation below has exponential rate **exactly $56/17$**. The relaxation includes every translated observer-load inequality multiplied by up to $k_n$ Boolean literals, where $\log(2+k_n)=o(n)$. It also includes first-order moment PSD. In every dimension the unlifted load rows bound the objective by $(56/17)^n$. The construction below attains that bound up to a factor $\exp(o(n))$. Whether actual quiet codes attain this rate remains open. [Integer packing question](../cycle5_collective/README.md)

The result continues to hold if every valid quiet-packing inequality on at most $r_n$ individual word variables is added, together with its products by up to $k_n$ literals, provided $\log(2+k_n+r_n)=o(n)$. Both the number of inequalities and the choice of their supports are unrestricted. The proof treats the full-support observer rows separately.

## Variables and constraints

The vertices are words in $G_n=(\mathbb Z/7)^n$. A Boolean variable $X_i$ indicates selection of word $i$. Define $k(0)=1$, $k(\pm1)=a$, with all other values zero, and put $K_n=k^{\otimes n}$, $\rho=1+2a=17/8$ and $B=7/\rho=56/17$. A quiet packing is a physical independent set with $\sum_i K_n(y-i)X_i\le1$ at every $y$.

Reduce all products by $X_i^2=X_i$. Impose the bounds $0\le X_i\le1$ and the observer rows after multiplying by any product of at most $k_n$ literals selected from $X_j$ and $1-X_j$. A pseudoexpectation is a normalized linear functional on these Boolean polynomials. Impose positive semidefiniteness on the moment matrix indexed by the constant 1 and all single variables. Maximize $\sum_i\widetilde{\mathbb E}X_i$. The relaxation is formed without a target-cardinality inequality among the rows to be lifted. Summing the unlifted observer rows gives the upper bound $B^n$.

## A pair kernel with quiet support

Let $b=4$, $T=\vartheta(C_7)$ and $M=B^4$. The archived four-coordinate Schrijver certificate gives an even positive-definite function $f$ on $G_4$ with $f(0)=1$, $f\ge0$ and $\sum f=T^4$. It vanishes at every nonzero ternary difference and at a difference with just one nonzero coordinate of circular magnitude two. These are among the zeros checked independently in the archive. Mix $f$ with the point mass $\delta_0$ to obtain a kernel $p$ of mass $M$. This is possible because $1<B<T$ (using $T=7\cos(\pi/7)/(1+\cos(\pi/7))$ and $\cos(\pi/7)>8/9$). All prescribed zeros persist, and $p-\delta_0\ge0$. [Four-coordinate certificate](../cycle4_upper/exception_free_certificates.json) · [Independent exact verification](../../synth/cycle4_review/README.md)

Use the first-nonzero-block construction with this alphabet. With $P_0=1$ on the trivial group, define on $G_4\times G_{4(t-1)}$

$$
 P_t(u,v)=\delta_0(u)P_{t-1}(v)+(p(u)-\delta_0(u))(M/7^4)^{t-1}.
$$

Then $P_t$ has mass $M^t$, value 1 at the origin and is nonnegative and positive definite. In the unnormalized Fourier transform, a nonzero tail frequency leaves only the corresponding Fourier coefficient of $P_{t-1}$. A zero tail frequency gives $M^{t-1}\widehat p$ at the first block frequency. Thus $0\le P_t\le1$ by the two-point principal minor. If a nonzero displacement is entirely ternary, or consists of only one coordinate of circular magnitude two, the first nonzero block is a zero of $p$. Hence $P_t$ vanishes there. [First-nonzero-block recurrence](PAIR_LP.md)

Every pair assigned positive mass by $P_t$ gives a physically quiet two-word code. Indeed physical adjacency was excluded by the ternary zeros. At an observer coinciding with either word only that word is visible. At any other observer two visible words can exceed unit total only if both have Hamming distance one from it, since $a+a^2=225/256<1$. For two distinct physically independent words at distance one from a common observer, their nonzero offsets must be opposite signs on the same axis. This is precisely the excluded pure distance-two difference.

Write $K=K_4$, $R=K*(p-\delta_0)$ with ordinary unnormalized convolution. Then $R(0)=0$ by the ternary zeros. Take a constant

$$L=\max\bigl(1,\max_{z\ne0}R(z)/(1-K(z))\bigr).$$

Since $M\rho^4/7^4=1$, summation on the uniform tail gives

$$
 (K_{4t}*P_t)(y,z)=K(y)(K_{4(t-1)}*P_{t-1})(z)+R(y).
$$

Using $R\le L(1-K)$ inductively yields $K_{4t}*P_t\le K_{4t}+L(1-K_{4t})$ pointwise. For every length $n=4t+h$, $0\le h<4$, set $P(u,v)=P_t(u)\delta_0(v)$ on $G_{4t}\times G_h$. This retains the mass, positive definiteness, normalization and forbidden zeros. Its convolution is multiplied by $K_h$, a factor in $[0,1]$, so

$$
 K_n*P\le K_n+L(1-K_n)
$$

at all lengths with the same constant $L$.

## The local distributions

For brevity put $k_0=k_n$, $r_0=r_n$, and take

$$
 e=\frac{1}{2(k_0+r_0+L+2)},\qquad
 m=1+e(M^t-1),\qquad s=m/7^n .
$$

Set $\widetilde{\mathbb E}1=1$, $\widetilde{\mathbb E}X_i=s$, and for distinct indices set

$$
 u_{ij}=\widetilde{\mathbb E}X_iX_j=s e P(j-i).
$$

Set every moment involving at least three distinct indices to zero. On any set $U$ of at most $k_0+r_0+2$ variables, the restriction is an ordinary probability distribution with the following nonzero candidate atoms:

| Selection inside $U$ | Probability |
| --- | --- |
| Precisely $i,j$ | $u_{ij}$ |
| Precisely $i$ | $s-\sum_{j\in U\setminus\{i\}}u_{ij}$ |
| Empty | $1-|U|s+\sum_{\{i,j\}\subseteq U}u_{ij}$ |

They sum to one. The singletons are nonnegative by $P\le1$ and the choice of $e$. The empty mass is nonnegative for all sufficiently large $n$ because $(k_0+r_0+2)s=o(1)$. The marginals agree on overlaps by their common squarefree moments. Each atom extends to a globally quiet packing by selecting precisely those zero, one, or two words on the full grid. Hence every valid quiet-packing inequality supported on at most $r_0$ variables holds after every permitted literal multiplication, by taking the expectation on the union of the supports. The Boolean bounds follow by the same argument.

## The full-support observer row

Fix an observer $y$ and abbreviate $w_i=K_n(y-i)$. Condition formally by multiplying the row by $Z=\prod_{i\in I}X_i\prod_{j\in J}(1-X_j)$, with $I,J$ disjoint and $|I|+|J|\le k_0$. Contradictory literals make the row zero. We need $\sum_v w_v\widetilde{\mathbb E}[X_vZ]\le\widetilde{\mathbb E}Z$.

* **No positive literals.** The local law gives $0\le\widetilde{\mathbb E}[X_vZ]\le s$ for each $v$, and $\widetilde{\mathbb E}Z\ge1-k_0s$. The left side is at most $s\rho^n=(1-e)(\rho/7)^n+e(\rho/7)^h\le1-k_0s$ for all sufficiently large $n$.
* **One positive literal $i$.** The mass is $s(1-e\sum_{j\in J}P(j-i))$. Subtract its contribution from word $i$ itself. The remaining left side, divided by $s$, is $e\sum_{v\notin J\cup\{i\}} w_vP(v-i)\le eL(1-w_i)$ by the convolution inequality. The remaining right side divided by $s$ is $(1-w_i)(1-e\sum_{j\in J}P(j-i))$, which dominates that bound because $eL\le1-k_0e$.
* **Two positive literals $i,j$.** Their mass is $u_{ij}$ for any negative literals. The two selected words account for the entire conditional load. If $u_{ij}>0$, their total load is at most one by the quiet-pair property.
* **Three or more positive literals.** Both sides vanish.

## First-order PSD and the rate

The singleton moment block is $s[(1-e)\mathrm{Id}+e(P(j-i))_{ij}]$. It is positive semidefinite and has constant row sum $s[(1-e)+eM^t]=sm$. Subtracting the outer product of the mean vector gives its covariance. This retains nonnegative eigenvalues on the subspace orthogonal to constants. On constants the remaining eigenvalue is $sm-7^ns^2=0$. The full moment matrix including 1 is therefore PSD. In particular the formal total size has mean $m$ and second moment $m^2$. The objective satisfies $m\ge e B^{n-h}$, and $\log(1/e)=o(n)$. Together with the summed observer inequality this proves the claimed exponential rate for all lengths.

## A square that fails at the next PSD level

The first-order moments satisfy the cardinality equality at $m$ after multiplying by one literal, since every covariance row sums to zero. For two distinct positive anchors with $u_{ij}>0$, the construction instead gives $\widetilde{\mathbb E}[X_iX_j(\sum_v X_v-m)]=(2-m)u_{ij}$. Lifting a target-cardinality lower row through two positive literals therefore rejects this witness for $m>2$.

Even without a cardinality row, the degree-two moment matrix, indexed through pairs, would require a nonnegative expectation for the following square. Boolean reduction and vanishing distinct triple moments give

$$
 \widetilde{\mathbb E}\!\left[\left(X_i-\sum_{j\ne i}X_iX_j\right)^2\right]
 =s-\sum_{j\ne i}u_{ij}=s(2-m)<0
$$

for all sufficiently large $n$. This identifies the specific three-word information missing from the local lifts. Whether a different level-two PSD witness reaches the same rate remains open.
