# A deterministic upper bound for linear extensions of archived blocks

Every edge-free linear code obtained by adjoining arbitrary columns to a direct sum of the two Stage 26 five-check blocks or the 18 Stage 25 five-check blocks has size per coordinate at most **3.2352395894**. The exact expression appears below. The restriction concerns the parity-check matrix, so this result leaves the unrestricted linear and nonlinear capacities open.

The inputs come from revision `148ebd4aa26525532e29b6c2f797df23f8fcdcbe`. At revision `09bb3ac06cec76449d3bd240378c6509c1dc38ef`, Stage 26's dual desk added a random full-code sixth-moment estimate, a finite two-column exchange example, and a rank-perturbation estimate for the Hellinger affinity. The argument here exploits the quotient graph of the prefix block and applies to every choice of remaining columns, including dense and repeated columns. The seven rational certificates below establish only the upper bounds on the quotient theta values needed by the argument. [Stage 25 quotient computations](../../../04_specialized_attacks/stage25_theta_c7/primal/CYCLE9_REPORT.md) · [Stage 26 input blocks](cycle1_cert_out.json) · [Stage 26 full-code moment analysis](CYCLE2_REPORT.md)

## Quotient inequality with an edge allowance

Let $A_j=\{0,1,-1\}^j\subset\mathbb F_7^j$, let $H=[B\mid N]$ have $d$ rows, $b$ prefix columns and $m$ suffix columns, and put $n=b+m$. Write $S=BA_b$ and $Q_B=\mathrm{Cay}(\mathbb F_7^d,S\setminus\{0\})$. Write $e=|\ker H\cap A_n|$, **including zero**. Set $\theta=\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$ and $R=\log_7\theta$.

For every such matrix,
$$
(7/\theta)^m\ \le\ e\,\vartheta(Q_B).
$$

To prove this, let $D=\{z\in A_m\setminus\{0\}:Nz\in S\}$. For each $z\in D$, choose $u\in A_b$ with $Bu=-Nz$. Distinct $z$ produce distinct $(u,z)\in\ker H\cap A_n$, hence $|D|+1\le e$. Greedily color the graph $\mathrm{Cay}(\mathbb F_7^m,D)$ using at most $|D|+1$ colors. On each color class $U$, adjacent vertices in $G=C_7^{\boxtimes m}[U]$ have a difference $z\in A_m\setminus D\setminus\{0\}$, so their images differ by $Nz\notin S$. Since $0\in S$, the images are distinct. Thus $N$ maps $G$ homomorphically into $\overline{Q_B}$ and Lovász monotonicity gives $\vartheta(\bar G)\le\vartheta(Q_B)$. Deleting the edges between color classes from $\overline{C_7^{\boxtimes m}}$ can only increase $\vartheta$ and produces a disjoint union, over which $\vartheta$ adds. Finally, vertex transitivity and strong-product multiplicativity give $\vartheta(\overline{C_7^{\boxtimes m}})=7^m/\theta^m$. These facts yield the inequality, including $m=0$.

If $B=\bigoplus_i B_i$, its ternary syndrome set is $\prod_i B_i A_{b_i}$, so $Q_B$ is the strong product of the individual quotient graphs. If the direct sum occupies a subspace of codimension $s$ in the syndrome space, $Q_B$ is a disjoint union of $7^s$ copies of that product. Consequently $k$ certified five-check, ten-column blocks embedded as a direct sum in $d$ syndrome coordinates yield
$$
d+\log_7 e\ \ge\ (1-R)n + [4-10(1-R)]\,k .
$$
All other columns can be placed in $N$. More generally the contribution per block of rank $d_i$ and width $b_i$ is $d_i-\log_7\vartheta(Q_{B_i})-(1-R)b_i$, with $Q_{B_i}$ taken on its column span.

There is an extension to intersecting block spans. Suppose the selected prefix is an arbitrary linear image of the direct sum of the certified blocks, and its column span has dimension $d_0=5k-r$. Write $p$ for the surjection from the formal $5k$-dimensional sum onto that span. The true syndrome set is the image under $p$ of the product syndrome set. Take any section of $p$. If a difference of two points in the image is outside the true syndrome set, every difference of lifts is outside the product syndrome set. Thus the section maps the complement of the image quotient graph homomorphically to the complement of the product quotient graph. The image quotient has theta at most $7^k$. Including the $7^{d-d_0}$ disjoint ambient cosets subtracts exactly $r$ from the right side of the displayed bound. The rank loss here measures relations between block syndrome spaces under a common map. A perturbation acting on individual digit representations need not have this form.

For $d=5k$, $b=10k$, and $e=1$, this gives $m/k\le t=1/(1-R)\approx2.6061939061$. Full row rank gives $|\ker H|=7^{5k+m}$. Since $(5k+m)/(10k+m)$ increases with $m$, the promised bound is
$$
|\ker H|^{1/n}\ \le\ 7^{(5+t)/(10+t)}\approx 3.235239589301 .
$$
At the critical rate $d/n=1-R$, the defect inequality forces $\log_7 e/n\ge [4-10(1-R)](1-R)/5\approx0.01250766189$. The archive's full NL-1 edge allowance is $0.075756n$ on the base-seven logarithmic scale. The gap between the two exponents remains.

## Subspaces contained in the ternary syndrome set

When $S$ contains a linear space $L$ of dimension $\ell$, its cosets are cliques in $Q_B$, whence $\vartheta(Q_B)\le 7^{d-\ell}$. There is also a direct proof for pure codes. If $\pi$ denotes the quotient by $L$, every ternary edge in $\ker(\pi N)$ lifts to a ternary edge of $\ker H$. Thus $\ker(\pi N)$ is an independent linear code in $C_7^{\boxtimes m}$ when $e=1$.

The Stage 26 convention acts on a column vector by $[I\mid M^T]$. For the first archived matrix, the 122 holes all avoid $\ker(0,0,1,1,2)$. For the second, the 152 holes all avoid $\ker(1,0,0,5,1)$. In the reverse orientation $[I\mid M]$, the numbers of holes are 128 and 174 and valid normals are $(1,0,0,1,0)$ and $(1,0,1,0,0)$. Each of these conclusions follows by exact enumeration.

Eleven of the 18 archived Stage 25 matrices also admit a hole-free hyperplane. For the other seven, enumerating all $(7^5-1)/6$ normalized hyperplane normals finds none. The certificates in the next section give a uniform quotient-theta bound for these exceptions.

## Exact Fourier certificates for seven quotient graphs

For an archived exceptional matrix, write $Z=\mathbb F_7^5\setminus S$. The supplied nonnegative integers $w_a$ and nonzero characters $a$ define
$$
f(x)=1+10^{-8}\sum_a w_a\cos(2\pi\langle a,x\rangle/7).
$$
This function is positive definite and has average 1. The verifier uses rational isolating intervals for the three ordered roots of $8z^3+4z^2-4z-1=0$ to show $|f(x)|\le10^{-4}$ for every $x\in Z$. Define $g=f-f\mathbf1_Z+(|Z|/10^4)\mathbf1_{\{0\}}$. Under the unnormalized Fourier transform the correction $-f\mathbf1_Z$ has absolute value at most $|Z|/10^4$ at every character, and the impulse at zero adds exactly that amount at each character. Hence $g$ is positive definite, vanishes on the holes, and has average at least 1. The Gram matrix $g(x-y)/g(0)$ gives an orthonormal representation with equal handle overlap. Specifically the normalized sum of its vectors has squared overlap $\mathrm{avg}(g)/g(0)$ with each one. It follows that $\vartheta(Q_B)\le g(0)/\mathrm{avg}(g)\le g(0)$.

The table entries are terminating rational upper bounds obtained by integer arithmetic. LP-assisted discovery produced the raw weights. The inequalities below can be checked independently of an LP solver.

| Archived matrix | Holes | Certified upper bound |
|---|---:|---:|
| random_1 | 122 | 4.23990907 |
| random_4 | 380 | 5.30440515 |
| random_5 | 276 | 5.75222127 |
| random_6 | 242 | 5.11667718 |
| random_11 | 354 | 5.40659864 |
| cyclic_k3 | 496 | 6.61269152 |
| cyclic_k9 | 250 | 4.51323570 |

[Archived Stage 25 matrices](../../../04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_10_5_batch_out.json) · [Integer weights](cycle2_block_fourier_weights.json) · [Standard-library verifier](verify_cycle2_block_compression.py)

## Scope of rank stability and next discriminator

If the change to prefix columns factors through the old syndrome map, so that $B'=(I+J)B$ and $\mathrm{rank}(J)\le r$, their ternary image contains $(I+J)L$ of dimension at least $\ell-r$. Arbitrary rank-$r$ changes to $B$ need a separate argument. For $u,v\in A_3$ take $B_0(u,v)=(u+2v,0)\in\mathbb F_7^4$, whose image is $\mathbb F_7^3\times\{0\}$. The rank-one change $B_1(u,v)=(u+2v,\sum_i u_i)$ has 637 ternary images and exactly 14 full projective lines. For all 91 pairs of these lines a point of their span is absent. The maximum dimension of a contained subspace drops from 3 to 1. This test concerns the syndrome sumset. The archive's rank estimate for $F(M)$ concerns another observable.

The missing implication for unrestricted linear capacity is a structural one. Does near-critical rate together with an unusually large full-code sixth moment force a prefix with a positive *linear-in-$n$* total contribution $\sum_i[d_i-\log_7\vartheta(Q_{B_i})-(1-R)b_i]$, or a different obstruction to edge freedom? There is an exact limitation on bounded-width extraction. If each tested block has fewer columns than the minimum nonzero Hamming weight of $\ker H$, its columns are linearly independent. Its quotient graph on its span is then isomorphic to $C_7^{\boxtimes b_i}$, so its contribution is exactly zero. To treat families of growing primal minimum distance, the proposed test needs growing block widths or an independent proof ruling those families out. For pilot experiments, separate samples whose large moment comes from a few short blocks from samples whose moment persists after every such block is shortened. The rank-one example gives a concrete falsification test for proposed stability arguments.

### A separate rank estimate for Hellinger affinity

Use the Stage 26 convention $q(t)=\frac5{7}|5^{-1}\sum_{a\in S}\exp(2\pi i at/7)|^2$ with $S=\{-2,-1,0,1,2\}$. Its unnormalized Fourier transform is $\widehat q(j)=|S\cap(S+j)|/5$, whose entries are $(1,4/5,3/5,3/5,3/5,3/5,4/5)$. Set $Q=q^{\otimes d}$ and $F(M)=\sum_x\sqrt{Q(x)Q(Mx)}$. For a signed permutation $P$, $Q(Px)=Q(x)$. If $D=M-P$ has rank $r$, the contribution from $\ker D$ alone gives
$$
F(M)\ge Q(\ker D)=7^{-r}\sum_{y\in\mathrm{row}(D)}\prod_i\widehat q(y_i)\ge7^{-r}.
$$
This extends the rank-one example in Stage 25. More generally, write $s=\sqrt Q$. Stage 25 proved the inverse Fourier transform of $|\psi_5|$ is positive, so $s$ has nonnegative Fourier transform. The same holds for $x\mapsto s(x)s(M_0x)$ by Fourier convolution. Restricting this function to $\ker(M-M_0)$ retains at least $7^{-\mathrm{rank}(M-M_0)}F(M_0)$ of its sum. Interchanging $M$ and $M_0$ therefore gives $|\ln F(M)-\ln F(M_0)|\le\mathrm{rank}(M-M_0)\ln 7$. This is a corollary of archived Fourier positivity and also follows from the archived shifted rank bound since every shifted affinity peaks at shift zero. [Stage 25 positivity](../../../04_specialized_attacks/stage25_theta_c7/dual/CYCLE6_REPORT.md) · [Earlier rank-one example](../../../04_specialized_attacks/stage25_theta_c7/integration/CYCLE7_BLACKBOARD.md) · [Stage 26 shifted rank estimate](CYCLE2_REPORT.md)

For $r(M)=\min_P\mathrm{rank}(M-P)$ the proved direction is $-\ln F(M)\le r(M)\ln7$. The conjectured reverse inequality $-\ln F(M)\ge c\,r(M)$ for an absolute $c>0$ remains open. Any fixed proposed $c$ can be tested on a single matrix. Already $d=1$, $M=(2)$ forces $c\le-\ln F((2))\approx0.08314$. A finite test of that endpoint used $V_{ij}=(i+1)^j$ for $0\le i,j<4$ and $M=V\operatorname{diag}(a,b,1,1)V^{-1}$ for $a,b\in\{2,3,4,5,6\}$. Enumerating all 384 signed permutations gives exactly $r(M)=2$ for all 25 matrices. Direct floating-point sums on $7^4$ vectors yielded a largest $F(M)/F((2))^2$ of approximately $0.448888$ at $(a,b)=(6,3)$ and its inverse $(6,5)$. This limited screen produces no violation. To refute the existence of *any* absolute $c$, one needs matrices with $-\ln F(M)/r(M)\to0$, or a nonmonomial matrix with $F=1$. The latter is ruled out by the one-row marginal test in the Stage 26 report. An informative further screen would therefore require growing exact rank distances and tracking this ratio, with interval verification of any candidate violation of a specified constant.

Run the reproduction from the repository root.

```sh
PYTHONDONTWRITEBYTECODE=1 python research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle2_block_compression.py
```

The verifier pins both input datasets by SHA-256, verifies both matrix orientations, checks all 18 Stage 25 matrices, and checks the rank-one counterexample. Its small suffix test includes repeated and zero columns. The all-dimension conclusions follow from the quotient inequality above.
