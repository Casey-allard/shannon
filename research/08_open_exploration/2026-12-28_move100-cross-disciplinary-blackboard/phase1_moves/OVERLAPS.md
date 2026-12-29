# Overlapping degree-four boards

[Residual deletion](RESIDUAL.md) · [Verifier](../checks/overlaps.py) · [A connected counterexample to local sufficiency](REGULAR.md)

B117 leaves a single tight degree-four board. Drop the assumption that its four letters are disjoint from those of the next board. Use two copies of $P=(21,22,24,11)$, writing $ab$ for the form $ax+by$ in $\mathbb F_7$. Allow row permutations, individual coefficient sign changes and board axis reflections.

## Classification

For one common row the table gives the result **on the joint residual graph**. It is symmetric. A collision is a nonzero input difference in $D^2$ with all incident outputs in $J$. Full means the graph attains the product theta ceiling. It does not imply that any encoder reaches the target.

| First / second | 21 | 22 | 24 | 11 |
|---|---|---|---|---|
| 21 | Full | Full | Strict | Full |
| 22 | Full | Collision | Collision | Full |
| 24 | Strict | Collision | Collision | Full |
| 11 | Full | Full | Full | Full |

For two, three and four common rows there are respectively 144, 384 and 192 choices after normalization. Of these 56, 29 and 1 pass local separation. **All 86 lose theta strictly.** Choose the shared positions in the first list in sorted order, any ordered distinct matching positions in the second and all relative signs except fix the first positive by reversing the second board. Unshared signs are immaterial by output reflection. Simultaneous row permutations preserve the graph up to isomorphism.

For bounded output width this excludes a positive density of multiply overlapping pairs of this type at target. Indeed each board touches four outputs, so a linear number of these pairs admits a linear subfamily disjoint in outputs. Delete them together and multiply strict bounds. The same holds for the strict single overlap. Each copy has private rows 22 and 24 (the other three evaluations can be made ternary while that one is nonternary). Single overlaps of two private rows collide. Thus $p$ copies require at least $2p-o(m)$ letters in a target sequence of bounded width. In particular $p/m\le \rho/2+o(1)$. Other lists need their own analysis.

## The exceptional single overlap

For row $h$ and offset $z$ on the other three rows define
$$X_h(z)=\{hx:x\in D,\ P_{\ne h}x-z\in J^3\}.$$
In a shared row $h,h'$ an offset $(z,z',s)$ is confusable precisely if $s\in X_h(z)+X_{h'}(z')+J$. The verifier checks that $X_{21}(z)$ is never empty. For the 16-element list $L$ in `exceptional` it checks $X_{24}(z')+J=\mathbb F_7$ on $L-L$. Thus $\mathbb F_7^3\times L\times\mathbb F_7$ is a clique. Its translates give a fractional clique cover of cost $343/16$, below $T^{13}/7^6$. This argument also works with any first board whose other three rows cover all offsets.

## Fourier test

Use $d$ incident rows on two boards with matrix $H$. Put $N=7^d$ and
$$W=H(D^2)+J^d,\quad B=\{y\in S^d:H^\top y\in A^2\}\setminus\{0\}.$$
Here $A,S$ are the positive frequency sets in [MIXING](MIXING.md). Push the two board kernels and $d$ channel kernels forward as in [the four-port calculation](RESIDUAL.md#why-degree-four-differs). Local separation makes the diagonal one. The kernel is supported on $W$ and has positive Fourier spectrum exactly on $\{0\}\cup B$. Its row sum gives the ceiling $T^{d-2\rho}$.

By averaging the primal over translations and pairing with this kernel, equality is equivalent to an even real function $f$ with
$$f(0)=1,\quad f|_{W\setminus\{0\}}=0,\quad \widehat f\ge0,\quad \widehat f|_B=0.$$
Use the unnormalized Fourier transform. Indeed the trace-one translation primal has entries $f(x-y)/N$. Pairing gives one by the diagonal and at least the constant-frequency contribution, with equality exactly at those zeros.

**Strict certificates.** The verifier proposes an integer vector $v$ nonpositive off $B$. For $y=\operatorname{Re}\widehat v$ it verifies $y(0)>\sum_{x\notin W}|y(x)|$. Since $|f|\le1$ by positive semidefiniteness this gives $\sum f y>0$, contradicting $\sum v\widehat f\le0$. Iteration counts and convergence alone give no verdict.

## Exact positive certificates on 823,543 positions

For the six full entries up to symmetry, $d=7$. The certificate corrects an approximate function to an exact one. Floating-point projections and inverses supply proposals only. Average over inversion, and also over board exchange when the two common forms agree. Write $\phi_i(x)$ for the average of the cosine at the $i$th orbit of $B$ under these symmetries. Set
$$G_{ij}=N^{-1}\sum_{x\notin W}\phi_i(x)\phi_j(x).$$
There are $n=2253$ to $4403$ orbits in the six checks. The Gram matrix is obtained from the Fourier transform of the complement indicator, averaged over adding and subtracting a frequency and its exchanged image. Without exchange the two terms are repeated. This uses the cosine product identity and invariance of $W$.

Let $a$ be the symmetrized rational proposal with the prescribed spatial values, $r$ its Fourier values at orbit representatives and $\epsilon$ a bound for $\max |r_i|$. On the complement of $W$ subtract
$$N^{-1}\sum_i\phi_i(x)(G^{-1}r)_i.$$
This kills the residual on $B$. The correction is invariant, so evaluating it against an orbit average gives its Fourier value at each orbit member. By Cauchy–Schwarz every Fourier coefficient changes by at most
$$\sqrt{r^\top G^{-1}r}\ \le\ \sqrt{n\epsilon^2\|G^{-1}\|_\infty}.$$
The verifier requires the lower bound on every off-$B$ Fourier value to exceed this quantity. This proves exact nonnegativity including on the zero frequency.

### Arithmetic checks

1. For an integer array, `transform` accumulates the seven residue sums of $k\cdot x$ by applying one axis at a time in $\mathbb Z[X]/(X^7-1)$. Before each stage, distinct input labels on the next axis give disjoint contributions. The initial maximum times $N$ bounds the absolute accumulations. Combine opposite residues and use integer cosine brackets of radius $2/10^{14}$ as in [MIXING](MIXING.md). The raw transform error in scaled units is at most twice the input absolute sum.
2. The complement transform gives an integer matrix $M$ within two units per entry of $10^9G$ after both roundings. Let $Y$ be an integer approximation to $s G^{-1}$, $D_0=10^9s$. Compute $R=\|YM-D_0 I\|_\infty+2n\|Y\|_\infty$. If $R<D_0$, the Neumann series guarantees $\|G^{-1}\|_\infty\le10^9\|Y\|_\infty/(D_0-R)$. Products are bounded before multiplication by the row norm of $Y$ times the largest entry magnitude of $M$, at most $4\cdot10^{18}$. Residual row sums are separately checked for overflow.
3. The rational proposal uses denominator $4\cdot10^{12}$. Zero entries and normalization are checked after symmetrization. A second integer transform bounds $\epsilon$ and the off-$B$ margin in common units. The final comparison is squared and cross-multiplied in integers.

In the six-case Wick run the inverse bounds were below 3,328, moment errors below $10^{-9}$ and off-$B$ margins above $0.00088$. The verifier checks the inequalities for its own proposals each time. See [reproduction](../checks/README.md).
