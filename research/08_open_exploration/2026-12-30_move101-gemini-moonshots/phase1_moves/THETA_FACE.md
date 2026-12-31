# The optimal face on cycle powers

The [slope certificates](SLOPE.md) change the representation after
restricting the graph. Can one instead choose another optimum on
the ambient power? Here the dual is rigid but there is large
primal freedom. Nonuniqueness alone does not decide whether an
optimal primal can lose a vertex.

## Strict complementarity in every length

For odd $q=2m+1\ge5$ put $c=\cos(\pi/q)$, $T=qc/(1+c)$,
$N=q^n$, and $Z=T(I+A(C_q)/(2c))$. The primal maximizes
$\langle J,B\rangle$ over PSD trace-one matrices zero on edges.
The dual minimizes the largest diagonal of a matrix dominating
$J$ and zero at distinct nonadjacent pairs.

The dual candidate $Z^{\otimes n}$ has slack
$S=Z^{\otimes n}-J\succeq0$. Its kernel has Fourier indices
$$
K=\{0\}\cup\{a:\exists i,\ a_i=\pm m\}.
$$
Indeed $Z$ has row sum $q$, vanishes on the two extreme frequencies
and is positive elsewhere. For characters $\chi_a(x)=
\exp(2\pi i a\cdot x/q)$ write
$B=N^{-1}\sum_a p_a\chi_a\chi_a^*$.
Use independent frequencies with probabilities $c/(1+c)$ at
zero and $1/(2+2c)$ at each of $\pm m$. This trace-one matrix
vanishes on edges since each nonzero unit shift has zero moment.
Its objective is $Np_0=T^n$.

For any optimal dual, pairing its slack with this primal gives
zero and every diagonal must equal $T^n$ since the primal diagonal
is strictly positive. Thus the difference from $Z^{\otimes n}$
kills every character on the grid $G=\{0,\pm m\}^n$.
In each row, the only possible entries are at shifts
$D=\{-1,0,1\}^n$. The evaluation matrix
$(\chi_a(d))_{d\in D,a\in G}$ is an invertible tensor power
of a Vandermonde matrix up to column scalings. Hence the dual
matrix is unique.

For the primal, add a small common positive mass at every point
of $K\setminus G$. Adjust the masses on $G$ by the unique
solution preserving every moment at shifts in $D$, including
normalization at zero. The change is real and invariant under
negation by symmetry and uniqueness. For sufficiently small
mass the grid remains positive. The resulting matrix still
vanishes on edges and has range exactly $\ker S$, so is optimal
by complementary slackness. This proves strict complementarity
and also primal nonuniqueness for $n\ge2$.

In the heptagon square the kernel dimension is 25. There are
$49\cdot8/2=196$ edges. The real optimal face has dimension at
least $25\cdot26/2-196-1=128$ since the last primal is positive
definite on that kernel and the objective there follows from
the edge and trace constraints.

## Which diagonal changes are possible on the heptagon?

For every optimal primal the identity $SB=0$ gives
$T^n B_{xx}=(B\mathbf1)_x$, so diagonal frequencies belong to
$K$. Moreover each one-coordinate marginal of the diagonal is
uniform. To see this, contract all other coordinates against
$Z^{\otimes(n-1)}$ by taking the trace pairing with each block
of $B$ and divide by $T^{n-1}$. The resulting matrix is PSD
by the positive contraction, zero on edges, and its diagonal is
the marginal since only identical suffixes contribute there.
Its objective is at least $T$ since $Z^{\otimes(n-1)}\succeq J$.
Thus it is optimal on one cycle. Its diagonal is uniform because
its range is in frequencies $0,\pm3$ and in the frequency
difference 3 the only pairs are $(3,0),(0,-3)$. The two edge
shifts $\pm1$ force both coefficients zero by invertibility
of the two-by-two evaluation matrix. Difference $-3$ follows
by conjugation.

Conversely **every** remaining allowed diagonal frequency occurs
as a small perturbation. Choose a frequency $d\in K$ with at
least two nonzero coordinates. By signs and permutation assume
the first two are $3,j$ for $j\in\{1,2,3\}$. In two coordinates
the matrix
$$
(\overline{\chi_b(s)})_{s\in\{-1,0,1\}^2,\ b,b+(3,j)\in K_2}
$$
has full row rank, where $K_2$ is the two-coordinate kernel index
set. See the [exact check](../checks/face_rank.py).
The other coordinates may have arbitrary frequencies on both
sides since the first two already ensure membership in $K$.
Tensoring with the remaining unrestricted evaluation matrices
therefore gives coefficients $u_b$ with $b,b+d\in K$ satisfying
$$
\sum_b u_b\overline{\chi_b(s)}=\mathbf1_{s=0}\quad(s\in D).
$$
The matrix $R=\sum_b u_b\chi_{b+d}\chi_b^*$ has
$R_{x,x+s}=\chi_d(x)\mathbf1_{s=0}$ there. Symmetrize by
transpose and take real or imaginary parts. This preserves
the real kernel support, vanishing on edges and zero trace.
Adding sufficiently small multiples to the full-range optimal
primal preserves positivity on the kernel. Thus these modes span
the full affine freedom of the diagonal. This is local freedom
around the uniform law. It gives no quantitative radius up to
the boundary of the probability simplex.

The prime-field rank check is specific to seven. The ambient
dual argument also holds for five, where the pentagon square
has an optimal rank-one primal on a proper subset.

Run `python3 -I -B -W error checks/face_rank.py` from the campaign.
The three matrices have 13, 10 and 10 columns and rank nine
modulo 29 with a primitive seventh root mapped to 7. This is
a homomorphism from the cyclotomic integer ring since the seventh
cyclotomic polynomial vanishes there. A nonzero minor survives
in characteristic zero. Reversing all shifts exchanges the two
Fourier sign conventions.

## One missing word costs exactly zero in the square

For every $v\in\mathbb Z_7^2$,
$$
\vartheta(C_7^{\boxtimes2}-v)=T^2.
$$
This concerns deletion of one vertex. It does not imply the
analogous statement for independence numbers or capacity.

By translation take $v=0$. Use the 24 nonzero frequencies in
$K_2$, and the matrix $F_{xa}=\chi_a(x)-1$. Its columns are
independent by Fourier uniqueness, vanish at zero and belong
to the kernel of the ambient slack. The supplied real symmetric
positive definite $H$ makes $X=FHF^*$ zero on every edge. It is
real by simultaneous negation symmetry. Thus $X$ has rank 24
and, after division by its positive trace, is optimal by
complementary slackness. Its zero row and column can be removed
without changing trace or objective. Monotonicity proves the
reverse inequality. Since $F$ has a nonzero row at every other
word, this witness has strictly positive diagonal everywhere
else.

### Integer certificate

Run [checks/point.py](../checks/point.py) with
`python3 -I -B -W error checks/point.py`. The 46 triples store
$H_{ab}=A+Br+Cr^2$ for $r=2\cos(2\pi/7)$ in lexicographic order
of the least unordered pair in each orbit of simultaneous signed
coordinate permutations. The checker brackets $r$ on $(1,2)$
by its increasing cubic $r^3+r^2-2r-1$, obtained by summing
the seventh roots of unity.

For denominator $d$ and bracket $l/d<r<h/d$ the error in
replacing $d^2 H_{ab}$ by $Ad^2+Bld+Cl^2$ has magnitude at most
$|B|d+|C|(h^2-l^2)$ since $h-l=1$. Subtract the row sums of
these allowances on the diagonal. The difference from the true
scaled matrix is positive semidefinite by diagonal dominance.
Fraction-free elimination verifies positive leading minors of
the lower matrix. For the edge check, expand $r=\omega+\omega^{-1}$
and collect the seven powers modulo seven. Equal coefficients
imply zero. The checker expands all 196 undirected edges directly.

For discovery, G351 compressed the primal to the 24-dimensional
space. CLARABEL failed on the compressed primal. SCS suggested a
strict interior solution. G352 solved the 30 edge orbit equations
in the real cubic field leaving 17 free parameters. After a
numerical positive definite fit, rounding those parameters and
reconstructing the dependent entries gave the certificate above
up to overall scaling. An exact field LDL factorization and the
independent integer checker both passed.

### Consequence for a converse

For $n\ge2$ any set of words obtained by forbidding a single
ordered symbol pair on each of several **disjoint** coordinate
pairs still has induced theta $T^n$ by multiplicativity. This
also gives the same value after removing any one word, by
containment. In particular even linearly many disjoint missing
pairs need not produce a loss. The [linear parity rules](SLOPE.md)
and [forbidden rectangles](SINGLE_PREDICTION.md) use more than
non-full support. The useful question is which zero patterns
force a loss that can be charged repeatedly on unrestricted trees.
