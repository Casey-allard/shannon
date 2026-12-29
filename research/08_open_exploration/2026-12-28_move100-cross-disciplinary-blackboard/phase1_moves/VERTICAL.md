# Quadratic encoders need incidences independent of neighboring inputs

[Exact checks](../checks/vertical.py) · [Six separators](../checks/vertical.txt) · [Midpoint precedent](SYSTEMATIC.md#midpoint-test-for-a-proposed-nonlinear-construction) · [Notation](RESIDUAL.md)

B117 treats fully affine pair outputs. Here a row can read three boards and couple their coordinates quadratically. B122 needs a surplus of edges on two hard positions. This argument also works when every such choice has a leaf. It uses a stronger restriction on one of the eight input directions.

## Statement

On all $m$ input boards let each of $k$ outputs be a polynomial of total degree at most two over $\mathbb F_7$ involving at most three boards. Suppose only $o(m)$ boards lie on incidence four-cycles. A mixed row has a nonzero product coefficient coupling different boards. For each incidence take the two gradient coefficients on that board as an affine function of the other boards. Let $n_j$ count incidences where the linear part of this function has rank $j$.

**Necessary condition.** At $k/m\to\rho$ a valid encoder satisfies
$$7n_0+n_1\ge17m-o(m).$$
Every mixed row has at least two positive ranks and contributes at most nine. If $u_j$ counts unmixed rows of width $j$, then
$$9k+5u_2+12u_3\ge17m-o(m).$$
In particular all-mixed sequences cannot reach the target, since $17/9>\rho$. More than $0.0158m$ unmixed rows of width two or three are eventually necessary, using $(17-9\rho)/12>0.0158$. This does not assert a universal rate lower bound of $17/9$. Fully affine rows are unmixed.

## A line with too few surviving outputs

First take a valid linear map $H$. Its graph is an independent subgroup of size $49^m$ in $G^m\boxtimes C_7^k$, where $G$ has closed differences $D$ and theta $t=T^3/7$. On a line through zero on one board, call a letter surviving if its coefficient on the line is nonzero. No line has zero survivors because each line meets $D$ away from zero.

For one survivor in any direction, or two survivors on the vertical line, quotient the corresponding board and these letters by the order-seven subgroup obtained by varying the input on this line. Closed differences are images of closed differences. Quotienting the code by this subgroup preserves independence and divides size by seven. Indeed if two distinct cosets have confusable representatives, the representatives are still codewords. The subgroup is supported on the named coordinates.

**One survivor (G58).** Write the generator as $(v,1)$, necessarily $v\notin D$. The quotient has differences $W=D+Jv$. The checker verifies for all 26 choices that $W^c$ lies in a pair of slices $x_i=\pm3$ for one coordinate $i$. A translation-averaged theta primal has $f(0)=1$, zero on $W\setminus\{0\}$, with nonnegative Fourier transform. At frequency $e_i$ this gives $1-\cos(\pi/7)(\sum f-1)\ge0$ after taking real parts. Thus theta is at most $7/T<tT/7$.

**Two vertical survivors.** After output reflections and rescaling the generator is $((0,b),1,c)$ with $b=1,2,3$ and $c=2,3$. Equal absolute outputs fail immediately since the entire vertical line is in $D$. Project $(x,y,z,w)$ to $(x,y-bz,w-cz)$. The closed differences become
$$W=\{(x,y-bz,w-cz):(x,y)\in D,\ z,w\in J\}.$$
Push the [board and channel kernels](MIXING.md#fourier-criterion) forward by summing over fibers. Only the origin contributes at zero by separation. The Fourier coefficients are the old eigenvalues at lifted frequencies, so the kernel is PSD and positive in frequency exactly on
$$B=\{(i,j,l):(i,j)\in A,\ l,bj+cl\in S\}.$$
Its row sum is unchanged, giving theta at most $tT^2/7$. Equality requires a symmetric probability measure on $\{0\}\cup B^c$ whose cosine moments vanish on $W\setminus\{0\}$. This follows by translation averaging as in [the overlap criterion](OVERLAPS.md#fourier-test).

For each of the six cases the verifier checks a stored integer combination of the required zero moments that exceeds 900 on every allowed frequency. It uses one representative per inverse pair and the cubic cosine brackets from [the overlap verifier](../checks/overlaps.py). This contradicts equality. Floating point linear programming proposed the coefficients only.

All losses have a common strict factor $\eta<1$ by finiteness. For $s$ disjoint such contractions theta multiplicativity gives
$$49^m/7^s\le t^mT^k(\eta/7)^s.$$
Thus $s=o(m)$ at the target.

## Varying the center

For each center $z$, the identity
$$F(z+h/2)-F(z-h/2)=DF_z h$$
makes the derivative a valid linear encoder, since every pair of inputs is available. Fix a board outside four-cycles, fix its center coordinate, and consider a projective direction $h$ on that board. Count letters whose derivative evaluation on $h$ cannot be made zero by choosing neighboring centers. A rank-zero incidence counts on at most seven directions. Rank one counts on at most one, the annihilator of its image direction. Rank two counts on none. On every other direction the evaluation is either already zero or surjective as a function of the other centers. Distinct incident rows use disjoint other boards, so all possible zeros for this direction can be realized simultaneously.

The required counts sum to $7\cdot2+3=17$. If the rank budget on a board is smaller, some center gives a line with too few survivors. For any fixed degree bound $d$, a uniform random center realizes a specified such local witness with probability at least $49^{-(1+2d)}$. No independence between boards is required. If linearly many bounded-degree boards fail, some center realizes linearly many failures. Pack disjoint incident row sets greedily, losing a factor at most $1+2d$. This contradicts the simultaneous contraction bound.

Finally, a linear number of deficient boards would include a linear number of bounded degree, since the total degree is $O(m)$. Summing the budgets proves the claim. The full-domain hypothesis is essential to this derivative argument.
