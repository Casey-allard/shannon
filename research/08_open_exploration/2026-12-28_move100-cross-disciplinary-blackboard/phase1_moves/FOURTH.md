# A network test whose first obstruction is four-dimensional

[Physical cube and tilted views](SLICES.md) · [Fourier criterion](MIXING.md#fourier-criterion) · [Exact verifier](../checks/fourth.py)

B113 assumed a single ordered pair of linear forms repeated around a triangle. Here we drop rotation symmetry and study triangles symmetric under exchanging two boards. This is an additional restriction result on sparse joint encoders. The physical heptagon and the six scalar coordinates below have different roles.

## A threshold at four

On boards $x_i=(a_i,b_i)$ attach the three letters
$$
 a_0+b_0+2a_1+2b_1,\quad
 a_0+b_0+2a_2+2b_2,\quad
 a_1-3b_1+a_2-3b_2.
$$
Use $H$ for this three-row map. Write $J=\{0,\pm1\}$, $S=\{0,\pm1,\pm2\}$ and use the board regions $D,A$ of [MIXING](MIXING.md). Let
$$
 E=\{x\in D^3:Hx\in J^3\},\quad W=A^3+H^\top S^3,\quad L=\{0\}\cup(\mathbb F_7^6\setminus W).
$$
Only the all-zero tuple contributes to zero in the dual convolution. Equality in the ordinary theta test would require a probability law on $L$, with mass $p=(tT/49)^3$ at zero, whose cosine moments vanish at all $x\in E\setminus\{0\}$. The mass follows from the objective $t^3T^3$ on $49^3$ vertices. Average over inversion and exchange of boards 1 and 2. There are 8651 frequency orbits and 261 difference orbits including zero.

**Filter the moment equations by the number of nonzero scalar entries of the difference in this basis.** This is a restriction on the test rows. The support $L$ and required origin mass stay fixed. It does not count boards or physical channel letters. It does not refer to all tilted three-dimensional views.

| Maximum scalar support | Nonzero moment orbits | Result |
|---|---:|---|
| 3 | 42 | Feasible with the required origin mass |
| 4 | 131 | Infeasible even without prescribing that mass |

For support at most three the stored 43 columns excluding the origin form a square orbit moment matrix $M$, with normalization as the first row. Solve $Mx=e_0-p\mathbf1$. The check uses a rounded inverse $Y$ and the same exact residual bound as [the first prefix](MIXING.md#positive-certificate-for-the-first-output). With $e\ge\|I-YM\|_\infty$ and $e<1$, the correction to $Y(e_0-p\mathbf1)$ has norm at most $e/(1-e)$ times the norm of that vector. The origin lies strictly between $44066796649/10^{12}$ and $44066796651/10^{12}$ by the cubic cosine brackets. The verifier includes that uncertainty in each entry and certifies all 43 solution weights positive. Giving the other nonzero orbits sufficiently small positive masses and correcting the same basis also yields full support by continuity.

At support four an integer combination of the 131 rows is strictly positive on every allowed frequency orbit. Averaging against the proposed law is impossible. This means that in this hierarchy the first rejection is at four. It gives an actual example in which testing only the lower-order moments would retain a false candidate.

## The entire exchange-symmetric family

The tested forms are $p\cdot x_0+q\cdot x_1$, $p\cdot x_0+q\cdot x_2$, $r\cdot x_1\pm r\cdot x_2$ with $p,q,r$ nonzero. Constants are immaterial. Independent axis reflections on the center and common axis reflections on both leaves make $p,q$ coordinatewise nonnegative in signed representatives. Reflect the last output to take the first component of $r$ nonnegative. This leaves $15^2\cdot27\cdot2=12150$ cases, allowing duplicates.

The Wick replay with `--family` checks all of them. In 11991 cases there is an extra zero contribution. In the other 159 cases we verified strict separators with at most four nonzero scalar inputs per test row. The run found 123 at the first pass using up to three and 36 at the second pass using up to four. This split describes the search. Failure to find a separator in the first pass alone does not certify feasibility. The explicit example above has both certificates.

For integer coefficients $y$ the check sums the two cosines for the orbit average, omitting a common positive factor of two. It encloses the scaled cosines within two units at scale $10^9$, requires strict margin greater than $4\|y\|_1$ and checks $\|y\|_1<5\cdot10^8$ before signed 64-bit multiplication. The solver only proposes coefficients.

By the [same packing argument](OVERLAP.md), a positive density of disjoint triangles of these forms is excluded at the target. The later [asymmetric test](TRIANGLES.md) requires five in the worst case. Longer cycles remain open. The sharp dimension statement belongs to the displayed moment hierarchy. It does not show that four physical uses determine Shannon capacity.
