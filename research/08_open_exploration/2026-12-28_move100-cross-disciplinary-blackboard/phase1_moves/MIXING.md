# One mixed affine ending can preserve theta, two on the same pair cannot

[Joint encoder](MELODY.md#what-can-be-shared-between-phrases) · [Single-input obstruction](UNARY.md) · [Exact checker](../checks/mixing.py)

B109 concerns feedback in a graph on first strings. The [single-input result](UNARY.md) excludes keeping individual ending letters in an encoder on all board inputs. Now let an output use **two** full board inputs. This yields a small positive construction and a constraint on how to connect it to others.

For inputs $(a,b),(c,d)$ take the first output
$$h=b+c+2d\pmod 7.$$
The graph on all 2401 inputs with that output attached has
$$\vartheta=t^2T=90.288754244\ldots .$$
The three more outputs $2c-d,\ 2a-b,\ 2b$ give a valid completed encoder. The checker verifies that they separate every nonzero input difference surviving $h$. This costs four outputs per pair. The target is about 3.73554 per pair on average. Preserving ordinary theta at the first step does not prove that the residual graph attains its theta in capacity.

**Two-output theorem.** For *every* two affine output letters both involving the same two input boards with nonzero coefficients on each board, the attached graph has $\vartheta<t^2T^2$. Other letters of an encoder may be arbitrary. The proof does not assume the two linear forms are independent. Constants do not change any difference.

## Fourier criterion

Use $A$ and $D$ from [the square proof](COUPLING.md#the-one-site-marginal). For $\ell=1,2$ attached rows $h_j\in\mathbb F_7^4$, put
$$E=\{x\in D^2:|h_j\cdot x|\le1\ \forall j\},\quad
W=A^2+\sum_j\{0,\pm1,\pm2\}h_j.$$
Here $D^2,A^2$ are Cartesian products. The input conflict differences are exactly $E$. Restrict the product of the input and output theta kernels to the graph. Its Fourier probability masses are the convolution of the input masses and the output masses pushed along the rows. All are positive on $W$ and zero elsewhere. At the origin there is a contribution $1/(t^2T^\ell)$ from the all-zero tuple. Any additional contribution gives strict loss immediately by the constant eigenvector. This includes a nonzero output tuple whose linear combination belongs to $A^2$.

When this contribution is unique, equality holds exactly if there is a probability law on
$$L=\{0\}\cup(\mathbb F_7^4\setminus W)$$
whose cosine moments vanish on $E\setminus\{0\}$. Indeed average a real optimal primal over translations. Its spectrum is a symmetric probability law and complementary slackness restricts it to $L$. Conversely symmetrize a law on $L$, form its characteristic function divided by 2401 as a translation matrix, and pair with the slack. The trace is one, the edge equations hold and the slack pairs to zero. We keep one representative per sign pair for both frequencies and differences, including zero once.

## Positive certificate for the first output

For $h=(0,1,1,2)$ the zero contribution is unique. There are 109 moment rows including normalization and 627 allowed columns after taking signs. The checker gives 109 basis columns. Let $M$ be their cosine matrix and $e_0$ the normalization vector. For a rounded inverse proposal $B$ in rational units it verifies
$$\|I-BM\|_\infty\le e<1,\qquad
(1-e)\min_i(Be_0)_i>e\|Be_0\|_\infty$$
in the maximum absolute row-sum norm. Thus $M^{-1}e_0$ differs from $Be_0$ in maximum norm by at most $e\|Be_0\|_\infty/(1-e)$ and is strictly positive. The verifier encloses each cosine using disjoint sign brackets for the three roots of $8x^3+4x^2-4x-1$, with the value at zero exact. All bounds after proposing $B$ use integers.

## Excluding a second output on the same pair

The Wick replay uses `python -B -W error checks/mixing.py --pairs` in the campaign with its virtual environment. Choose the first row to be the one with smaller canonical tuple, obtained by taking circular absolute values within each board and sorting the two boards. These symmetries preserve $D$ and $A$. Neither board tuple can be zero. Apply the same symmetry to the other row and enumerate that row up to overall sign, including ties in the sorted comparison. Skip a first row if $h$ or $2h$ belongs to $A^2$. For the remaining rows skip $g$ or $2g$ in $A^2+\{0,\pm1,\pm2\}h$. All skips already give strict loss at zero.

For each of the remaining 13305 representatives (redundancy allowed), the solver proposes integer coefficients $y_x$ on nonzero moment rows such that
$$\sum_{x\in E\setminus\{0\}/\pm} y_x \cos(2\pi x\cdot k/7)>0 \qquad(k\in L).$$
The sum uses one representative of each nonzero sign pair. This contradicts the required moments by averaging against the law. Only the proposals use floating point. The verifier bounds each cosine to within $2/10^9$ and tests the inequalities with scaled integers and a margin $2\|y\|_1$. It verifies $\|y\|_1<10^9$ so every partial sum fits signed 64 bits. A failed numerical proposal would fail the replay. No solver infeasibility flag is accepted as proof.

## Network consequence

Suppose a target encoder has many pairs of boards, each supporting at least two affine output letters of this kind. A linear matching of these pairs loses exponentially by the uniform strict theta gap over the finite list, since disjoint pairs use different outputs. Otherwise the endpoints of a maximal matching are $o(m)$ boards meeting every repeated pair. Give their values as advice of entropy $o(m)$. Every affine output on a repeated pair now reads at most one unknown board. By [the single-input theorem](UNARY.md) there can be only $o(m)$ such outputs, including all multiplicities. In particular, if the encoder consists of affine letters on at most two boards, all but $o(m)$ output letters must lie on distinct edges of a simple graph with mean degree approaching $2\log(49/t)/\log T$.

Even using the successful $h$ on distinct directed edges fails if every edge uses exactly the same orientation rule $b_i+a_j+2b_j$. Give every board the difference $(1,2)\in D$. Every output difference is zero. In fact any subset of boards can take this difference if the others are zero and no edge crosses the subset. The next issue is to choose **different** coefficient patterns around each vertex so that no nonzero assignment from $D$ survives. Every one-site deviation must be separated by the incident forms and every deviation on an edge must be separated by the union of the two incident families. These tests alone are insufficient for global separation.

## Passing all one- and two-site tests still fails

The first rule $h$ already misses a single-site difference $(1,0)$ at a source with no incoming edge. For a stronger control use
$$h'=2b+2c+d.$$
The same checker certifies $\vartheta=t^2T$ for this prefix using 115 rows and a positive basis of size 115 from 601 allowed columns. On five sites orient edges $i\to i+1,i+2$ modulo five and use $h'$ on each directed edge. A difference supported on at most two sites leaves each changed site with at least one incoming and one outgoing neighbor unchanged. Those edges see $2a+b$ and $2b$ respectively. No nonzero difference in $D$ makes both confusable, as the checker verifies. Yet the constant difference $(0,2)$ is in $D$ and gives output $6$ everywhere. The obstruction is global even though the one-edge theta test and every deviation on one or two sites pass. This is a diagnostic example at two outputs per site, not a proposed endpoint code.
