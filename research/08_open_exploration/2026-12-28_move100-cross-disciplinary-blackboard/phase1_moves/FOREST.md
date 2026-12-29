# Width three defeats all bounded board deletions

[Gemini G58 brief](../G58.md) · [Exact verifier](../checks/forest.py) · [Arithmetic](OVERLAPS.md#arithmetic-checks)

B120 certifies two-board residual tests. Gemini supplied the forest induction below and asked whether all five deletions of a five-row list could attain the four-output ceiling. We found and checked such a list, resolving the conditional part of its width-three argument.

**Result.** For any fixed $b$ there are connected networks of width at most three approaching $k/m=\rho$ with a global collision, yet every deletion of at most $b$ boards is locally separating and has full residual theta. They also pass every extra-zero test supported on at most $b$ outputs. The same holds at $11/6$, below the necessary rate. Joint attached-output theta tests remain separate.

## Five forms

Append $13$ to $Q$, giving $H_*=(22,25,31,36,13)$. On removing any one row the remaining matrix $P$ separates every nonzero difference in $D$. The verifier constructs $W=P D+J^4$ and $B=\{y\in S^4\setminus\{0\}:P^\top y\in A\}$ and applies the [Gram correction](OVERLAPS.md) with inversion only.

| Removed | Size of W | Nonzero moment pairs |
|---|---:|---:|
| 13 | 1509 | 107 |
| 36 | 1393 | 103 |
| 31 | 1511 | 107 |
| 25 | 1527 | 103 |
| 22 | 1353 | 107 |

Inverse bounds were below 421, moment errors below $3\cdot10^{-11}$ and margins outside $B$ above $0.00083$. Each certificate proves $\vartheta=T^{4-\rho}$ exactly. Every nonzero multiplier in $S$ on every form lands outside $A$, checked separately.

## Forest induction

Take any subset of boards with all their incident rows. Suppose its incidence graph is a forest. Discard rows of degree one temporarily. A remaining leaf board shares at most one row with other boards, including the case of an isolated board. Choose four of its private rows. Include a fifth private row if present by tensoring the four-row primal with the one-letter primal
$$u(z)=\frac{\cos(\pi/7)+\cos(6\pi z/7)}{1+\cos(\pi/7)}.$$
It has nonnegative spectrum, value one at zero, vanishes at $\pm1$ and sums to $T$. If the first four offsets vanish for a confusable difference, separation forces the board difference to vanish. Then the extra offset belongs to $J$. Thus the tensor witness works even though the extra row reads the same board.

Remove the board and its private rows, retaining any shared row on the remaining boards. Multiply the private primal by the induction primal on the remaining rows (start with one on the empty graph). On a confusable offset, a nonzero private part kills the product. Zero private part forces the removed board difference to vanish, so the remaining part is confusable in the smaller graph. This proves both separation at zero and vanishing on all other conflicts. Normalization and nonnegative spectrum multiply, and the sum is $T^{d-r\rho}$ for $r$ boards touching $d$ rows. This meets the residual ceiling.

## A connected realization with a missed difference

Use $6n$ boards $A_i,B_i,C_i$ and their primed partners modulo $n$. Assign differences $(1,0),(1,0),(-2,0)$ respectively and their negatives to the partners. All lie in $D$. Each layer uses one of the five forms throughout and sums over these groups.

1. Group triples $(A_i,B_i,C_i)$ and equally on the primed side.
2. Group triples $(A_i,B_{i+1},C_i)$ and equally on the primed side.
3. Repeat layer one with the third form.
4. Repeat layer one with the fourth form, replacing the two triples at each of $p$ indices by three pairs of corresponding partners.
5. Pair all partners.

The first two layers connect each side and the last connects the sides. Every group sums to zero before applying its form. There are $11n+p$ outputs. Take $p=0$ or $p=\lfloor(6\rho-11)n\rfloor$. Lift the incidence graph to girth greater than $2b$ by the [binary covers](REGULAR.md#forcing-arbitrary-finite-support-tests-to-pass). The collision and ratio lift. Any $b$ boards induce a forest with their outputs, and conversely any $b$ outputs induce a forest with their boards. In the latter forest a nonempty multiplier support has a leaf board, excluding an extra zero.

Bounded board deletion and bounded extra-zero tests together cannot force a rate gap here. A global argument must handle changes of signs and wiring. The displayed collision depends on those choices. Compare [the four-dimensional example](FOURTH.md), where a fixed higher moment does detect an obstruction.
