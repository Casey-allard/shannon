# Where the 160th occurrence has to go

[G98 target and wave test](../G98.md#adjudication) · [Diamond](DIAMOND.md) · [Checker](../checks/stripe.py)

An occurrence assigns a two-note input $p$ to a three-note output. Write $F_p$ for its output set. Confusable outputs from distinct occurrences require **distinct, confusable** inputs. Thus the outputs over any separated input ten form a separated cube code with at most 33 words. The earlier average over translates discarded which tens were tight. Keeping all their inequalities together and the integrality of each multiplicity forces a single shape.

## Integer classification

For 160 occurrences, up to input symmetries, the counts must be
$$
 |F_{a,b}|=3+\mathbf1_{a\in\{0,1\}}-\mathbf1_{(a,b)=h}
$$
for one missing copy at $h$. For 161 there is no missing copy. These are necessary conditions. **No such substitution is claimed.**

The finite computation uses 49 nonnegative integer variables bounded by 33. Generate all 980 tens row by row, excluding horizontal neighbors and conflicts between consecutive rows including wraparound. Two consecutive rows contain at most three points, giving the pruning bound in the checker. Constrain the sum over each ten to be at most 33 and fix the total at 160.

The following six systems were infeasible both with OR-Tools CP-SAT and with SciPy's HiGHS MILP solver on Wick. These are solver checks, without exported formal infeasibility certificates.

1. The origin has at least five copies.
2. The origin has at most one copy.
3. The origin has at least four copies and every pair of neighboring rows or columns has total at most 54.
4. Rows zero and one have total at least 55 and position $(2,0)$ has at least four copies.
5. Same as 4 with position $(3,0)$.
6. Same as 4 with position $(4,0)$.

Transitivity gives the first two bounds everywhere. Some point has at least four copies. By 3, some neighboring pair of rows or columns has at least 55. Put it in rows zero and one. By column shifts and reflection across the row pair, 4–6 exhaust the outside positions. Thus the total is one short of the sum of the individual caps $14\cdot4+35\cdot3=161$. Conversely these counts pass every ten since a ten takes at most three from the pair of rows. For 161, deleting any single occurrence gives the 160 classification. No count can exceed four by deleting elsewhere. At least 14 positions must have four copies. Deleting at a positive position of count below four leaves all those fours, forcing all 14 into one strip. Such a deletion exists by parity. This proves the claimed shape.

## The outputs are almost all distinct

Call a ten tight when its total is 33. Say $p$ requires $q$ when a tight ten containing $q$ can replace $q$ with $p$ and still be a ten, possibly no longer tight. Then there is a matching from **all** of $F_p$ into $F_q$ by confusable output pairs. Indeed replacing the neighbors in $F_q$ of any subset of $F_p$ by that subset yields a separated code. A deficient neighborhood would beat 33. This proves Hall's condition and pins down the direction of the exchange, important at the missing copy.

If $F_p$ and $F_s$ share an output, every label required by $p$ must be confusable with $s$, and conversely. Also $p,s$ are confusable. The [checker](../checks/stripe.py) tests all exchanges and all unordered pairs with this condition. The representatives of the missing position use column zero and rows zero, two, three or four.

| Missing row | Tight tens | Directed requirements | Pairs left |
|---|---:|---:|---:|
| None | 840 | 350 | 7 |
| 0 | 660 | 338 | 7 |
| 2 | 680 | 341 | 7 |
| 3 | 660 | 340 | 7 |
| 4 | 680 | 338 | 7 |

The only surviving pairs are $(0,b),(1,b)$. In each column the checker also verifies that at least one of the exchanges from row six into zero or from row two into one is required with target size at most one larger than source size. The matched targets cannot be shared with the opposite strip row, since that row is separated from the source. Thus there is **at most one shared output per column**. A size-160 rule must occupy at least 153 distinct output triples. This holds even with an asymmetric missing copy.

For reproduction run `python3 -B checks/stripe.py` in the campaign for the finite exchanges, adding `--solvers` with the Wick environment for the integer classification. The heptagon-specific inputs are its tens and the cube optimum. No extrapolation to the pentagon, its keyed codes, W32.3 or the Haemers graph is used.

The next compatibility test is whether all the required matchings can occupy the same output edge cubes. An output cube carries at most four distinct labels forming an input clique, with each missing cube label set fixed by the six other sets on its line. Even one valid size-160 assignment would improve the audited rate by repeated joins.
