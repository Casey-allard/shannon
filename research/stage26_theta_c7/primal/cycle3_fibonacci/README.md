# What Fibonacci ratios can contribute to heptagon packing

The golden ratio $\varphi=(1+\sqrt5)/2$ is the growth constant of the Fibonacci recurrence. For instance, it counts the exponential growth of binary strings with no consecutive ones. For ordinary one-dimensional Diophantine approximation, the golden ratio attains the extremal Hurwitz constant. These are precise properties of their respective models. The heptagon's constraint is on **pairs of entire words** in a seven-symbol alphabet. A recurrence or a low-discrepancy set must supply physical separation of all such pairs, and optimality requires an upper proof. Fibonacci primes are the prime-valued subset of the Fibonacci sequence. A prime index and a prime number of messages are also different quantities.

## A dimension ratio close to the capacity window

For a code with $7^k$ messages in $n$ coordinates the rate per coordinate is $7^{k/n}$. The Lovász ceiling has base-seven logarithm about $0.6162986961$. The inverse golden ratio is about $0.6180339887$, giving $7^{1/\varphi}\simeq3.328889$, above the ceiling. The contradiction can be checked using integers. The repository proves $\vartheta(C_7)<3317667207395/10^{12}$. Direct exponentiation gives $7^{21}10^{408}>3317667207395^{34}$, hence $21/34>\log_7\vartheta(C_7)$. Also $1/\varphi>21/34$ since $5\cdot17^2>38^2$. Every consecutive Fibonacci ratio from $13/21$ onwards lies between $21/34$ and $13/21$, since the next ratio is the mediant of the preceding two. An independent family of size $7^k$ at those dimension ratios is impossible.

The earlier convergent $8/13$ is below the ceiling. An independent linear code with $7^8=5,764,801$ words in 13 physical coordinates would give $\Theta(C_7)\ge7^{8/13}\simeq3.3117712551$. The arithmetic is a construction target. For a linear subspace, proving separation amounts to proving that no nonzero word lies in $\{0,\pm1\}^{13}$. The earlier program studied this specific question and structural restrictions on a possible witness. [Stage 14 prime-dimension gate](../../../stage14/STAGE14_CONVERGENCE_MEMO.md) · [Stage 25 refinement](../../../stage25_theta_c7/integration/CYCLE9_BLACKBOARD.md) · [Formal rational upper bracket](../../../../ShannonC7/CubicBounds.lean)

Even prime block length imposes a concrete design restriction here. An eight-dimensional linear subspace of $\mathbb F_7^{13}$ cannot be invariant under a cyclic shift of all thirteen positions. The multiplicative order of seven modulo thirteen is twelve, so $X^{13}-1$ factors over $\mathbb F_7$ into distinct irreducibles of degrees one and twelve. The cyclic invariant subspaces have dimensions $0,1,12,13$. A shift with nonzero scalar weights on its coordinate edges gives the same conclusion. If their product is $c$, dividing the shift by $c$ makes the product of its weights one, since $c^{13}=c$ in $\mathbb F_7^\times$. A diagonal change of basis then makes it an ordinary shift. A possible $[13,8]_7$ packing therefore needs a different structure. [Archived symmetry constraints](../../../stage25_theta_c7/integration/CYCLE8_BLACKBOARD.md)

There is also a limitation on any one fixed finite nonnegative integer transition matrix. The archive proves that the Lovász number has irreducible polynomial $t^3+7t^2-49t+49$. Its other real root between $-12$ and $-11$ has greater absolute value. If a fixed matrix had spectral radius $\vartheta(C_7)^m$ for some integer block width $m\ge1$, its characteristic polynomial over the rationals would also vanish at the $m$th power of that conjugate. Its spectral radius would then be larger than its stated value. This rules out exact attainment of the *Lovász number* by one such recurrence, while progressively richer recurrences could approach it. The exact unrestricted capacity may also be smaller. [Formal cubic identity and irreducibility](../../../../ShannonC7/CubicBounds.lean) · [Archive's finite-state scope](../../integration/HISTORY_HANDOFF.md)

## Does the Fibonacci lattice already pack the square optimally?

For this particular geometric interpretation, take the rational points $j(1,s)/M$ on the unit two-torus, put each coordinate into one of seven bins and allow arbitrary phase offsets. Modulo independent grid translations, all possible quantizations are represented by
$$
\left(\left\lfloor\frac{7j+a}{M}\right\rfloor,\left\lfloor\frac{7sj+b}{M}\right\rfloor\right)\pmod7,\qquad 0\le j,a,b<M.
$$
Each rounding breakpoint is a multiple of $1/M$, so these discrete offsets exhaust the effects of real phases. For a Fibonacci lattice use $M=F_m$, $s=F_{m-1}$. For each phase pair we computed the largest independent subset of its distinct physical grid words by exact include/exclude recursion.

| Number of torus points $M$ | Slope $s$ | Largest physical independent set at the best phase |
|---:|---:|---:|
| 5 | 3 | 5 |
| 8 | 5 | 8 |
| 13 | 8 | 9 |
| 21 | 13 | 9 |
| 10 | 3 | 10 |

The order-13 Fibonacci lattice reaches nine words after filtering, across all 169 phase pairs. The order-ten control reaches ten for all 100 phase pairs, attaining the exact heptagon-square maximum. This is a statement about this rounded two-dimensional construction. The separate length-13 linear-code question above concerns millions of messages, and remains a different problem. [Exact calculation](check.py) · [All square maximizers and rounded representations](../../dual/CYCLE3_COMMUTING_TRANSPORTS.md) · [Formal square upper bound](../../../../ShannonC7/SmallPowers.lean)

The archive also tested a Fibonacci order for switching orientations of heptagon packings and found higher conflict density than aligned orientations in that bilayer experiment. It separately identified a genuine golden-ratio threshold in a finite variational model. Together these examples motivate asking which recurrence or parameter the geometry actually realizes. [Stage 22 switching experiment](../../../stage22/cycle2/wedge_b_c2.md) · [Stage 18 variational threshold](../../../stage18/round4/asymptotic_r4b.md)
