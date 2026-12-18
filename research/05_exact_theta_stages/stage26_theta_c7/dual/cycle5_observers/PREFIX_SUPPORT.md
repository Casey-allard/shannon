# An aggregate pair inequality for the ordered support

At $a=9/16$, the [local lift](LOCAL_LIFTS.md) has objective $m=B^{n-o(n)}$, where $B=56/17$ and $n=4t$. A global pair inequality excludes this particular lift in its original block order. Averaging over permutations of the $n$ individual coordinates gives a feasible lift of the same size which satisfies every cut obtained by reordering that inequality, for all sufficiently large $t$. The clique growth rate of the averaged support is exactly the unknown $\Theta(C_7)$.

## One block order

Write $H$ for the graph on $\mathbb Z_7^4$ with $u\sim v$ when $u\ne v$ and $p(u-v)>0$, using the block kernel of the local lift. Write $H_t$ for the off-diagonal support of $P_t$. For any distinct words, $P_t$ is positive if and only if $p$ is positive on the first nonzero four-coordinate block of their difference. Thus $H_t$ is the $t$th lexicographic power of $H$. Projecting a clique onto its first block gives a clique in $H$, and each nonempty fiber is a clique in $H_{t-1}$. Cartesian products attain the resulting bound, so $\omega(H_t)=\omega(H)^t$.

Every clique in $H$ is physically independent in $C_7^{\boxtimes4}$. The union of each adjacent pair of its first-letter slices projects injectively to an independent code in $C_7^{\boxtimes3}$, of size at most 33. Summing over the seven adjacent pairs gives $\omega(H)\le\lfloor7\cdot33/2\rfloor=115<(56/17)^4=M$. [Exact cube bound](../../../../../ShannonC7/AlphaC7Cube.lean)

For a graph $F$ let its ordered edge sum count both orientations. The Motzkin–Straus inequality gives every realizable pair-moment array $z_{ij}=\mathbb E[X_i X_j]$ of point selections the linear inequality

$$\sum_{i\sim_F j}z_{ij}\ \le\ (1-1/\omega(F))\sum_{i,j}z_{ij}.$$

Indeed, at fixed total nonnegative vertex weight, moving the combined weight of two nonadjacent occupied vertices to the one with greater neighbor weight does not decrease the weighted edge sum. Iterating leaves a clique with weights $x_i$, where the ordered edge sum is $(\sum x_i)^2-\sum x_i^2\le(1-1/\omega(F))(\sum x_i)^2$. Take weights $X_i$ and average.

For $F=H_t$ every off-diagonal pair with positive pseudo-moment is an edge. The diagonal sum is $m$, and the sum including the diagonal is $m^2$. The inequality would give $m\le\omega(H)^t\le115^t$. This fails at large $t$, since $m=1+e(M^t-1)$ and $\log(1/e)=o(t)$.

## All cuts obtained by reordering coordinates

Average the lift over all permutations of its $4t$ **scalar coordinates**, preserving its feasibility and objective. For any fixed order, the preceding cut requires that at least a fraction $\omega(H)^{-t}$ of all ordered pair mass lies outside the displayed $H_t$, counting the diagonal as outside.

Sample the displacement from the normalized unaveraged pair law $[(1-e)\delta_0+eP_t]/m$ and then uniformly permute its coordinates. With probability $(eM^t/m)(1-1/M)$ the displacement comes from the $P_t$ part and its original first block is nonzero. Conditional on this event, its remaining $4t-4$ coordinates are independent and uniform, by the constant-tail term of the recurrence. If the displayed first block misses the four original first-block coordinates, its four letters are uniform. With probability $(3^4-1)/7^4$ these letters make a nonzero ternary displacement, forcing the displayed pair outside $H_t$. The total fraction outside is therefore at least

$$\frac{eM^t}{m}\left(1-\frac1M\right)
\frac{\binom{4t-4}{4}}{\binom{4t}{4}}\frac{80}{2401}.$$

This tends to $(1-1/M)80/2401>0$, whereas $\omega(H)^{-t}\to0$. Since the averaged kernel is permutation invariant, the same inequality holds for every displayed order at once. This checks the entire family of reordered cuts; other aggregate pair inequalities can still constrain the averaged moments.

## The support after averaging

Let $U_{4t}$ be the off-diagonal support graph of the averaged kernel. Nonnegativity makes this the union of all permuted copies of $H_t$. Every positive difference has a physical separating coordinate, giving $\omega(U_{4t})\le\alpha(C_7^{\boxtimes4t})$.

For the reverse rate bound, take any finite independent code $A\subseteq\mathbb Z_7^d$. Label its words by the cyclic group of order $|A|$. Of the sequences of $l$ labels use those summing to zero, giving $|A|^{l-1}$ physical words. Distinct sequences differ in at least two blocks, hence have at least two physically separating coordinates. Append at least two common zero coordinates, choosing $l=\lfloor(4t-2)/d\rfloor$ and padding to $4t$. For each pair, permute two of its equal padded coordinates and two separating coordinates into the first four sites. The resulting first-block absolute displacement is $0022$, $0023$, or $0033$. All three have positive mass by the certificate below. The pair therefore belongs to the union support, even though the permutation witnessing membership can depend on the pair. Taking $t\to\infty$ and then the supremum over $A$ proves

$$\lim_{t\to\infty}\omega(U_{4t})^{1/(4t)}=\Theta(C_7).$$

The clique exponent addresses pairwise support. It leaves open the realizability of the specific averaged numerical moments and the additional quiet-load constraints on whole sets.

## Exact positivity replay

Let $b=1/(2\cos(\pi/7))$. The archived verifier computes the following signed-orbit sums before the positive normalization by $(1+2b)^4$ and the physical orbit size. Each entry is $(c_0+c_1b+c_2b^2)/732901$. The last column is a strict integer lower bound obtained by the verifier's rational isolating interval for $b$. Mixing the kernel with a point mass at zero multiplies these off-diagonal entries by a positive scalar. [Exact checker](../cycle4_upper/check.py) · [Input weight certificate](../cycle4_upper/exception_free_certificates.json)

| Absolute shape | $c_0$ | $c_1$ | $c_2$ | Strict lower bound |
| --- | ---: | ---: | ---: | ---: |
| 0022 | 15988252 | 22699964 | 6486508 | 41 |
| 0023 | −810881512 | 563159352 | 1747525472 | 54 |
| 0033 | −472636640 | 332981880 | 1132765732 | 83 |

From the repository root, run the following Python excerpt with the standard library.

~~~python
import json
import runpy
from pathlib import Path

base = Path("research/05_exact_theta_stages/stage26_theta_c7/dual/cycle4_upper")
v = runpy.run_path(str(base / "check.py"))
cert = json.loads((base / "exception_free_certificates.json").read_text())[0]
assert cert["n"] == 4
v["complement_test"](cert)
total = v["spectrum"]([0] * 4)
for row in cert["weights"]:
    weight = v["triple"](row)
    for shape, value in v["spectrum"](tuple(map(int, row[0]))).items():
        total[shape] = v["add"](total[shape], v["mul"](weight, value))
for shape, bound in [((0, 2, 0), 41), ((0, 1, 1), 54), ((0, 0, 2), 83)]:
    coeff = tuple(732901 * x for x in total[shape])
    assert all(x.denominator == 1 for x in coeff)
    assert v["lower"](total[shape]) > bound
    print(shape, tuple(map(int, coeff)), bound)
~~~
