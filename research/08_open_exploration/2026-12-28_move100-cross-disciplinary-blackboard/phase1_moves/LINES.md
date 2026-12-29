# B144 · Escape from prescribed lines

[B142](PLATEAU.md) allowed all differences to be vertical. We now use the actual five signed ports and the independent matchings of [B131](POOLS.md), which the board envelope alone omitted.

Choose any family of $\exp(o(m))$ templates **before** drawing the wiring and signs. Each template specifies one line through zero in $\mathbb F_7^2$ at each board, with arbitrary variation across boards. Write $H$ for the full map and
$$a(d)=1_{d\ne0}\prod_i K(d_i)\prod_j L((Hd)_j).$$
There are constants $\epsilon,c>0$ and a B131 sequence also satisfying [B141](POOL_TAIL.md) such that for every prescribed template
$$\sum_{d:\#\{i:d_i\notin l_i\}\le\epsilon m}a(d)\le e^{-cm}.$$

In particular choose any nonzero forms $b_i$ with kernels $l_i$. For every $\xi$ and independent uniform random signs $s_i$,
$$\left|\mathbb E_s\lambda(\xi+(s_i b_i)_i)-1\right|\le e^{-cm}+(\cos(\pi/7))^{\epsilon m} Z.$$
Indeed each nonzero evaluation contributes an absolute cosine at most $\cos(\pi/7)$. Even two choices of shift per site suffice to recover the mean exponentially well. The vertical B142 example is constant under all these shifts for $b_i=(1,0)$ and cannot pass. This result concerns the uncut spectrum. It leaves individual frequencies uncontrolled and does not permit choosing templates from the sampled differences.

## A modified board weight

For each line take the restriction of $K$ extended by zero off the line. Modify it on the line as follows, keeping value one at zero.

* On the vertical line use $.9K+.1$. Each nonzero value of $K$ is below $.73$, so the ratio is at least $1.03$ wherever defined.
* On slopes $1,-1$ retain the restriction.
* On all other slopes multiply the nonzero-site values by $1.03$.

Call the result $k_l$. It has nonnegative transform by restriction and convexity in the first two cases and by interval evaluation in the last. Every supported nonzero board has at least two hard ports. Thus [B129](ANNEAL.md#exact-sign-average) still has the same one-port marginals and normalization. For generator $v$ of the line and port forms $h_i$ its board factor is
$$2^{-5}\sum_{\sigma\in\{\pm1\}^5}\widehat{[t\mapsto k_l(tv)]}\left(\sum_i \sigma_i z_i h_i(v)\right).$$

[Interval generation](../checks/line_tilt.py) and the [cone proof](NORM.md) verify the same five norm inequalities in every direction. The near-constant test is recalculated and the original near-delta shortcut is disabled. Replay from the campaign directory in bash with project CPU settings.

```bash
set -eo pipefail
dir=$(mktemp -d)
trap 'unlink "$dir/check"; rmdir "$dir"' EXIT
c++ -std=c++17 -O3 -ffp-contract=off -DLINE_TILT checks/anneal.cpp -o "$dir/check"
for i in 7 0 1 2 3 4 5 6; do
  python3 -B -W error checks/line_tilt.py "$i" | "$dir/check"
done
```

The inequalities are linear in the board factor for fixed test functions. Thus they hold also for $(K+k_l)/2$. Subdivide the board populations by the eight line choices, leaving the socket pools unchanged. The B131 entropy calculation still has $O(\sqrt m)$ classes and identical shares, giving expected modified mass $\exp(o(m))$ uniformly. If at least $\zeta m$ active boards lie on their prescribed non-diagonal lines and at most $\epsilon m$ boards miss their lines, the modified weight dominates the original by
$$1.015^{\zeta m}2^{-\epsilon m}.$$
Choose $\epsilon$ sufficiently small after fixing $\zeta>0$.

## The two diagonals

In the complementary case mark the misses and active non-diagonal boards as exceptions, at most $\eta m=(\epsilon+\zeta)m$. Restrict to support at least $\delta m$ as guaranteed eventually by the B131 distance event. Outside the exceptions only prescribed diagonal sites can be active. Their values are $\pm(1,\pm1)$ with direction fixed by the template, weight $u$ and exactly four hard ports. The fifth port is zero, at port 1 or 2 depending on direction.

Use [B141 equation (4)](POOL_TAIL.md#small-port-support-for-the-original-weight) on **both** global pools and the remaining rows. Record a zero bit for every muted socket. The common upper weights $1,0,.778,.528$ by activity count work regardless of hard magnitudes, so their arrangements need only binary types. After exposing exceptional matches, omit touched rows at cost $O(\eta m)$ in log weight and entropy charges. Each pool's binary entropy times size dominates the sum over its source classes by concavity. Each active-capable source class contributes its binary entropy exactly four times across pools. Hence the quarter charge in (4) pays the full board arrangement entropy even with mixed diagonal directions.

For $n\ge(\delta-\eta)m$ ordinary active sites the expected total is bounded after summing types by
$$ (2u/1.03^4)^n\exp\{m h(\eta)+\eta m\log49+O(\eta m)+o(m)\},$$
using the worst admissible $n$ and binary entropy $h$. Since $2u<1.03^4$, choose $\zeta$ small and then $\epsilon$ smaller to get exponential decay in both cases. Markov and the template union bound cost only a fraction of the exponent. Intersect with the B131 and B141 selections using their same girth diagonalization. No simultaneous [B143](GRID.md) signing claim is needed.
