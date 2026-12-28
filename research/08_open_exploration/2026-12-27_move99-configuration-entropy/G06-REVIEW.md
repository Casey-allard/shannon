# G06 review and an exact checksum control

Gemini answered [G06](G06.md) via agy at `7a18dad9f`. Its conclusion agrees with [M99.16](TAGS.md) for the **abstract** model, with the coefficient one on $\log(m/|U|)$. The graph is defined by collisions of the maps in that question. Physical options can have additional conflicts.

## What the independent derivation adds

Let $V_D=\sum_{j=0}^D\binom rj$. For a set of $\lambda m$ options the mean degree is at least $h^D(\lambda-V_{D-1})$ when $\lambda\ge V_{D-1}$, by counting ordered collisions at distance at least $D$. This reproduces the core bound in TAGS. In the abstract model a conflicting pair of masks at distance $d$ collides in **exactly** an $h^{-d}$ fraction of maps.

The response also gives a useful dense-set improvement. For $|U|/m$ bounded below by a fixed positive constant, the error in log count per selected word per axis is $O((\log h)^2/h)$. Here is the checked argument.

Run the deterministic recording algorithm in TAGS. For $D=1,\ldots,\lfloor r/2\rfloor$, use the scale $2V_{D-1}<\lambda\le 2V_D$, in descending order. On this scale every recorded pivot shrinks the current size by a fraction at least $h^D/(2m)$. The number of records there is at most
$$
1+(2m/h^D)\log(V_D/V_{D-1})\le (2m/h^D)\log(2er/D),
$$
using $m=7^{hr}$. The records of earlier scales determine the at most $2mV_D$ survivors on entry. The binomial sum bound and $V_D\le(er/D)^D$ give encoding cost $O(rm(1+\log h)/h^D)$, since $\log^2(2ex)/x$ is bounded for $x=r/D\ge1$. For $1+1/h<\lambda\le2$ a pivot shrinks the excess above $m$ by a fraction at least $h/m$. This costs $O(m\log h/h)$ records and $O(m(\log h)^2/h)$ nats. The final set plus the records has at most $m(1+O((r+\log h)/h))$ options. Apply the list product bound on $U$ and divide by $r|U|$. For arbitrarily small densities use the uniform proof in TAGS.

## Why the coefficient one cannot decrease

For $3k\le r$, group the first $3k$ directions in triples. In each triple take the sums of the three label vectors' components modulo seven, then combine the sums with weights $1,2,4$. Keep labels for which all $k$ checks vanish. Their fraction is $7^{-k}$. At each retained label allow every triple of mask bits except $111$, with zeros elsewhere. The [seven possibilities](checks/lines.py) give distinct weighted sums modulo seven. If two options collide, comparing checks of their common image forces their masks equal, which forces their labels equal. Thus all $7^{k|U|}$ assignments work. Taking $r=3k$ shows sharpness even for an error $o_h(1)r|U|$.

The auxiliary comparison in the response for fixing a basis component needs a scale qualification. The dense estimate controls error per axis. For unbounded $r$ it need not be smaller than a fixed $\log(m/|U|)$, and restricting a component to an arbitrary proper subset need not eliminate all unit steps in it. The upper bound can use just the other directions after conditioning on those components. No sharpness claim for the physical grids follows.
