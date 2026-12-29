# B128 · A deficit in the original four-level wiring

[Base](FEED.md) · [Independent density](DISTANCE.md#exact-remaining-target) · [Exact checker](../checks/balance.py)

B126–127 evade binary cliques and affine cubes. The hidden assumption in using those examples for equality was that globally correct output counts also suffice on every subset. Here we test all messages in a fiber, regardless of the shapes of their pair differences.

## Fiber bound

Write $T=7\cos(\pi/7)/(1+\cos(\pi/7))$ and $\rho=3\log_T7-3$. For any subset of $s$ boards touching $h$ output rows, freeze all other inputs. In an independent set each fiber lifts to a heptagon code of length $3s+h$ with $7^s$ words per selected input. Indeed the three-letter quotient has independent fibers and only the touched outputs can change. Thus
$$
 \alpha/49^m\le T^{h-\rho s}.
$$
This uses only the usual product theta bound. It holds even for arbitrary functions with the stated dependencies.

In the original base take $R[:2t],U[:t],V[:t],W$ and all their sheets in a cover of degree $n$. For $t<p$ the per-sheet count is

| Rows | Touched |
|---|---:|
| Ports 1 and 2 | $10t/3$ |
| Root cycle | $2t+1$ |
| Roots to U | $t$ |
| U to V | $t+1$ |
| V to W | $t$ |
| Terminal pairs | $t$ |

Triple boundaries align. Exactly two cyclic cuts each add one row. Thus $s=5tn$ and $h=(28t/3+2)n$. Along the target sequence $t/p\to x=1/(\rho-5/3)-4\approx0.97258$, we have
$$
 \liminf m^{-1}\log_T(49^m/\alpha)\ge (5\rho-28/3)x/(4+x)>0.
$$
Indeed $T^{73}<7^{45}$ by the checker using $\cos(\pi/7)<0.901$ (the largest root of $8z^3-4z^2-4z+1$ lies below this by monotonicity above $0.9$). Also $x$ is irrational. A rational $\rho$ would imply a positive integer power of $T$ is rational, impossible by conjugating to the smaller positive value from $\cos(3\pi/7)$ via the seventh cyclotomic field. Hence $t\to\infty$. This excludes sublinear repairs of the original family for **all** signs and covers, including the B126–127 examples.

## Redistribute only the root pairs feeding U

Keep every other row intact. Use zero-based cyclic indices. Put $a=p/(4p+t)$ and $w_j=1_{j<t}$. Choose a permutation $j_i$ of $0,\ldots,p-1$ such that
$$
 w_{j_i}=\lfloor(i+1)t/p\rfloor-\lfloor it/p\rfloor .
$$
Send roots $2i,2i+1$ to $U_{j_i+1}$ instead of $U_i$. The number of ones is exactly $t$.

Split unit mass per output row among its incident boards. Ports 1 and 2 each receive $1/3$. The terminal pairs split equally. Give $W$ port 3 mass $a$ and split the remainder equally between its sources. For the row targeting $V_j$ give it $d_j=(1+w_j)a$, give $U_j$ half and $U_{j+1}$ the remaining $1/2-d_j$. On the row targeting $U_{j_i+1}$ give it $(2+w_{j_i})a$, and each root receives $b_i=(1-(2+w_{j_i})a)/2$.

On the root cycle give port 3 at root $h$ mass $y_h$, its predecessor gets $1-y_h$. Start with $y_0=1/2$ and increment by $b_i-a$ at each of the two roots in pair $i$. Then
$$
 y_{2i}=1/2+a\{it/p\}
$$
where braces denote fractional part. Odd terms interpolate, so all shares are nonnegative and the cycle closes. Each board receives exactly $5/3+a$ including ports 1 and 2. Pull back these shares to any cover. Every subset of $s$ lifted boards therefore touches at least $(5/3+a)s$ rows. No linear deficit of the above kind remains at the target ratio.

The [middle collision](MIDDLE.md) still uses zero roots, [binary entropy](LIFT_ENTROPY.md) uses the same row types and [distance](DISTANCE.md) uses only the same predecessor and fan-out counts. Those arguments persist. None establishes high independent density. The next question is whether **weighted** collision mass grows exponentially on these redistributed covers despite all subset counts passing. A small mass alone would leave density open. No unrestricted capacity bound changes.
