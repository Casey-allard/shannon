# When coarse data survive a phase refinement

[Sphere harmonics](SPHERE_LISTS.md) · [seven layers](SEVEN_PATHS.md) · [integer controls](../checks/phase_walks.py)

## Exact measurements

On the spherical orbit a single degree-seven evaluation $H_1$ gives $z^a$ for $z=e^{2\pi i/7}$. Even the **sum** over a nonempty proper subset determines that subset. Two equal readings give a difference polynomial of degree at most six divisible by $1+X+\cdots+X^6$ (irreducible by Eisenstein at seven after translation by one). Its coefficients must all agree. The only distinct binary possibilities are empty versus full. Complementation negates the reading. This uses exact source measurements. Two neighboring inputs can still give exactly the same received point.

## A lossless projection and its exact converse

The fixed-boundary test discards a chord for every word. Allow the phase within each letter to depend on the whole word, retaining the order constraints even across repeated turns.

Write $E_{p/q}$ for the circular channel on $\mathbb Z_p$ with separation at cyclic distance at least q. For integer $m\ge1$ put $p=7m+3,q=2m+1$, so $7q=2p+1$. Project each t by
$$
 7t=pa+r,\quad 0\le r<p,\quad i(a)=[4a]_7=r\bmod7.
$$
Every code projects injectively to a heptagon code of equal size. Indeed either directed arc of a separated pair is at least q. Equal or neighboring coarse letters violate this on the shorter coarse arc. At coarse gap three both arcs always work since $3p-(p-1)=7q$. At forward gap two the forward arc works precisely when $r'>r$, and the other always works.

Assign every message pair one separating coordinate. At each coordinate draw only the assigned gap-two edges, oriented by $+2$ on letters. **A lift preserving those assignments exists exactly when no axis has a directed walk of length $p-6$ starting at layer 6.** Walks may repeat vertices. Necessity follows from strict increase starting at rank at least six. Conversely set
$$
 r(v)=\max_{u\leadsto v}\{i(a_u)+\text{length of walk}\}
$$
independently at each coordinate, including trivial walks. A term reaching p would pass through six and then p in the running sum, giving the forbidden segment. All terms have the required residue because each step advances the layer by one. Extending a maximizing walk proves strict increase. Thus $t=(pa+r)/7$ works. The argument also holds on any prescribed subset of pairs. A specialist independently checked the walk criterion.

At $m=1$ only four steps from the specified layer are forbidden. For example $(t,3t\bmod10)$ gives ten messages in two uses and projects to ten. Conversely $(2j,j)$ modulo seven gives seven separated messages but each consecutive pair forces the first coordinate, forming a directed cycle. No refinement in this sequence can lift that code. These examples test the converse, independent of the rate goal.

## What changes for capacity

Let $B_n$ be the largest heptagon code admitting an assignment with **acyclic** graphs on every axis. Then
$$
 B_n=\sup_m\alpha(E_{(7m+3)/(2m+1)}^{\boxtimes n}),\qquad
 \sup_n B_n^{1/n}=\Theta(7/2^-).
$$
Indeed a finite acyclic assignment has bounded walk length, so some m works. Conversely choose witnesses in the fine code and project. Exchange the two suprema. The right side denotes the supremum of circular channel capacities over rational ratios below 7/2 and at least two. The sequence is cofinal and capacity is monotone since rounding down normalized positions to a larger-ratio grid preserves both directed separation inequalities. See [de Boer et al.](https://arxiv.org/pdf/2404.16763) for the fraction graph continuity problem. No continuity assumption is used here.

For each fixed m the Lovász price is strictly below T. Projection gives the weak inequality by pulling back a representation. In the trace-one theta SDP average over translations, giving a real symmetric circulant LP with Fourier eigenvalue inequalities over $\mathbb Q(\zeta_p)$. A vertex optimum belongs to this field. Since p and seven are coprime, adjoining a seventh root raises the degree by six by the cyclotomic degree formula. Thus the intersection with $\mathbb Q(\zeta_7)$ is rational, excluding the irrational $T=7\cos(\pi/7)/(1+\cos(\pi/7))$.

Consequently, if k axes admit the walk restriction for fixed m after excepting pairs of average degree H minus one, then
$$
 M\le H\,\vartheta(E_{p/q})^k T^{n-k}.
$$
Lift there, keep other axes, extract at least M/H messages by random ordering and apply theta multiplicativity. At theta rate with subexponential H, almost every axis must support arbitrarily many turns for each fixed requested length. This does **not** force a cycle at growing block length. Acyclicity without a uniform length bound tests left continuity, insufficient by itself for a strict upper improvement. The issue for strictness is uniform control on a positive density of axes. Conversely codes approaching T from the left suffice for equality. The modular argument is heptagon-specific. For a pentagon the analogous projection must respect its tight five-word square, and neither W32.3 nor the Haemers example has been assumed to have this projection.

## A genuine obstruction at every fixed resolution

[G191](../G191.md#adjudication) supplies a four-letter code L of size 49 with a vector for each coordinate having entry two there and only zero or signed ones elsewhere. On $L^b$ choose k axes to constrain. Suppose the assigned walks obey the p criterion there outside an exception graph of mean degree H minus one. Then
$$
 H\ \ge\ (1+1/p)^{\lceil k/4\rceil}.
$$
Pick one constrained axis per touched block, h in total. Partition into cosets by varying the coefficient of its special vector in each such block. Each coset has $7^h$ words. On a picked axis use the phase ranks from the proof. For each layer i modulo seven and each integer $0\le j<p$, form a set containing layer i ranks at least j and layer i+1 ranks at most j. A word of rank r lies in $r+1+p-r=p+1$ sets. Two words of the same coset in a common product of these sets are exceptional if distinct. In each varied block they either coincide or differ by the signed special vector. Its unique separating axis has nonincreasing ranks in the forward direction and cannot be assigned. Thus an independent subset per coset has size at most $(7p/(p+1))^h$ by counting memberships. Apply random ordering as above. This also bounds every restriction by the same absolute independent-set bound if it admits a lift without exceptions.

The argument even works for arbitrary bounded heights by taking ordinary longest-path ranks. It disproves universal cheap bounded-height assignments on all codes, including after subexponential thinning. The rate here is only $\sqrt7$. Near-T codes need a different argument.
