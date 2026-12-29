# Arbitrary signs and deterministic sparse wiring

**B164.** Use the [B131 board and socket types](POOLS.md#wiring-and-sizes) with any wiring respecting those types and any signs. Take $k/m\to\rho$. Assume the [strengthened local expansion](LINEAR_REPAIR.md#closing-a-set-of-boards), meaning that for every sufficiently small fixed $\eta>0$ and all sufficiently large $m$,
$$h(U)\le(1+\eta)|U|\quad\text{for } |U|\le \tau_\eta m,\qquad \tau_\eta\ge\exp(-C/\eta)$$
for some fixed $C$. Here $h$ sums hits beyond the first per row, counting incidences. Then the physical independence fraction is $\exp(-\Omega(m))$.

[B162](INTERPOLATION.md) used the signed ensemble to find a flexible starting difference. Now the wiring and signs are fixed by an adversary. We derive tree marginals after temporarily removing rows, using the small partition sum forced by a putative large independent set. We restore every omitted row in the construction of actual differences. This excludes the full strengthened expansion class, including exponentially rare signings. The single $1/34$ expansion estimate in the original B131 existence proof alone is weaker than the hypothesis.

## Near equality forces small dual mass

Suppose along a subsequence that independent density is $\exp(-o(m))$. Write $X=\mathbb F_7^{3m}$, $B=1+2u_*$ and $T=7/B$ as in [FLEXIBLE](FLEXIBLE.md). Write $A_r$ for each signed physical row form. The weight
$$a(x)=\prod_i L(x_i)\prod_r L(A_r x)$$
includes $x=0$ and has nonnegative Fourier transform. On an independent set its difference matrix restricts to the identity, so keeping the constant Fourier mode bounds $\sum_x a(x)$ by inverse density.

Let $P$ be the product law of the $3m$ letters with probabilities $L/B$, and let $p(j)=\widehat L(j)/B$ using sums. Thus $p(0)=1$, $p(\pm3)=0$, with other entries positive. For a row set $R$ put
$$
Z_R(\xi)=\mathbb E_P\left[\omega^{\xi x}\prod_{r\in R} TL(A_r x)\right]
=\sum_{\lambda\in\mathbb F_7^R}\prod_{r\in R}p(\lambda_r)
\prod_i p\left(\xi_i+\sum_{r\in R}\lambda_r A_{ri}\right),
\qquad \omega=e^{2\pi i/7}.
$$
In particular $0\le Z_R(\xi)\le Z_R(0)=Z_R$, and $Z_R$ increases with $R$ from one. For all rows together $Z_{\rm all}=T^k B^{-3m}\sum_x a(x)=\exp(o(m))$, since $\rho\log T=3\log B$.

## A local law after sparse deletion

Only local convergence to trees is needed in this section. For each fixed radius all but $o(m)$ roots must have a tree neighborhood. The expansion hypothesis implies this. For any fixed cycle length bound and any fixed distance bound, two distinct such cycles within that distance would give a connected incidence subgraph with at least two cycles on a bounded number $v$ of boards. Its boards have $h\ge v+1$ by counting edges minus row vertices, contradicting a sufficiently small fixed $\eta$. The same count excludes bounded whole components since board degrees are five and rows have degree at least two. Hence short cycles are separated by arbitrarily large fixed distances and have density tending to zero by packing disjoint balls. Parallel incidences count as cycles of length two.

Fix a deletion probability $\delta>0$ and $0<\gamma<\delta/15$. Starting with all rows, whenever a subset $S$ satisfies $Z_{R\setminus S}<e^{-\gamma |S|}Z_R$, remove it. This removes at most $\log Z_{\rm all}/\gamma=o(m)$ rows in total. The surviving set $R$ now satisfies the reverse weak inequality for every subset. Independently delete each remaining row with probability $\delta$, leaving $R'$. We sample $x$ from the probability proportional to $P(x)\prod_{r\in R'}TL(A_rx)$.

### Bounding the influence of far rows

Fix the board set $W$ of a full depth-$D$ root tree and a character $\xi$ supported there. In the dual sum call rows with $\lambda_r\ne0$ active. Connect active rows sharing a board. Group configurations by the union $Q$ of active components meeting $W$, allowing the empty union. Put $V=W\cup\{\text{boards touched by }Q\}$ and let $N$ be all rows of $R$ meeting $V$. Then $|N|\le5|W|+15|Q|$.

Let $w_Q$ sum the products of factors on $Q$ and on physical letters in $V$ over nonzero labels of $Q$, all other incident row labels being zero. Every row in $N\setminus Q$ is forced inactive. The rest is free on disjoint boards, hence
$$
1\ge Z_R(\xi)/Z_R
=\sum_Q w_Q Z_{R\setminus N}/Z_R
\ge\sum_Q w_Q e^{-\gamma(5|W|+15|Q|)}.
$$
For $R'$ the same group contributes at most $w_Q1_{Q\subseteq R'}$ to the normalized transform since the residual partition ratio is at most one. Thus the expected normalized contribution of $|Q|\ge g$ is at most
$$e^{5\gamma|W|-(\delta-15\gamma)g}.$$
This includes $\xi=0$ with the same marked set $W$.

For fixed $g$, away from $o(m)$ roots the original neighborhood through depth $D+2g+3$ is a tree. For $|Q|<g$ every board leaf of a contributing active forest lies in $W$. One incident active row with frequency $\pm1,\pm2$ forces a physical frequency $\pm3$ by the [port check](../checks/flexible.py) unless the twist intervenes. All row vertices of the forest have degree at least two. Thus each component lies in the subtree joining its leaves, inside the original depth-$D$ tree.

On the event that all tree rows survive, all groups inside the tree have the common residual ratio $Z_{R'\setminus N(W)}/Z_{R'}$, where $N(W)$ denotes rows touching $W$. Their local sum before this ratio is exactly the transform of the [tree law](FLEXIBLE.md#tree-messages), by the same Fourier expansion. Take $g$ larger than the number of tree rows. At zero twist only the empty local group contributes, so one minus the common ratio is exactly the nonlocal tail at zero. For each twist the error from the tree transform is bounded by the two tails at that twist and at zero.

Consequently the expected total variation error times the intact-tree indicator, averaged over roots, tends to zero. Fourier inversion costs only a fixed factor depending on $D$. First let $m$ grow for fixed $g$, then let $g$ grow. No independence between different root tests is required.

## Restore all original constraints

Choose a sufficiently large fixed odd $D$. Mark every root whose depth-$10(D+2)$ neighborhood is not a tree or whose depth-$D$ tree meets a deleted row. Also mark roots failing any of the five directed full-message tests at depth $D$ on intact trees. The first two causes mark an expected $o(m)+O_D(\delta)m$ boards. The last marks at most $(5e_D+o(1))m$ in expectation by the local law and [integer recursion](FLEXIBLE.md#integer-certificate). Choose $\delta$ so the deletion term is below $e_Dm$. The expected fraction of nonzero boards is at least $1-B^{-3}-e_D-o(1)>0.85$ by the root marginal. Thus some sample has at least $m/2$ nonzero boards and at most $40e_Dm$ marks. Indeed the two failure probabilities are at most $0.30$ and $7/40$ for large $m$.

Use these marks as the mandatory seed set in [B162](INTERPOLATION.md#closure) on the original incidence graph. For $L_0=20(D+2)$ and $\eta=1/(4L_0+2)$ choose $s>0$ such that
$$4(L_0+1)(40e_D+s)<\min(\tau_\eta/2,\tfrac12\,11^{-5(D+2)}).$$
The choice is possible for large $D$ because $e_D$ decreases doubly exponentially. Only now is the expansion radius used for the patch budget. The deletion probability may be arbitrarily small at each fixed depth. It need not dominate any error from the dual tails.

Each deleted row lies entirely inside the closure, so setting its boards to zero restores it. Every outside board is good on an intact tree. The same preselected witnesses repair each partially touched row. The local tree condition on outside boards excludes branch self-intersections and returns to the same row. Distinct touched rows are handled by closure as before. Parallel hits cannot occur on a boundary branch since its outside root was unmarked. The closure count also works with multiplicities, counting a row with two marked incidences as twice hit. For at most $sm$ extra seeds the changes affect fewer than $m/2$ boards. Hence every constructed difference is nonzero, without any minimum-distance assumption on the punctured code.

Interpolation and the characteristic-seven rank bound now contradict subexponential density. The same proof needs only local convergence to trees and the displayed closure budget at a single depth if these are supplied directly.

**Checks.** Independent Codex review supplied the greedy partition-ratio simplification and checked restoration. The Python port test and the scaled integer tree recursion replayed, with minimum full mass at depth five at least $99998267960963/10^{14}$. Perfect pentagon codes, including keyed flats, have no corresponding five-port tree lemma. No claim for G27 or an unrestricted graph functional follows. An arbitrary near-theta code must still satisfy [syndrome dispersion](INTERPOLATION.md#consequence-for-unrestricted-codes) against these maps. Neither endpoint changes.
