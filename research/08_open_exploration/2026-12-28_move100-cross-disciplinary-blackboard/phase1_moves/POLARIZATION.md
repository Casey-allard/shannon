# Global polynomial measurements on the unchanged encoder

**B161.** On the [selected B131 sequence](LINEAR_REPAIR.md), no bounded number of arbitrary degree at most four polynomials on $X=\mathbb F_7^{3m}$ together with $o(m)$ quadratic or lower polynomials separates every conflicting pair, even with arbitrary postprocessing. B160 uses a fixed midpoint to cancel quadratic terms. For global cubics that leaves a nonseparable cubic in the difference. Instead select a difference first and vary the midpoint.

## A direction retaining rank

Write $\omega=e^{2\pi i/7}$. For a multilinear form $T$ of order $t\ge2$, define $7^{-a(T)}=\mathbb E\omega^T$ with independent uniform inputs. By averaging the first slot this is the probability that $Z=T(\cdot,u_2,\ldots,u_t)$ is zero. Every atom of $Z$ has at most this probability, by conditioning on $u_3,\ldots,u_t$ and using linearity in $u_2$.

For any frequency subspace $E$ of dimension $o(m)$ let $\mu$ be the [pinned probability on nonzero missed differences](LINEAR_REPAIR.md#what-arbitrary-independent-sets-would-have-to-do). If $t\ge3$ and $a(T)\ge\eta m$ for fixed $\eta>0$, then
$$
\mathbb E_{d\sim\mu}7^{-a(T(d,\cdot,\ldots,\cdot))}
=\mathbb E_Z\widehat\mu(Z)
\le 7^{\dim E-\eta m}\sum_{i\le\epsilon m}\binom mi342^i
+e^{-\Omega_\epsilon(m)}.
$$
The equality interchanges expectations. The sum counts a ball in board distance around each element of $E$. Take fixed $\epsilon>0$ sufficiently small in terms of $\eta$. Markov's inequality and a union bound give one pinned $d$ retaining analytic rank at least $\eta' m$ for every contraction in any predetermined menu of $\exp(o(m))$ such forms, for some $\eta'>0$.

## Moving the midpoint

Allow $o(m)$ cubic and quartic polynomials for now. In each degree $t=3,4$ assume every nontrivial combination of the degree-$t$ leading forms in that group has symmetric polarization $T$ of analytic rank at least $\eta m$. Normalize by $P_t(z)=T(z,\ldots,z)$, possible since $t!$ is invertible. Allow any additional $o(m)$ linear forms required to vanish at both endpoints.

Take $E$ spanned by those linear forms and the linear parts of all quadratic or lower checks. Choose $d$ as above for all leading combinations. At $y\pm d/2$ the quadratic differences are now homogeneous linear in $y$. Impose their vanishing and $y\in E^\perp$, leaving a subspace $H$ of codimension $c=o(m)$.

For a nonzero combination of higher checks take its highest participating degree $t$. The difference has leading term $tT(d,y,\ldots,y)$. Restricting an order-$j$ form to $H$ loses at most $jc$ analytic rank. Restrict one argument at a time and express bias as a zero probability in a different slot, so conditioning costs at most $7^c$ each time. With $j=t-1$, repeated Cauchy–Schwarz bounds the $2^j$-th power of the absolute phase average on $H$ by the bias of the $j$-fold additive derivative, whose form is $t!T(d,\cdot,\ldots,\cdot)$ on $H$. This is exponentially small. Fourier inversion gives probability $7^{-r}(1+o(1))$ of simultaneous agreement for $r=o(m)$ higher checks. The empty list needs only $y=0$.

## Removing the rank hypothesis for bounded lists

Suppose a countersequence exists. Pass to a subsequence with constant higher list sizes. At degree four pass again so the minimum analytic rank divided by $m$ over nontrivial leading combinations converges. If positive, keep the group. If zero, use an invertible row change to isolate a minimizing combination. By [Partition rank and analytic rank over finite field, Theorem 1.1](https://arxiv.org/pdf/2611.30721#page=2), its polarization is a sum of $o(m)$ products of multilinear forms on complementary nonempty slot sets. This preprint theorem is an imported input only to the reduction.

On the diagonal, kill each linear times cubic term by requiring its linear factor to vanish at both endpoints. For each quadratic times quadratic term add both factors to the quadratic agreement list. Send the remaining lower polynomial to the degree at most three list. Repeat on the shortened group. Then do the same at degree three, where each product has a linear factor. Only boundedly many eliminations occur, so total added cost is sublinear. Apply the midpoint result and undo the row changes. All original checks agree on a conflicting pair, a contradiction.

**Boundary and controls.** The proof permits growing lists when the total added cost stays sublinear and retained groups satisfy the uniform rank condition. Sublinear list size alone does not justify summing sublinear elimination costs. Nor does the moving midpoint preserve B160's arbitrary triple functions. No assertion follows for an arbitrary prescribed fiber or general independent sets. The proof needs the pinned nonzero law, absent for perfect pentagon codes including keyed flats. It gives no graph functional on G27 and assumes no universal product rigidity. Independent Codex review checked contraction, restriction and elimination. This is a written argument.
