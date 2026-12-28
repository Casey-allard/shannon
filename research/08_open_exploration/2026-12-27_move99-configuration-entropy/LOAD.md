# Allowing weighted conflicts among the frozen outputs

[B59](ACTIVATION.md) allows one shared guard to obstruct many options. We now allow a new option to see **many earlier outputs** while still requiring few neighbors among untouched originals. The outputs need no longer form a code. The proof combines the [first-eligibility decoder](PEELING.md) and the [weighted encoding lemma](COUNTING.md).

On the heptagon put $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$, and let $K_s$ be $s^{d_H}$ on closed confusable pairs and zero elsewhere. Fix $u<s\le1$, $p>1$, $\xi\ge0$ and $0<\delta<\log T$. Set
$$
 w=s(u/s)^p,\quad
 F=p\delta+(p-1)\xi+\log(1+2w),\qquad t=\lceil T^n e^{-\delta n}\rceil.
$$

## Counting sets with bounded mean load

There are at most $\exp(nt(F+o(1)))$ unordered $t$-sets with mean off-diagonal $K_s$ row at most $2e^{\xi n}$. To verify this, discard the at most $t/n$ vertices above $2ne^{\xi n}$ in their original row. Their identities cost $o(nt)$. Use the weighted encoding lemma on the remainder.

Indeed, for $V$ of size $v$ write $E_s$ for mean kernel entry on $V^2$. Hölder and the row sum at $w$ give
$$
 T^{-np}\le E_u^p\le E_s^{p-1}(1+2w)^n/v.
$$
Thus some row sum including its diagonal is at least $v^{1+1/(p-1)}[T^p(1+2w)]^{-n/(p-1)}$. Stop the deterministic maximum-row recording algorithm at size $v_0=\lceil t\exp(n(F+\epsilon))\rceil$ for fixed $\epsilon>0$, using removal threshold $2ne^{\xi n}$. If $v_0\ge7^n$ no recording is needed. Otherwise at sizes $v>v_0$ the row bound exceeds two eventually, so removing the diagonal costs at most a factor two. While $v\in(y,2y]$ the total charge is at most $2y(2ne^{\xi n}+1)$ across all recorded vertices, since each remaining vertex exits once and gains at most one per step. Summing over dyadic ranges starting at $v_0$ bounds the number recorded by
$$
 O_p\!\left(n e^{\xi n}\left(\frac{T^{np}(1+2w)^n}{v_0}\right)^{1/(p-1)}\right)
 = O_p(nt e^{-\epsilon n/(p-1)}).
$$
The record costs $o(nt)$ nats and determines the residual container. Selecting at most $t$ members there costs at most $nt(F+\epsilon+o(1))$. Send $\epsilon$ to zero.

## Consequence for the evolving neighborhoods

In [PEELING](PEELING.md) replace the condition $N(z)\cap Y=\varnothing$ by
$$
                  \sum_{y\in Y} K_s(z,y)\le e^{\xi n}.
$$
The update removes $N(z)\cap R$ as before. Repetitions are impossible as an earlier output has no neighbors left in $R$. The decoder is unchanged. The mean off-diagonal row of the chosen set is at most $2e^{\xi n}$ by summing backward loads. For $K=\lfloor e^{\eta n}\rfloor$, menu threshold $\lceil e^{bn}\rceil$ with $b>F+\eta$, uniform choices reach depth $t$ with probability at most $\exp[-nt(b-F-\eta-o(1))]$.

In particular under equality, start with **any** code of size $T^ne^{-o(n)}$. For every fixed $b>0$ and $s>u$ up to one, choose $p$ large and then fixed sufficiently small positive $\delta,\xi,\eta$ with $\eta<\delta$ and $F+\eta<b$. There exist $Y$ of size below $t$ and $R=U\setminus N(Y)$ losing an exponentially small fraction of originals, such that at **every** $x\in R$, apart from fewer than $\lceil e^{bn}\rceil$ words $z\sim x$, one has
$$
 |N(z)\cap R|>e^{\eta n}\quad\text{or}\quad
                 \sum_{y\in Y} K_s(z,y)>e^{\xi n}.
$$
The second alternative requires exponentially many guards, and on distant contacts it requires proportionally more. The set $R$ is still a code. The union with $Y$ may fail independence.

## A distance consequence

For any fixed shift $a\in\{0,1,-1\}^n$, the translated set $R+a$ is independent. Use a Gram representation of $K_u$. Bessel's inequality applied to the sum of the output vectors gives
$$
 \sum_{x\in R}\left(\sum_{y\in Y}K_u(x+a,y)\right)^2
 \le\sum_{y,y'\in Y}K_u(y,y')\le |Y|(1+2e^{\xi n}).
$$
Thus for fixed $\rho>0$ with $2\rho\log(s/u)<\delta+\xi$, only an exponentially small fraction of $x$ can receive even $e^{\xi n}/2$ in $K_s$ load at distance at most $\rho n$. The estimate is uniform per shift, so it holds in expectation over **any common distribution of shifts**. It need not hold for shifts chosen after seeing $x$.

For example choose $J$ of $k$ axes and a uniform positive binary mask on $J$, with $k\log2-bn=\Omega(n)$. For a uniform $x\in R$ and such an independent mask $a$, with exponentially small exception either there are more than $e^{\eta n}$ residual neighbors of $x+a$, or the frozen load from distances greater than $\rho n$ exceeds $e^{\xi n}/2$. One may also restrict **all** update menus to these same shifts. Then every frozen output is $y=x'+a'$ from a removed original. If $x+a\sim y$, the originals have no three, every two lies in $J$ and some two is required by independence. A one is not automatic. This last distinction is exactly the mixed-pair issue of [Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md).

This sweep statement also applies to the pentagon with its own constants and alphabet size. The heptagon three-step exclusion uses its own cycle. No general spectral point is asserted.

## When the alternative forces mixed contacts

Use the menu restriction to positive masks on $J$ in every step, $k\log 2-bn=\Omega(n)$. Suppose a residual original $x$ lies in an exact exterior fiber of the initial code of size $\le e^{\zeta n}$ for fixed $0\le\zeta<\min(\eta,\xi)$. At most that many residual neighbors of $x+a$ can share its exterior. At most that many frozen outputs can have an origin sharing it either, since each step consumes a distinct pivot. Every other hit exhibits an actual one outside $J$, and a two inside $J$ by independence. Thus with exponentially small exception in the **joint** draw of $x,a$, such an $x$ has one of the following.

- More than $e^{\eta n}-e^{\zeta n}$ mixed residual partners touching this specific shifted word.
- More than $e^{\xi n}/2-e^{\zeta n}$ in distant weighted load from a fixed small pool of frozen outputs whose distinct original pivots are mixed partners of $x$.

The exceptional fraction bound need not hold after conditioning on exponentially rare fibers. The small-fiber hypothesis is not automatic. In particular a product can place an entire factor on $J$. Within one exterior fiber a pure pair (gaps zero or two only) can contribute even under the common orientation. In one coordinate with gap two the two masks must disagree, and the resulting gap is one. At gap zero the resulting gap is their bit difference. Hence in this pure case distance between the shifted words equals mask distance exactly.
