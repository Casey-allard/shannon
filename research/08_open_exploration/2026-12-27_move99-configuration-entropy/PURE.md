# Separating pure contacts from the mixed-pair test

The [weighted update test](LOAD.md) has a small-fiber consequence for Move 97. A larger exact fiber may have many pure contacts, meaning only gaps zero and two. The [Move 96 path bound](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md) assumes the mixed contacts have already been excluded. Here we estimate the pure part **in the presence** of arbitrary mixed contacts. The estimate is unconditional. The comparison below shows exactly why it falls short of removing the fiber condition.

## A positive semidefinite comparison

Let $u=1/(2q)$, $q=\cos(\pi/7)$, and $s\in[u,1]$. For each word $x$ in an arbitrary code $U$ take all masks $a\in\{0,1\}^J$ with zeros outside $J$, $|J|=k$. Average uniformly and independently over masks for both endpoints, including on the same label. Use $K_s$ from LOAD and natural logarithms. Then
$$
 \frac{1}{|U|}\sum_{x,y\in U\,\mathrm{pure}}\mathbb E_{a,b}K_s(x+a,y+b)
 \le c_s^k,\qquad c_s=\tfrac12+qs.
$$
In particular at the Lovász weight the normalized pure contribution is at most **one** in every dimension.

Pure pairs with a two outside $J$ contribute zero. Within an exact exterior fiber the one-axis pure kernel is
$$
 L_s=\frac{1+s}{2}I+\frac{s}{4}A_2,
$$
where $A_j$ joins vertices at Lee distance $j$. For gap zero the masks agree half the time. For gap two one ordered bit pair succeeds with weight $s$. Set $P_s=c_s I+s(1-q)A_1/2$. At frequency $j$ put $v=\cos(2\pi j/7)$. The eigenvalue of $P_s-L_s$ is
$$
       s(1-v)(v+q)\ge0 .
$$
Also $L_s$ is positive definite since its eigenvalues are at least $1/2$. Hence $L_s^{\otimes k}\preceq P_s^{\otimes k}$. On the independent words in the fiber the latter matrix is $c_s^k I$. Summing over fibers proves the claim even for arbitrary real label weights with the corresponding squared norm. The equality frequencies of the single-axis comparison are exactly $0,\pm3$.

## Why the direct comparison fails

For each frozen candidate $(y,b)$ call its pure row the sum against all pure original partners $x$, averaging over their masks $a$. Restrict the update strategy to candidates with row at most $e^{\epsilon n}c_s^k$. This drops at most $e^{-\epsilon n}$ of all original incidences by the bound above. If the original rate is $\log T$ and $|Y|\le T^ne^{-\delta n}$, the mean frozen pure load over original incidences is now at most $e^{(-\delta+\epsilon)n+o(n)}c_s^k$. Thus a natural sufficient comparison to make this negligible against $e^{\xi n}$ with uniform exponential slack would be
$$
            \delta+\xi>\alpha\log c_s,\qquad \alpha=k/n .
$$
But this is incompatible with the coverage budget of LOAD. Put $v=(p-1)\log(s/u)$, so $w=u e^{-v}$. Since $c_s=(1+s/u)/2$, $\log c_s\ge\tfrac12\log(s/u)$. The comparison would imply
$$
 F=p\delta+(p-1)\xi+\log(1+2w)
 \ge \alpha v/2+\log(1+2u e^{-v})
 \ge \alpha\left(\log2+\tfrac12\log(2u)\right)>\alpha\log2
$$
for $\alpha>0$, by $1+z\ge 2\sqrt z$. Yet we need $F+\eta<b<\alpha\log2$ to control a typical binary option. This refutes this **particular budget comparison**. It does not say that the selected frozen rows actually attain the upper estimate, nor exclude a different kernel or a more selective choice of masks.

The same calculation works on the pentagon with its own $q,u$. It says nothing about a complement trade or the Haemers graph.
