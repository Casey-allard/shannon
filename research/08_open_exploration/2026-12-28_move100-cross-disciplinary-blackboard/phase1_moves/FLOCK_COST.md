# Three coordinated shifts and the cost of the empty site

[Earlier test](TEMPERATURE.md) · [G223](../G223.md) · [Rational replay](../checks/flock_cost.py)

M100.462's uniform example had zero first variation. Here the group
pays a strictly positive first variation. The hidden assumption that
the requisite donors will still exist at low mismatch fails on a line.

## A paid collective change

Write $W=(I+sA(C_7))^{\otimes n}$, $E=p^TWp$, $U=Wp/E$.
First-order stationarity on the probability simplex requires $U\ge1$
with equality on the support. For one use, take $s=14/25$ or $57/100$.
Solve $Wm=1$ on the six positions other than 3, with $m_3=0$.
Explicitly $m=(c,b,a,0,a,b,c)$ where
$a=1-sb$, $c=a/(1+s)$ and $b+s(a+c)=1$.
Then $p=m/\sum m$ is stationary, $U=Wm$, $U_3>1$.

Add any subset of the following rows to m, scaled by 9/4000,
and normalize by the original sum.
~~~
-100   50    0    0   0    0   50
   0   40  -62   22   0    0    0
   0    0    0    0  22  -62   40
~~~
The replay checks nonnegativity, conservation and all eight choices
at each endpoint. Every single and pair increases the energy. For
the sum d of all scaled rows, $2U^Td>0$ yet
$2U^Td+d^TWd<0$. The first row has negative W inner product with
each of the other rows. This is a stationary saddle, not evidence of
an escape from a local minimum or of a larger code.

## What small mismatch forces in every power

Fix an axis i and the other letters t. Put
$m_j=\sum_v W_{n-1}(t,v)p(j,v)/E$ with the same penalty s.
Then $U_j=m_j+s(m_{j-1}+m_{j+1})$ on this line.
At an occupied j the conditional probability of a mismatch in i
given the first word under the joint law $p_xW(x,y)p_y/E$ is
$R_j=1-m_j$. Its mean over first words is $r_i$ since the first
marginal is p by stationarity. Write $r=\sum_i r_i/n$.

For every $0.56\le s\le0.57$, retain occupied words with $R_j<0.19$
for this axis. No two retained letters are adjacent, since then
$R_0\ge s m_1>0.56(0.81)$. If 0 and 3 survive, add
$U_1-sU_0$ and $U_2-sU_3$ to get
$$
(1+s-s^2)(m_1+m_2)-s^2(m_6+m_4)\ge 2(1-s).
$$
Hence $R_0+R_3\ge s(m_1+m_2)>0.38$, impossible.
The distance-two graph is a seven-cycle with no triangle. Each
remaining line thus has at most two letters, separated by two if
both occur. The mean discarded mass for a uniform axis is at most
$r/0.19$ by Markov. Simultaneous deletion could cost $nr/0.19$.

In particular a stationary separated code has zero mismatch, so
[M100.462](TEMPERATURE.md) excludes **every** improvement whose
donors lie on one line, even with recipients elsewhere. This uses
the seven-cycle and the prior two-donor spectrum. On the pentagon
the distance-three argument does not apply, and the separated
diagonal and keyed examples in the earlier replay have singleton
lines. No analogous claim is made for general graphs.

## Why counting the remaining choices fails

Append the sum of all letters modulo seven to any separated code.
Every line in every direction now has at most one word, separation
persists and the rate cost vanishes. This operation need not preserve
stationarity. Any rate argument from line occupancy alone loses the
essential constraint. The still usable information concerns other
lines. For example at a retained 0, $U_1\ge1$ forces
$s m_2\ge1-s m_0-m_1\ge1-s-R_0/s$.
The contribution at 2 may come from many tails. At zero mismatch
this forces at least $(1-s)/s$ at both offsets ±2 even for a singleton.
A bound must control the reuse of those contributions across axes.
