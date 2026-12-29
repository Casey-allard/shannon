# Mixed rows can require a third large evaluation

[Signed clique theorem](SURPLUS.md) · [Verifier](../checks/feed.py)

B122 chooses two hard evaluations per active board. A failed edge count alone might still leave a collision using those same directions. Here we rule out **every** such assignment for a particular signing, even though another direction gives an explicit collision. We also bound what arbitrary signs can do with a sublinear number of exceptions.

## Construction

Use the five forms in order $22,25,31,36,13$. A board difference in $D$ is hard at a port if the absolute evaluation is at least two. Up to negation the only nonzero differences hard at at most two ports are $A,B$ below. The third row of the table is an additional choice.

| Difference | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $A=(1,2)$ | −1 | −2 | −2 | 1 | 0 |
| $B=(2,-1)$ | 2 | −1 | −2 | 0 | −1 |
| $C=(2,1)$ | −1 | 2 | 0 | −2 | −2 |

Use four levels $R,U,V,W$ of sizes $2p,p,p,t$ with $3\le t\le p$, both multiples of three. Here $t$ denotes a count. Let $m=4p+t$. Each port is used once. Indices within lists are cyclic, starting at zero.

* In each level group each of ports 1 and 2 separately into consecutive triples.
* Pair port 3 of each root in $R$ with port 4 of the preceding root.
* Group port 3 of $U_i$ with port 5 of roots $2i,2i+1$.
* For the lists $U\to V$ and $V[:t]\to W$, group port 3 of target $i$ with port 4 of source $i$ and port 5 of source $i+1$.
* Within each of $V[t:]$ and $W$ pair port 4 with the preceding port 5.

There are $5m/3+p$ outputs. Choose $t/p$ tending to $1/(\rho-5/3)-4\in(0,1)$ for the target. Take connected covers of growing girth as in [B120](REGULAR.md). The base is connected through the roots and each subsequent level, so all proportions persist. Choose signs after lifting.

## Separating the two tests

For an assignment from $0,\pm A,\pm B$, an active root must have a predecessor using $\pm A$. Otherwise its port 3 contributes $\pm2$ alone. Thus any active root cycle uses only $\pm A$. Its signs must propagate with the port 4 contribution opposite to port 3. Use positive coefficients on each cycle except for one negative port 4. This makes propagation inconsistent around the cycle. All roots vanish and then each subsequent level vanishes by its port 3 equation. This holds simultaneously for all choices of the other signs.

Give port 1 triples signs $++-$, port 2 triples signs $+++$ and the final pairs in $W$ opposite signs. Assign $C$ on all of $W$ and zero elsewhere. Port 3 vanishes. Port 1 triples give $-1$, port 2 triples give $6\equiv-1$, and the final pairs cancel. This collision lifts. Thus the minimum over missed nonzero assignments of the maximum number of hard evaluations at a board is **exactly three**.

## Sparse exceptions cannot force a repair cost of positive rate

For **any** signs on this family and any $e=o(m)$, at most $\exp(o(m))$ missed assignments use more than two hard ports at at most $e$ boards. Indeed record the exception locations and their differences at subexponential cost. Intact root cycles have at most three possibilities each and there are $o(m)$ such cycles by girth. On a root cycle with exceptions, cut at them. Each intervening run has an active prefix followed by zeros. All active entries except possibly the last are signed copies of $A$, with signs determined by the initial sign. The last may use $B$ instead. For a run of length $l$ there are at most $1+4l$ choices. There are at most $e$ runs, giving product at most $(1+4m/e)^e$ for $e>0$.

Only the end of each active prefix and exceptional roots can send a nonzero port 5 downstream. Hence $O(e)$ locations can be active in $U$, including its exceptions. The same bound applies in the next two levels since each source has at most two outgoing ports. This proves the count.

Consequently some $o(m)$ extra linear letters eliminate all these nonzero differences simultaneously. For $N$ such differences use $\lceil\log_{7/3}(N+1)\rceil$ independent uniform linear forms. The expected number surviving is $N(3/7)^r<1$ for this choice of $r$. This does not repair the unrestricted encoder. In particular the displayed tail collision uses a positive fraction of three-hard boards. To force a positive repair rate in this family by counting distinct differences, one must allow extensively many boards beyond the two-hard choices.

## An exact counting test on the last level

Allow arbitrary signs on the final pairs. Work on $W$ alone and write $w$ for its size after lifting. Restrict each difference to $\pm C,\pm(1,-2)$. Equivalently the fourth and fifth values are $2a,2b$ with $a,b$ independent signs. The first two are $(3a-b)/2,(-a-3b)/2$, and the third is ternary. Each final pair forces opposite signed contributions, leaving one free bit per pair. There are $2^w$ such configurations before testing the first two layers.

Choose first- and second-layer incidence signs independently and uniformly. A triple with $j=0,1,2,3$ absolute twos and the remaining magnitudes one passes with probabilities $p_j=3/4,1/4,1/2,1/4$ respectively. Under a uniform choice of the free bits, each triple uses six distinct bits by high girth. Thus $j$ has the binomial $(3,1/2)$ law. The different triples need not be independent under the free bits. Conditional on those bits their tests are independent under the random incidence signs. By arithmetic-geometric mean, the expected number of missed differences in this family is at least
$$
 2^w(p_0 p_1^3 p_2^3 p_3)^{(2w/3)/8}=(3/2)^{w/12}.
$$

So even with the root twist and arbitrary final pair signs, some choices of the other signs admit exponentially many differences with extensive three-hard support. This average gives no guarantee for every signing. Moreover **one** additional letter evaluating form 4 on a fixed board of $W$ kills this entire family. A large count of differences alone cannot replace the clique argument in [B122](SURPLUS.md).
