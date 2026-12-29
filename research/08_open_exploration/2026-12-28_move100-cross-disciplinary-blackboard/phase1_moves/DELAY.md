# Can a repeating background carry the missing rate?

[Fixed-width cuts](SWITCH.md) test equality at a fixed weight. They do not exclude a slope of 1.111921 in the [rare-marker problem](RARE_MARKERS.md). Here the extra hypothesis is that **every walk** between specified endpoints is usable, including all allowed changes to its timing. It gives an exact obstruction and a reduction to a periodic version. Neither conclusion bounds unrestricted codes.

Use the weighted pentagon. Heavy notes 2 and 3 are confusable with each other. The light notes are neutral 0 and markers 1 and 4. Confusable means equal or adjacent. Require distinct walks of the same duration with the same start and finish to be separated somewhere, counting parallel edges separately. This suffices for a lower construction by fixing endpoints, since there are only finitely many endpoint pairs.

## Arbitrary waits at a fixed note

Give every vertex one heavy self-loop. All other edges are light. **Each strongly connected component of the light graph containing an edge internally is a simple directed cycle.** In particular even hidden states and arbitrary shared return paths give weighted growth at most $1+x$.

Work inside one component. Write $P(i,j)$ if confusable walks of equal duration from a common source can reach $i,j$. It includes the diagonal. Taking confusable next steps preserves $P$. Two **distinct edges** from a related pair can never emit confusable notes and reach one vertex, since appending them would give a forbidden merge.

Suppose first that some light edge emits a note confusable with the heavy note at its source. Then its endpoints are related, by waiting on one side. Call such related endpoints of any light edge $a\to b$ a related pair along the edge. Its label must be distinguishable from the heavy note at $b$, by the forbidden merge with a wait at $b$.

For any further edge $b\to c$, we have $P(b,c)$. If the two labels are confusable, advance both from $(a,b)$. Otherwise they are 1 and 4 in some order, and the second is confusable with the heavy at $b$ by the preceding paragraph. Advance against a wait from $(b,b)$. Strong connectivity propagates this to **every** light edge.

Now use two consecutive positions on one walk. Given $P(i,j')$, $P(i,j)$ and light edges $j'\to j$, $i\to u$, we have $P(u,j)$. Either compare the two light edges or compare $i\to u$ against waiting at $j$, exactly as above. Thus for two equal-length light walks starting together, we can maintain both the aligned pair and the pair with the second walk one step behind. Initially use any incoming edge to the common start for the lag. Advance the first walk by the rule, then the second by the same rule with roles exchanged. If the two last edges are distinct and have a common target, this last application gives a forbidden merge in either case. Strip identical final edges first if necessary. This argument only needs existence of each related pair. It does not assume a single alignment works for every prefix.

If only a destination is compatible with its incident light edge, reverse all walks. If neither endpoint is ever compatible, opposite markers have stationary and opposite heavy notes at their endpoints. Advance the two markers in succession, each against a compatible wait. All other light pairs can advance together. Again distinct last edges cannot merge.

Two different outgoing light edges at one vertex would give two closed walks starting with those edges. Concatenating in both orders contradicts the equal-length conclusion. This proves the cycle assertion. The diagonal blocks of the weighted adjacency matrix are therefore $I+xL$ with $L$ cyclic or zero, proving the growth bound. A neutral self-loop with a heavy wait attains it.

## Arbitrary finite graphs reduce at first order to periodic notes

Let $H,L$ count heavy and light transitions of any finite graph satisfying the same endpoint condition, without mandatory waits. Its weighted growth is $\rho(H+xL)$. If $H$ is acyclic the growth tends to zero. Otherwise all entries of every $H^n$ are at most one because heavy-only walks are mutually confusable. Each recurrent heavy component is a simple cycle by the closed-walk argument, and no path joins different cycles (spend a common multiple of their lengths at either end). Take $r$ a common multiple of cycle lengths greater than twice the vertex count. Then $D=H^r$ satisfies $D^2=D$ since a long heavy walk has bounded entrance and exit and a single periodic middle.

Let $S$ be the cyclic vertices, $U=D_{:,S}$ and $V=D_{S,:}$. Cutting a walk of length $2r$ in the middle gives $D=UV$, with $VU=I$. Put
$$
 B=\sum_{t=0}^{r-1} H^t L H^{r-1-t},\qquad A=VBU.
$$
Then
$$
 \rho(H+xL)=1+\frac{\rho(A)}r x+o(x).
$$
Indeed $(H+xL)^r=D+xB+O(x^2)$. In the splitting given by $U$ and $\ker V$ the diagonal blocks are $I+xA+O(x^2)$ and $O(x)$, with both cross blocks $O(x)$. Near 1 the Schur complement changes the first block by $O(x^2)$. Substituting $1+xz$ and dividing the characteristic polynomial by $x^{|S|}$ gives local uniform convergence to $\det(zI-A)$. Root continuity around each root counts all $|S|$ roots near 1 with multiplicity. The largest real part among limiting shifts is $\rho(A)$.

There is an exact realization of this slope. At each residue $t$ of an $r$-beat clock let state $i\in S$ wait by emitting the heavy note at step $t$ of its periodic walk starting at $i$ at beat zero. A wait leaves the state index unchanged. Offer one light transition $i\to j$ for each path counted in $(VH^t L H^{r-1-t}U)_{ij}$, emitting its unique light note. The clock advances on every step. The product over a period is $I+xA+O(x^2)$, so this model has the same slope.

To check separation, pad both histories with waits to full periods with the same initial and final clock alignment. Replace each beat by three whole periods, placing its event at the original residue of the middle period and using its defining path of length $3r$. For a wait use the three ordinary periodic traversals. Each comparison at the designated position is unchanged and all extra comparisons are heavy against heavy. Distinct paths remain distinct, including parallel choices. A collision would therefore violate the original condition.

If every heavy cycle has length one, the matrix for each residue is identical since $VH=V$ and $HU=U$. Thus the fixed-note result bounds the slope by one **even with transient heavy paths**. With longer cycles the different residue matrices need only have a common relation $P$ (synchronized waits carry a related pair to any beat). Applying the cycle bound separately to each matrix cannot bound the spectral radius of their average. This leaves a concrete test for periodic melodies. A legal family with $\rho(A)/r>1.111921$ would give $c>1.111921$ by taking $x$ down to zero, hence improve the heptagon lower bound by the rare-marker transfer. The known lower control on $c$ does not imply that a single finite graph realizes it.

## Checks and scope

The [local checker](../checks/delay.py) enumerates the comparison rules and independently tests a one-pass branching example with a collision upon repetition. The argument needs the exact pentagon labels, a heavy clique and the walk hypothesis. It makes no assertion about general four-dimensional pentagon codes, keyed-flat codes, W32.3 or the Haemers graph. The [phase change construction](FLIP.md) imposes timing restrictions and is not excluded.
