# High rate without a single forced step

[Phase walks](PHASE_WALKS.md) · [price certificate](SEVEN_PATHS.md) · [G192](../G192.md#adjudication) · [exact controls](../checks/opposite.py)

A forced step needs a pair separated on just one axis. The product witness in G191 uses many of them. [Strict records](RECORD.md) require them too. The hidden assumption would be that this necessity survives passage to arbitrary codes approaching capacity. Even tests using growing numbers of pairs can miss the entire obstruction.

## Distance can grow at negligible cost

For a code B of length l with K messages use b blocks, taking a greedy outer code over K symbols of minimum Hamming distance d. The size is at least
$$
 K^b / \sum_{j<d}\binom bj(K-1)^j .
$$
Every pair has at least d separating axes. For any fixed target $R<\Theta(C_7)$ choose $K^{1/l}>R$ and then a small fixed $\delta>0$ with $d=\lceil\delta b\rceil$. The volume is at most $2^{b h_2(\delta)}K^{\delta b}$ for $\delta<1/2$ by the binomial theorem, giving rate above R for sufficiently small $\delta$. Thus d can be linear at every fixed subcapacity target. By diagonal choice of increasingly good B and arbitrarily large b, d can exceed any prescribed $o(n)$ function at lengths $n=lb$ while approaching capacity. This does not preserve strict records. For d=2 one checksum block suffices.

## The local test

Fix a set J of k axes and any order in steps of two on each. Keep only pairs separated exclusively in J by consecutive steps in these orders, excluding the wrap. Every other pair already has a usable separation. For each retained pair e, the bad event is that **all** its $s_e$ steps have status R at the earlier word and U at the later one. Status variables are indexed by word and site, with layer zero fixed R and six fixed U. Avoiding all events is exactly the no-deletion cut test on J. Equivalently one can assign a separating site per pair with no complete seven-layer path in J, by reachability from layer zero.

Two events oppose when some common variable is required in opposite states. This needs a shared word with one step entering and one leaving at the same site. Reusing that word with the same demand is harmless for the following estimate.

Put $q=1/(4\cos^2(\pi/8))=1-1/\sqrt2$. Give each occurrence in layer i independent R probability
$$
 b_i=\sqrt q\,\sin((i+2)\pi/8)/\sin((i+1)\pi/8).
$$
Then $b_0=1,b_6=0$ and $b_i(1-b_{i+1})=q$. This is the recurrence used in [nontransitive dice](https://www.gathering4gardner.org/wp-content/uploads/2024/06/G4G-G4G14ExchangeBook-L.pdf#page=42), here on the six constrained transitions. It is optimal for independent probabilities by layer since a smaller maximum would force each next probability strictly higher up to the impossible last layer. Each bad event has probability $q^{s_e}$.

**Every family with maximum opposition degree D satisfying $e_{\rm Euler}(D+1)q^d\le1$ admits simultaneous cuts**, regardless of the total number of events. Indeed conditioning on one event by setting its literals can only create occurrences of nonopposing events. Thus conditioning on avoidance of any collection of nonneighbors cannot increase its probability. For completeness set $x=1/(D+1)$ for positive D. Induct on the number of avoided events. Condition first on the nonneighbors, then divide by the conditional probability of avoiding the neighbors, at least $(1-x)^D$ by sequential exposure and the smaller induction cases. This gives a conditional upper bound $q^d/(1-x)^D\le x$ and positive avoidance probability by multiplication. For D zero use the nonneighbor property directly.

## What fails globally

Write $t=3.167185$, $T=\vartheta(C_7)$ and $A=t^kT^{n-k}$. On M words every full status choice leaves average bad degree at least $M/A-1$ by the [seven-layer certificate](SEVEN_PATHS.md), using T off J. This holds on every restriction with its own size. Hence:

* Every unsatisfiable subfamily has an event with more than $q^{-d}/\exp(1)-1$ opponents. All these opponents share an endpoint with it, so at least half use the same endpoint. Every subcode larger than A contains such a family. Repeatedly deleting that endpoint gives at least $M-\lfloor A\rfloor$ distinct witnesses if positive, each measured among the words still present.
* Repeatedly remove all endpoints of an inclusion-minimal unsatisfiable family chosen within any $\lfloor A\rfloor+1$ remaining words. This produces disjoint families covering all but at most $\lfloor A\rfloor$ words, with at least $\lfloor M/(\lfloor A\rfloor+1)\rfloor$ families. Each has more than $q^{-d}/\exp(1)$ events and at least half that many messages up to rounding.
* At every fixed target between t and capacity take all axes. There are genuine codes above the target on which **every** family of subexponential opposition degree passes while every complete choice fails exponentially on average. At theta rate the same global loss holds for every positive density of axes, and d can dominate the logarithm of any prescribed subexponential test size along the constructed sequence.

The point is the quantifier. One can remove every forced transition while keeping the global obstruction, even on codes above the project's lower endpoint. Local witnesses cannot simply be stitched together. The unresolved question is whether the overlapping demands force loss in the original code itself. The heptagon price is for a restricted assignment and does not upper-bound unrestricted capacity. The distance argument also applies to products of the keyed pentagon code. Neither this cut price nor the six transition recurrence is asserted on the pentagon, W32.3 or the Haemers graph.
