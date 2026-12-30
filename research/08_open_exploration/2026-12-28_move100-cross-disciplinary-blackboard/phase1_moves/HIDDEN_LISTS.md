# How much of a proposed coloring must be examined?

[Sphere lists](SPHERE_LISTS.md) · [G182 correction](../G182.md) · [exact checks](../checks/hidden_lists.py)

[Ambient samples](AMBIENT_SAMPLE.md) defeat fixed scalar tests but do not give the observer a purported solution. Allow the observer to read whole candidate lists **with the proposed colors**, adapt to the replies and even query each color separately. The list maps are fixed before observation.

## Separation between local evidence and actual cost

Write $D=7/2$, $L=n^4$, $T=\vartheta(C_7)$, $c=\Theta(C_7)$. A query specifies an output y and returns all chosen inputs in $B_y=y-\{0,1\}^n$ with their colors. Distinct inputs are required. All lists have size $L(1\pm 1/n)$. The following statements compare distributions over families. Computation between queries is unrestricted.

* Given **any** prescribed $q_n=e^{o(n)}$, one distribution has a valid coloring with $(D/c)^{n+o(n)}$ colors. Another requires at least $(D/2.94)^{n-o(n)}$ colors even after arbitrary recoloring. They use the same public palette for the proposed assignment. Transcript total variation tends to zero uniformly over all strategies making at most $q_n$ full queries. Even the raw lists before deduplication can be queried separately up to $q_n$ times per color.
* With a known code instead of unknown optimal ones, we can use $q_n=\lfloor1.03^n\rfloor$ and $(D/3)^{n+o(n)}$ colors on the valid side. The same hard side bound applies. These two parameter choices are separate.
* Even after deleting all but an $e^{-o(n)}$ fraction of the hard family its color requirement has the same exponential lower bound. This follows from the bound on its largest independent subset.

These are obstructions to inferring the rate from local list inspection. One may still examine a full description of an encoder or unboundedly many lists. Nothing here forbids verifying a given structured construction.

## Coupling proof

Choose a separated n-code of size M. In the first case use a maximum code and $p=1/[n^8(q_n+1)^2]$. In the second take $M=\lfloor(13/4)^n\rfloor$ using powers of the 367 witness with padding and thinning for all large n, and $p=(12/13)^n$. Put
$$
 h=pM/D^n,\quad K=\lceil L/h\rceil,\quad v=h/2^n.
$$
Use K independent colors. In the valid experiment give each a uniform translate of the code and retain each word independently with probability p. In the other experiment include each word independently with probability v per color. Collapse repeated inputs to their least color. For a query the **raw** reply includes repeats. One raw full query can be assembled by one query per color. Even a separate query per color per round with different outputs is allowed for raw replies. To answer a query about just one color after collapse, read all raw colors on that box. Thus the per-color budget on raw probes suffices for $q_n$ ordinary collapsed-list queries in total. We do not claim the separate budget after collapse.

Fix a color and a history. Condition on the observer's random coins, so conditioning on a feasible transcript just imposes the past answers on each color separately. Skip words in previously queried boxes since their statuses are known. At the next query, the fresh set U is a subset of one box. In the planted law at most one word there is present. Without conditioning each word has probability v. In the independent law the fresh statuses remain independent. A categorical distribution with point masses v and remaining mass on no hit differs from independent Bernoulli trials by at most $2h^2$ in total variation, by bounding the expected number of successes accompanied by another success.

After j prior misses, the planting misses all with probability at least $1-jh$. Conditional on any specified fresh hit, each earlier box tests at most one other word of the translated code. Therefore the probability of missing them all given that hit lies between $1-jp$ and one. Each fresh conditional hit probability lies between $v(1-jp)$ and $v/(1-jh)$. For $qh<1/2$ the resulting additional total variation is at most $2jph$ since $h\le p$.

After any hit in that color, condition further on the translation. Remaining retention bits on fresh words are independent, and at most one can be tested. The fresh-hit probability is at most p. The comparison law gives at most h. Under the planting the chance that this color has seen a hit in j probes is at most $2jh$ by the preceding no-hit bound, also for adaptive choices. Pad stopped strategies to the budget. Summing the conditional errors in expectation under the planted history by sequential coupling gives
$$
 d_{\rm TV}\le O(Kq^2hp)=O((L+1)q^2p)=o(1).
$$
This uses actual repeat consistency and allows interleaving different colors. Both laws have raw list counts of mean $Kh\in[L,L+1]$ and binomial tails at every output. Conditional on a planted list count its input labels are independent uniform words within the box. In the independent law the raw word-color pairs sample without replacement conditional on their count. There too the chance of repeating a previous word on each successive draw is at most $4L/2^n$ for counts at most $2L$ and large n. Four repetitions anywhere have probability at most $7^n (2L)^4 (4L/2^n)^4=o(1)$. Thus the same concentration as in Sphere Lists with half tolerance gives the required distinct-input counts. Condition on these events and on the hard bound below, changing transcript distances by $o(1)$.

## The hard bound, including the pentagon control

After collapse the independent sample has independent inclusions with probability $1-(1-v)^K\le (L+1)/2^n$. Use the [Kleitman–Winston argument](https://arxiv.org/abs/1412.0940) of [G116](../G116.md) with $a=11/50$ and $u=1/(2\cos(\pi/7))$. Writing H for binary entropy in nats, the checked inequalities are
$$
 Tu^a<2.92,\qquad T\exp(H(a)+a\log(2u))<5.76 .
$$
In any pool of size $m>5.76^n$, the average row of $(I+uA)^{\otimes n}$ sums to at least $m/T^n$ by PSD and the constant mode. Changes on at most $an$ positions contribute at most $(n+1)\exp(n[H(a)+a\log(2u)])$ per row. Further positive entries are at most $u^{an}$. A maximum-degree pivot thus deletes at least $m/(2\cdot2.92^n)$ neighbors when selected. Remove pivots deterministically, recording and deleting neighbors only when a pivot belongs to the independent set. Stop at the stated threshold. Replaying the record gives containers of size $5.76^n+O(n\cdot2.92^n)$ including the record, with log count $O(n^2\cdot2.92^n)$. In each, expected sample size is at most polynomial times $2.88^n$. A binomial tail at $2.94^n$ beats the log count. Every independent subset thus has size at most $2.94^n$ with high probability.

For the pentagon use $D=5/2$, $u=(\sqrt5-1)/2$, $T=\sqrt5$ and replace the three constants 2.92, 5.76, 2.94 by 2.03, 4.05, 2.05. The first comparison still works at **known exact equality**. Thus a discrepancy on generic inputs is not a strictness proof. There is no graph-universal assertion about W32.3 or Haemers.

## A necessary global count for the rate

The comparison suggests counting entire families even when a proof at the target itself can have no entropy to work with. For a fixed $r\le T$, let $F(r)$ be the supremum over sequences of positive integer budgets $K_n=(D/r)^{n+o(n)}$ of
$$
 \limsup_n \frac{\log(1+\#\{S:\ S\text{ has the stated flat lists and }\chi(S)\le K_n\})}{n L D^n}.
$$
Count distinct **uncolored** input sets. Write $\rho=\log r/\log c$. For $\log_7 D<\rho\le1$,
$$
 \boxed{(1-\rho)\log7\le F(r).}
$$
For each $0<a<2u/(1+2u)$ with $Tu^a<r$,
$$
 F(r)\le \log(T/r)+H(a)+a\log(2u).
$$
Thus $F(T)=0$ irrespective of equality. A strict test is available at **three**, a rate already achieved in one use. If $F(3)<\log7(1-\log3/\log T)$ then $c<T$. Conversely
$$
 \log c\le \frac{\log3}{1-F(3)/\log7}.
$$
Here $F(3)\le\log(7/3)$ by counting subsets of size at most $(1+1/n)LD^n$, and the sharper estimate above is still far too large. Numerically the known capacity lower bound gives $F(3)\ge0.13632$ nats per site per message, the strictness threshold is about $0.16331$, and the container estimate at $a=0.173$ gives about $0.57931$. These rounded comparisons are illustrative. The symbolic inequalities are the test. The upper inequality on its own is not a construction.

**Lower proof.** Take $b=\lfloor\rho n\rfloor$, $A=A_b$ and $K=\lceil LD^n/A\rceil$. In each color independently translate a maximum b-code and append an independent uniform tail of length $n-b$ to **each word**. Prefixes already separate within each color. A fixed output box receives at most one hit per color. Its hit probability is $A/D^n$ by translation and uniform tails, with uniform input in the box conditional on hitting. The previous binomial and duplicate estimates give flat lists after collapse with probability tending to one.

Of the $KA\sim LD^n$ rows, the expected fraction with a prefix repeated in another color is at most $(K-1)A/7^b=o(1)$. Fix translations with a vanishing repeated fraction and conditional success probability at least half, by averaging. Unique prefixes remain visible even without colors after deduplication, so a resulting set determines their assigned tails. At least $7^{(n-b)(1-o(1))KA}/2$ distinct sets result. This argument uses the independent freedom of unselected tail positions, not independence of choices at occupied sites.

**Upper proof.** Use the same deterministic containers as above with arbitrary a and size bound $V_n=\exp(n(\log T+H(a)+a\log(2u)+\epsilon))$, absorbing the record by allowing slack. For a colorable family specify K such containers. The log number of choices is $O(K n^2(Tu^a)^n)=o(LD^n)$ by $Tu^a<r$. Then choose the input set from their union of size at most $KV_n$. Its cardinality is $(1\pm1/n)LD^n$ by incidences. The binomial upper bound and $\epsilon\downarrow0$ give the claim.

**Independent-set version.** An upper bound on the logarithmic count of ordinary separated sets of size $3^{n+o(n)}$, normalized by n times their size, below the same threshold also suffices directly. The lower construction then uses just one prefix code of length b and arbitrary independent tails. In particular a proposed counting argument must handle this arbitrary-tail family even if it has proved rigidity for a whole maximum code. [FRESH](FRESH.md) rules out abundant independent displacements at high rates, but perturbing positions in an existing code is different from appending unused positions to a shorter one.
