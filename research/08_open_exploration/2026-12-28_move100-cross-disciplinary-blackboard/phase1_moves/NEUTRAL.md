# When two contacts still cost a full block

[Escape](ESCAPE.md) bounded the number of messages changed per move. [Joint coverage](OCEAN_SLOTS.md#when-can-an-unused-position-carry-data) kept every old message. Here discard the whole codebook if desired, change block boundaries as outputs arrive and allow separate blanks at individual pitches. The restriction concerns how many of 322 specified words a candidate touches.

## A larger channel with exact capacity 367

Use the five-pitch [Ocean seed](OCEAN_AUDIT.md) $W=N\cup A\cup D$, of size 367. The neutral set $N$ has size 322. Write $Q(x)=x+\{0,1\}^5$ modulo seven. Two words touch if their output boxes intersect. Let $L$ contain **every** five-pitch input touching at most two members of $N$. This includes $W$. The [integer checker](../checks/neutral.py) finds 1,743 words in $L$.

The [certificate](../data/neutral367.txt) gives nonnegative integer charges on 479 output cells with sum 734. Divide by two to obtain $w$ of mass 367. Direct addition gives
$$
 L\subseteq P=\{x:w(Q(x))\ge1\},\qquad |P|=8612.
$$
Thus every intermediate alphabet containing $W$ and contained in $P$ has capacity exactly 367 per five-pitch use. Indeed sample outputs independently from $w/367$. In $m$ blocks each codeword accepts probability at least $367^{-m}$, and different codewords accept disjoint events. The products of $W$ attain the bound. A search for one output per seed word with unit charges failed. Allowing halves supplied the witness. The search failure is unnecessary for the theorem.

In particular, it is insufficient to use the ten alternatives of [Three](THREE.md) together with arbitrary words meeting just two neutral references, regardless of the coordination across time. Both the graph on $P$ and the graph on $L$ are proper restrictions of the physical channel.

## Choosing positions after seeing earlier outputs

Let a finite family of partial messages have a jointly fixed separating pitch for each pair. Pad the common layout with blanks to a multiple of five. At each step a rule chooses five unused positions, an order, and independent translations and reflections of those pitch alphabets. Use the transformed coordinates to form boxes. These choices can depend on the past sampled outputs, never directly on the message. Consume every position once. The inverse transformations identify confusable pairs correctly even for reflections. Equivalently use a fresh output alphabet in the chosen frame.

For a block with $k$ blanks let $Q_*$ be the union of all completion boxes. Every accepted output occurs in exactly $2^k$ of them. If all completions belong to $P$ then
$$
 w(Q_*)\ \ge\ (7/2)^k.
$$
This applies to actual holes, for example $L$ contains 29 entire one-pitch lines. A completely blank block always accepts and is skipped in the charges below.

Put $0<q\le1$ and $C_q=367(1-q)+q(7/2)^5$. Sample from the output measure with mass $(1-q)w(y)+q/32$ per cell, normalized by $C_q$. For each message separately also consider a process sampling from this same rule conditioned **at each step** on accepting that message's current block. This is well defined by positivity. In the latter process record $K$, the number of occupied blocks admitting any completion outside $P$, and $H$, the total number of blanks in occupied blocks. Each counted block therefore admits a completion touching at least three neutral words. Let $d$ be the total number of fixed pitches in the message.

The conditional acceptance probability at an occupied block in the original process is at least $(7/2)^k/C_q$, discounted by $q$ if counted in $K$. On every accepting path, the ratio of the original path probability to the second process's path probability is the product of the stepwise acceptance probabilities. Distinct messages have disjoint accepting paths because a common path uses the same positions and frames until it reaches their separating pitch. Consequently
$$
 \sum_x C_q^{-d(x)/5}\ \mathbb E_x\!\left[
 q^K\left(\frac{7/2}{C_q^{1/5}}\right)^H
 \right]\le1.
$$
The expectation uses the second process. For a deterministic partition the counts are simply those of the message. If all occupied blocks on all paths have all completions in $P$, taking $q$ to zero gives the 367 bound even with partial messages. The positive factor for blanks means that changing a note to a blank within these covered lines cannot evade the bound.

For any $t$ with $Z=\sum_x t^{-d(x)}\ge1$, draw the message with probability $t^{-d(x)}/Z$ before using its conditioned process. Jensen's inequality yields
$$
 \mathbb E K\log(1/q)\ge
 \log Z+\frac{\mathbb E d}{5}\log(t^5/C_q)
 +\mathbb E H\log((7/2)/C_q^{1/5}).
$$
In particular for nonempty messages the following follow by integer arithmetic.

* At $t=3.25885888402$, use $q=1/2000$. Then $\mathbb E K>\mathbb E d/(5\cdot5900)$.
* At $t=3.317$, use $q=1/20$. Then $\mathbb E K>\mathbb E d/(5\cdot44)$.

For full codes of length $5m$ with rate at least 3.317, more than one block in 44 on average must leave $P$ under **every** such rule. A code sequence attaining Lovász theta would eventually meet this test. For partial codes a counted block may only have an outside completion. No actual triple contact is inferred for every filling. This necessary condition gives no strict upper improvement since many inputs have three or more contacts already.

## Is there a local phase choice?

Fix $N,B$ exactly. Allow the other four groups to use the full channel. Require $A,D$ to be internally and mutually separated and to avoid $N$. Require $H,V$ each internally separated, both avoiding $B,N$, and require $A$ to separate from $H$ and $D$ from $V$. No constraint between $H$ and $V$ is needed.

The entire domain avoiding $N$ has size 104 and is covered by 45 output cells. Avoiding $B$ as well leaves 16 covered by eight. The checker gives the cells explicitly. Thus $|A|+|D|\le45$ and $|H|,|V|\le8$. These two domains also have exact capacities 45 and eight by the same product proof.

At simultaneous equality there are **only two assignments**, the original and the global swap of $A,D$ and $H,V$. For each cover, an independent set attaining the bound must choose a different input per cell. Enumerating these choices gives 108 possibilities for each of $A\cup D,H,V$ separately. Within the union, words touching $H$ must go to $D$ and words touching $V$ to $A$. Reject a double requirement. The two surviving triples force every assignment. This rules out even replacing all four groups simultaneously at those sizes. It does not rule out trading their sizes, changing either fixed group, or coupling several leaves.

## Reproduction

Use the pinned Ocean directory with the same checks path as in the audit.

~~~bash
python3 -I -B "$checks/neutral.py" pairpass3/strongest.json
~~~

The graph-specific counts are certified on the heptagon data alone. The sampling argument works on any of the calibration graphs given a valid output cover and the stated multiplicities. It makes no inference from a particular decomposition of a maximum code on another graph.
