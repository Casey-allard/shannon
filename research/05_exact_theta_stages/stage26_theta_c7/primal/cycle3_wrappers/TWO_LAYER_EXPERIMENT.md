# Constructing and retiming codes on two checksum layers

Let $G$ be the subgraph of $C_7^{\boxtimes7}$ induced by the words whose coordinate sum is 0 or 3 modulo 7. We constructed **3,024** independent words. Every other admissible word conflicts with the construction. In a separate experiment, even freely retiming one coordinate in three archived codes, with up to two messages per retained six-coordinate prefix, gives at most **3,840** words across 672 families. The project lower bound requires at least 3,904. A separate complete-coset experiment subsequently produced 3430 independent words, with every puncture injective. [Stronger two-layer construction](COSET_PACKING.md) The previously established upper bound for unrestricted $\alpha(G)$ is 4,327. [Two-layer kernel bound](SUM_LAYERS.md) · [Current lower witness](../mixed700/README.md)

## A 3,024-word construction

Take one of the 108 independent four-letter prefixes $u$ in the archived seed, and let $h$ be the sum of its coordinates. Form suffixes
$$
 (x,\ y,\ \ell-h-x-y),\qquad y=3x+c\pmod7,
$$
where $x$ ranges over the seven letters and $(\ell,c)$ ranges over $(0,0),(0,2),(3,1),(3,3)$. Different prefixes already distinguish their words. Within each layer, at fixed $x$ the two choices of $y$ are at distance two. For successive $x$ rows, confusability at fixed sum would require $\Delta y\in\{0,-1\}$, whereas $\Delta y\in\{1,3,5\}$. Across layers, a confusable difference must be $(1,1,1)$, the only signed unit-step triple summing to 3. It changes $c=y-3x$ by $-2$, carrying $\{0,2\}$ to $\{5,0\}$, disjoint from $\{1,3\}$. This gives $108\cdot28=3024$ words. The verifier expands the formula, checks all words physically, and marks the full conflict neighborhoods of the 3,024 words. Together they cover all $2\cdot7^6=235,298$ admissible centers. [108-word seed](../../../../02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt) · [Construction and maximality verifier](check_layer_construction.py)

The inner three-coordinate construction is optimal at 28 for these two sums. At a fixed sum, successive $x$ rows forbid the two positions $y$ and $y-1$ above an occupied $y$. A seven-row dynamic program with circular closure, using the 29 independent row masks of $C_7$, gives at most 14 per layer, and the construction attains 14 in each. Any construction with an independent set of four-coordinate prefixes and arbitrary three-coordinate suffixes therefore has at most **3,388** words: the tensor heptagon kernel gives $\alpha(C_7^{\boxtimes4})\le121$, and $121\cdot28=3388$. The same cap permits independent choices of the four-prefix code in each layer. [Rational heptagon kernel](SUM_LAYERS.md)

## Allowing arbitrary changes in one coordinate of archived codes

For each source $C$ and timed slot $j$, keep the set $P$ of **all distinct** projections of its words onto the other six coordinates. For each $p\in P$ and relative sign vector $s\in\{\pm1\}^6$, allow both timed values $-s\cdot p$ and $3-s\cdot p$. Any independently chosen subset is eligible. The experiment permits new physical words and two legal words above one projected prefix. Translating or reflecting the timed coordinate absorbs any common offset and reverses the orientation of the two layers. Replacing $s$ by $-s$ is the isometry $y\mapsto3-y$ in the timed coordinate, leaving 32 distinct sign tests per slot.

There are $2|P|$ candidate vertices. A collection of $m$ disjoint pairs of physically confusable candidates proves an upper bound $2|P|-m$. The verifier first finds a maximum matching between the two layers, then adds disjoint physical pairs within each layer among leftover vertices. It checks every matched endpoint for disjointness and all seven coordinates for physical confusability. The bounds do not require optimality of the final matching.

| Source | Slot 1 | Slot 2 | Slot 3 | Slot 4 | Slot 5 | Slot 6 | Slot 7 | Worst cap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Stage 22 functional 3,684 | 3,723 | 3,723 | 3,734 | 3,726 | 3,169 | 3,613 | 3,751 | 3,751 |
| Stage 22 released 3,686 | 3,721 | 3,721 | 3,733 | 3,732 | 3,162 | 3,546 | 3,735 | 3,735 |
| Bundled Gao 3,686 | 3,810 | 3,840 | 3,827 | 3,810 | 3,821 | 3,156 | 3,787 | 3,840 |

Each table entry is the largest matching-based cap over its 32 sign orientations. A 3,904-word successor must place **at least 64 words on at least 32 new six-coordinate prefixes** beyond the corresponding Gao projection, for every slot and orientation. The required counts are at least 153 words on 77 new prefixes for the functional source and at least 169 words on 85 for the released source. Two-coordinate changes can introduce genuinely new prefixes. The matching gates give a finite criterion for deciding whether such a proposal has expanded the projected support enough. [Stage 22 functional source](../../../../02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func.txt) · [Released source](../../../../02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_release_from_func.txt) · [Gao source](../../../../../external/c7_proof_bundle/certificates/witness_k7_3686.json) · [Matching checker](check_layer_retiming.py)

From the repository root, use Python with NumPy and SciPy.

```sh
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/check_layer_construction.py
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/check_layer_retiming.py
```
