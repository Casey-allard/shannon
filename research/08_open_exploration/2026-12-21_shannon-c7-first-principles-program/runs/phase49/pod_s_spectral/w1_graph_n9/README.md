# Phase 49 / Pod S / worker `c7-s-w1` — n9 conditional row-type transition graph & min cycle mean

**Write scope:** only `runs/phase49/pod_s_spectral/w1_graph_n9/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Built the complete conditional row-type transition graph from the actual uniform K⊥ tries of **five n9 planes** C0–C4 (nodes C0 185,C1 243,C2 139,C3 119,C4 121; total trie nodes897; **57 global types including terminal, 158 directed type edges**). Node cost `h(R)=φ(C(R))−P(d_i≠0|R)ln(1/u1)`; realized expected h sums match known Rphi to ≤3e−15. **Karp min cycle mean = −0.5888626057616761 = −ln(1/u1) < 0**, attained by deterministic-nonzero row-type self-loops **R+=(0,0,1)** and **R−=(1,0,0)** (both have h=−ln(1/u1)). Negative 2-cycles also exist (13). Closure verified: every trie child type is observed; only a depth-boundary terminal absorbing state h=0 was added. **However actual realized Rphi remains positive on every plane** (C1 .429682791149 minimum, C0 .516431574789; C2 .481310714,C3 .480685241,C4 .483797850): the negative cycle mean is a type-graph/Markov unbounded-relaxation value that ignores prefix probabilities, entry/boundary costs, and finite depth; no P9/higher-crystal Rphi≤0 counterexample found.

## 1. Graph/type construction (`01_type_graph.json`, 0.04 s)

For each K9 plane: D9=K⊥∩{0,±1}^9, weights `u1^{wt(d)}`; recursive trie over prefixes u=d_<i. At each node level i=0..8 conditional distribution q(d_i|u) over next difference symbol d_i∈{−1,0,1}; exact ordered triple (q−,q0,q+) rounded13 is type key. Cost h as above with C=Σq², P_nonzero=1−q0.

Planes/nodes/types/realized validation:

| plane | D | trie nodes | distinct types | realized Σh | known Rphi | diff |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| C0 n9bestR2 | 39 | **185** | 18 | .516431574789007 | .5164315747890065 | 5.6e−16 |
| C1 n9bestRphi | 41 | **243** | 25 | .429682791149130 | .429682791149131 | −7.8e−16 |
| C2 orbit6 split | 39 | 139 | 12 | .481310713512938 | .481310713512936 | 2.7e−15 |
| C3 orbit5 split | 33 | 119 | 10 | .480685241426419 | .480685241426418 | 2.2e−16 |
| C4 n9bestgap | 33 | 121 | 10 | .483797849566903 | .483797849566902 | 4.4e−16 |

Global graph: **57 type nodes** (56 observed + TERMINAL), **158 edges**; edge parent→child has weight h(child type); terminal h=0. All nodes/trie-data saved in JSON.

## 2. Closure / boundary

- Every child prefix of the full trie is an observed node; **all child type keys belong to the observed type set** (`all_child_types_in_graph=true`). The only added state is the depth9 boundary absorbing type **TERMINAL** with q=(0,1,0), C=1,h=0; boundary edges from the 3 level8 node types to terminal (3 unique edges) + terminal self-loop. `closure_after_terminal=true`; no other missing states.
- Thus the observed type set is closed once depth-boundary terminal is included; no non-closure gap was found.

## 3. Min cycle mean, cycles, and negative self-loops

- Karp minimum cycle mean over 57-node/158-edge graph: **−0.5888626057616761 = −ln(1/u1)**.
- Attaining cycle: **self-loop R+→R+** with R+=(q−,q0,q+)=(0,0,1), C=1,P_nonzero=1,φ=0,h=−ln(1/u1). Also **R−=(1,0,0)** self-loop gives same value; **2 negative self-loops total**. (Other 2 self-loops are nonnegative/zero.)
- **13 negative 2-cycles** also found (examples in JSON `negative_cycles_self_and_2`, e.g. involving R+ and other negative-h types). Full all-simple-cycle DFS was avoided after exponential blowup; Karp mean is exact over all cycles; negative length1/2 cycles listed.
- **12 observed types have h<0** (deterministic nonzero ±1, and several support-only nonzero types such as q0=0 with q±<1); min h=−ln(1/u1); max h=.560653582089.

## 4. Realizability / artifact analysis

- Negative self-loops are **actual finite trie transitions**: R+→R+ occurs 66 times at levels2–6 across planes (e.g. C0 prefix [0,0,0,0,0,1] level6); R−→R− also 66 times levels2–6; R+↔R− transitions at levels etc (full pairs in JSON nodes/edges). So negative cycles are not imaginary; they reflect long deterministic nonzero runs in some prefixes.
- But **type-graph cycle mean is not a crystal Rphi**: it minimizes over closed walks in a collapsed type automaton that (i) drops prefix/symbol probability weights (all edges unit), (ii) allows arbitrary repetitions/re-entry across levels/planes beyond depth9, and (iii) ignores root/entry cost and terminal boundary. In actual uniform K⊥ tries, probabilities of entering negative-run prefixes are small (e.g. C0 .03926 at [0,0,0,0,0,1], .02179 at [0,0,0,1,0]); positive-cost root/early/deterministic-zero nodes supply more expected cost. Level contributions can be negative at some levels (C0 level4 −.2103, levels6–8 −.1500) but sum stays positive .51643.
- All five actual P9 crystals remain Rphi>0 (.429682791149–.516431574789); no P9 realization of cycle mean <0 as a whole crystal, and no higher-n crystal realization found here. Product/direct-sum n12 etc also positive in prior phases. Negative cycle mean is therefore an **abstract type-graph artifact / relaxation obstruction**, not a counterexample to Rphi>0.
- No Rphi≤0 path/crystal constructed; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_type_graph.py` — full trie extraction, type graph, Karp min mean, self/2-cycle listing (~0.04 s; first DFS all-simple-cycle attempt was aborted due explosion, replaced by bounded cycles + exact Karp).
- `outputs/01_type_graph.json` (full nodes/types/edges/cycles), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
