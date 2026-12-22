# Phase 49 submission — `c7-s-w1`: n9 conditional type graph; negative cycle mean artifact

**Scope:** Phase 49, Pod S, task-216. Write scope only this directory.
**Verdict:** Full row-type graph for5 n9 planes C0–C4: nodes185/243/139/119/121, global57 types incl terminal,158 edges; realized h sums match Rphi≤3e−15. Closure holds after adding depth9 terminal h0. Karp min cycle mean =−.5888626057616761=−ln(1/u1), attained by deterministic-nonzero self-loops R+=(0,0,1),R−=(1,0,0) (2 negative self-loops,13 negative 2-cycles). Actual triangles R+→R+ are real finite trie transitions (66 each levels2–6), but type graph ignores prefix probabilities/entry/terminal/finite depth; actual Rphi positive all planes C1 .429682791149 min to C0 .516431574789. No crystal Rphi≤0 counterexample; negative mean is abstract relaxation artifact. No finite-only Θ claim.

## 1. Graph/validation

Per plane table: C0 D39 nodes185 types18 realized .516431574789 diff5.6e−16; C1 D41 nodes243 types25 realized .429682791149 diff−7.8e−16; C2 D39 nodes139 types12 realized .481310713513 diff2.7e−15; C3 D33 nodes119 types10 realized .480685241426 diff2.2e−16; C4 D33 nodes121 types10 realized .483797849567 diff4.4e−16. Global57 type nodes(56 observed+TERMINAL),158 edges; edge weight h(child). h(R)=φ(C)−Pnonzero ln1/u1, C=Σq².

## 2. Closure/min cycles

All trie child types observed; only TERMINAL q=(0,1,0),h=0 added for depth9 leaves (3 boundary edges+selfloop); closure true. Karp min cycle mean=−.5888626057616761=−ln(1/u1), arg self-loop R+=(0,0,1), also R−=(1,0,0); 2 negative selfloops,13 negative 2-cycles;12 types h<0; max h .560653582089. All-simple-cycle DFS aborted after explosion; Karp exact, negative length1/2 cycles listed.

## 3. Realizability

Negative selfloops actually occur in tries: R+→R+ 66 times levels2–6; R−→R−66 times; cross pairs etc; e.g C0 prefix [0,0,0,0,0,1] prob.03926 at level6. But cycle mean ignores prefix/edge probabilities, entry/root cost, terminal boundary and arbitrary repetition beyond depth9; actual trie expected h sums positive (some levels negative e.g C0 level4−.2103,levels6–8−.1500, total .51643). No P9/higher crystal realizes Rphi≤0; negative cycle mean is abstract graph artifact, not counterexample. No finite-only `Theta(C7)` claim.

## 4. Files

`scripts/01_type_graph.py`; outputs `01_type_graph.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`.
