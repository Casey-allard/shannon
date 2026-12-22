# Phase 49 / W4 — observed row-type transition graph, negative states/cycles, realizability gap

**Worker:** `c7-pod-s/c7-s-w4` (task-216, tree-6be26c8968d658d3)
**Write scope:** `runs/phase49/pod_s_spectral/w4_independent_cycles/` only.

## 0. Bottom line

- Extracted exact conditional row types q(d_i|u)∈Δ3 from eight crystal D-tries:
  n9 baseline (D39), n9 Rphibest (D41), n12 D171/D149/Rphibest/tensor
  Rphimin² (D171/149/141/121), n15 n6best⊕n9 (D429), n18 n9best² (D1521).
  Trie reconstruction reproduces each Rphi exactly (e.g. n9 baseline
  `.516431574789`, n9 Rphibest `.429682791149`, n12 D171 `.638258822395`,
  n12 D149 `.661998980405`, n15 `.843853624984`, n18 `.890?` not used here;
  n18 n9² `.1.032863149578`).
- Type graph: **85 distinct normalized row types, 212 observed directed
  type→type edges**, **22 types with h<0**; global min h=−.588862605762 at
  deterministic nonzero row q=(0,0,1).
- **Negative cycles exist in the abstract type graph:** Karp minimum cycle
  mean **`−.5888626057616761`** (negative self-loop at q=(0,0,1), observed
  edge type→same type); a 2-cycle q=(0,0,1)↔q=(0,.11557,.88443) has mean
  `−.409860690658`; 3-cycles etc. But they do **not** yield Rphi≤0:
  - The self-loop is repeated only finitely in actual tries (depth fixed n;
    self-type edge occurrences finite: n9base98,n9Rphibest139,n12D171468,
    n12D149570,n12Rphiben434,n12tensor276,n15 1096,n18 3920).
  - Negative rows have substantial negative weighted contributions (n9base
    −.884, n12D171 −1.251, n18 −1.768) but positive-h rows dominate; total
    Rphi remains positive for all eight crystals.
  - Type graph cycles ignore depth/prefix-state consistency (a type cycle
    cannot be iterated forever inside a finite-depth trie; many edges come
    from different prefixes/crystals and are not jointly realizable as an
    infinite path). **Closure/realizability gap is the reason negative cycle
    mean does not produce counterexample.**
- No Rphi≤0 / R2≤0 counterexample found from observed types; actual Rphi
  all positive. No finite-only Θ(C7) claim.

## 1. Row cost definition / graph construction

Each trie node with conditional q=(q0,q+,q−) over {0,±1} has collision
C=Σq², nonzero probability P_nz=1−q0 and
`h(R)=φ(C)−P_nz ln(1/u1)` (ln1/u1=.588862605762). Rphi is Σ_node P(prefix)h(R)
(validated exactly against all known crystals). Edge parent_type→child_type
when an actual prefix transition is observed; h attached to destination node
(type) so cycle mean=mean h along cycle. Canonicalization q+↔q− (sign
symmetry) used for type identity. Graph built from all node observations.

## 2. Negative states / cycles

- 22/85 types have h<0. Examples:
  - q=(0,0,1): h=−.5888626 (deterministic nonzero);
  - q=(0,.11557,.88443): h=−.2308588;
  - q=(0,.17273,.82727): h=−.1286670;
  - q=(0,.23546,.76454): h=−.0430709;
  - q=(.125616,0,.874384): h=−.1369250;
  - q=(.030016,.054087,.915896): h=−.2778608.
  All h<0 states have support mostly nonzero symbols (q0 small/high P_nz) and
  high collision; φ(C) is small relative P_nz*ln1/u.
- Self-loop q=(0,0,1)→q=(0,0,1) has mean −.5888626; other self-loop
  q=(1,0,0)→itself has h=0. 2-cycle (0,0,1)↔(0,.11557,.88443) mean
  −.40986069; 3-cycle (0,0,1)→(1,0,0)→(0,.35690,.64310)→ mean
  −.17537132. Negative-involving edges count/mass in JSON.
- Observed graph edge weights/masses and type list in
  `outputs/01_type_cycles.json`; audit `outputs/02_cycle_audit.json`.

## 3. Actual-trie realization / obstruction

| crystal | nodes | self-type edges | neg-node mass | neg-h contribution | Rphi |
|---|---:|---:|---:|---:|---:|
| n9_base | 185 | 98 | 1.9929 | −.884008 | .516432 |
| n9_Rphibest | 243 | 139 | 1.7964 | −1.040577 | .429683 |
| n12_D171 | 1046 | 468 | 2.7010 | −1.251159 | .638259 |
| n12_D149 | 1024 | 570 | 2.6396 | −1.189481 | .661999 |
| n12_Rphibest | 966 | 434 | 2.5001 | −1.472215 | .573899 |
| n12_tensorRphimin2 | 552 | 276 | 2.3528 | −1.385477 | .593695 |
| n15_n6best_n9 | 2077 | 1096 | 3.2602 | −1.552102 | .843854 |
| n18_n9best2 | 7400 | 3920 | 3.9857 | −1.768015 | 1.032863 |

(neg-node mass sums node prefix probabilities over negative rows; a node row
appears at most once per level; values >1 reflect multiple levels.)

Negative cycle mean is an artifact of allowing infinite repetition of the
deterministic-nonzero self-loop/cycles; actual trie depth n caps repetitions
and type cycles span incompatible prefixes/crystals. Every actual crystal
Rphi remains positive; negative cycle not realizable as an n-independent
infinite path under full D/K constraints. No Rphi≤0.

## 4. Files / timings

- Build graph: ~1.8s; audit ~0.4s; total wall<3s.
- [scripts/01_cycles.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/scripts/01_cycles.py>)
- [scripts/02_cycle_audit.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/scripts/02_cycle_audit.py>)
- [outputs/01_type_cycles.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/outputs/01_type_cycles.json>)
- [outputs/02_cycle_audit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/outputs/02_cycle_audit.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_s_spectral/w4_independent_cycles/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
