# Phase 69 / W4 — deep n15/n18 search from final D563 / D1689

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase69, tree-6be26c8968d658d3)
**Write scope:** `runs/phase69/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- Final n15 K15 D563 validated independently via own MITM evaluator:
  D563,rank5,hitting all16,806 bad0, Rphi `.6874849560509926` (lead
  `.6874849560509868`, diff5.8e−15), R2 `.4250354480634222`.
  Deep evolution from D563 + seeds D539,D451,D153old,D149,D171,K6r²,
  Kstar², and3 random-order permutations: **1,040 evaluations**,1,040
  valid hitting,1,014 distinct states, wall61.0s. **No genuine improvement
  over D563 `.6874849560509868`** (best same record roundoff); no Rphi≤0.
- Final n18 K18=n15D563⊕L3 independently constructed/verified:
  D=563×3=**1689**, **rank6**, **hitting all117,648 nonzero bad0**,
  Z=5.83694656835274.
  - **Rphi `.8399756190046603`** (lead `.8399756190046381`, diff2.2e−14),
    R2 `.5062866591521034`, RJ `.38921505266344747`,
    Rfull `−.19372376396909718`, Ea=5.992889329447282,
    target=3.528988426579691,Cfull=.035605161609234846.
  - Order search 500 random permutations +1,200 swap-hillclimb steps on
    D1689: **no improvement**; identity order remains best
    `.8399756190046603`, full K18 ordered identity in
    `outputs/02_n18_final_verify_order.json` (rank6,bad0).
- No Rphi below final n15 `.6874849560509868` or final n18
  `.8399756190046381`; no Rphi≤0/counterexample; both final records hold
  under independent deep search. No finite-only Θ(C7) claim.

## 1. Search / coverage

### n15 deep evolution
- MITM split7+8 n15 evaluator; hitting kco5×K all16,806; RREF row
  canonicalization; only rank5+hitting valid; annealing T0=.0025→1e−5.
- Seeds (10): n15_NEW_D563, D539 (`.711579`), D451 (`.721744` old),
  D153old (`.717507`), D149 (`.814490`), D171 (`.790749`), K6r² (`.746185`),
  Kstar² (`.808880`), and 3 random column permutations of D563
  (`.906356`, `1.018946`, `.856487`).
- 2 restarts/seed×90 mutation steps; total1040 evals; valid1040; unique1014.
- Mutations single55%,two15%,column swaps16%,sign flips5%,row replacement5%,
  crossover4%.
- Best Rphi remains D563 seed/roundoff `.6874849560509926`; best R2 in run
  D171 `.094534275373954` (not improved).

### n18 verification/order
- D15 MITM D563 × D3=3 product D1689; sequential18 stats; full K18 hitting
  all117,648 via row-vector checks; rank6.
- Order search:500 random permutations+1,200 swap steps for Rphi; all
  identity/equal; no lower order found.

## 2. Files / timings

- n15 evolution wall61.0s; n18 verify/order wall49.1s; total~110s.
- [scripts/01_n15_evolution_d563.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/scripts/01_n15_evolution_d563.py>)
- [scripts/02_n18_final_verify_order.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/scripts/02_n18_final_verify_order.py>)
- [outputs/01_n15_evolution_d563.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/outputs/01_n15_evolution_d563.json>)
- [outputs/02_n18_final_verify_order.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/outputs/02_n18_final_verify_order.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
