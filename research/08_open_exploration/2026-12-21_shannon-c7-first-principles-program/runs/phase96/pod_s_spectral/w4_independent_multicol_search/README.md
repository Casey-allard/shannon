# Phase 96 / W4 — independent multi-column U F2 coset-mixing search (n33 completed; other targets pending/not reached)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase96, tree-6be26c8968d658d3)
**Write scope:** `runs/phase96/pod_s_spectral/w4_independent_multicol_search/` only.
No Phase92 invalid exact_dp; full coset spectrum/MITM; no D-slicing.

## 0. Bottom line — n33 multi-column search completed, NO lower

- n33 A=K12(rank4,length12), B=K21(rank7,length21) F2 B-first
  K33=[[U,K12],[K21,0]], U4×21.
- Independently recomputed all **2,401 K12 coset Rphi** (min
  `.5555363850341815`, R0 `.55908828028962`) and D21 kernel rows7721,
  p21, R21base `.9468978101684291`; formula
  `Rphi(U)=R21base+Σ_{y∈D21} p21(y)R12coset(-Uy)` verified baseline.
- Initial Phase95 single-column optimum U col10=`[0,0,0,2]` formula
  `1.504221318887967` (Phase95 target `1.5042213188829896`, diff5e−12
  evaluator rounding).
- **Multi-column search:** **3,000 random sparse/dense multi-column U**
  + **6,000 SA/hillclimb steps** (single/two-entry, column replacement,
  row swaps, restarts): **no improvement** over single-column init;
  best formula remains1.504221318887967.
- **Full validation of best:** full D=**1,158,705 rows**, rank11, full
  stats Rphi **`1.5042213188829896`**, R2 `.9495632645230101`, RJ
  `.6797316305371224`, Rfull `−.7444920496566771`, EC/K in JSON.
  Hitting via triangular factor theorem (K12 hitting + K21 hitting;
  nonzero7^11−1=1,977,326,742, rank11); no direct2B enumeration.
- **Current n33 record1.5042213188829896 remains; no genuine improvement.**
  Lower bound n21base+R12coset_min=1.502434195 is not reached; gap ~.001787.

## 1. Other targets — NOT searched in this run (honest coverage)

- n36,n39,n42: Phase96 w2 reports single-column lower candidates
  n36≈1.63409586664, n39≈1.76675071893, n42≈1.893499825435 pending full
  validation; **our independent multi-column search for these not run**.
- n45,n48,n51: **not searched here**. Updated candidate baselines from
  Phase94/95: n51≈2.312531029735569 (n30new+n21 candidate), n48≈
  2.185781923227478 (n30new+n18 candidate); old baselines
  n51=2.312760907553,n48=2.186011801045. No claim from this worker.
- No lower found in completed n33 search; no Rphi≤0/counterexample; no
  finite-only Θ(C7) claim.

## 2. Files / timings

- Wall26.0s (coset table13s, D21 MITM .2s, search4.2s, full D stats6.3s).
- [scripts/01_n33_multicol_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96/pod_s_spectral/w4_independent_multicol_search/scripts/01_n33_multicol_search.py>)
- [outputs/01_n33_multicol_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96/pod_s_spectral/w4_independent_multicol_search/outputs/01_n33_multicol_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96/pod_s_spectral/w4_independent_multicol_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96/pod_s_spectral/w4_independent_multicol_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
