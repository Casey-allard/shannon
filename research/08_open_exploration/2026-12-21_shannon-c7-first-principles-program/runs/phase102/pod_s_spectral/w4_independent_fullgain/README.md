# Phase 102 / W4 — independent full-cost rank1 functional search on n24new/n30new

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase102, tree-6be26c8968d658d3)
**Write scope:** `runs/phase102/pod_s_spectral/w4_independent_fullgain/` only.
Exact D/weights/RREF; no D slicing; recurrence-only; no Θ overclaim.

## 0. Bottom line — no rank1 v below target; no P1>p* counterexample

- Built exact D/weights:
  - n24new D=22755, span rank14, Z=`10.509473441956604`
  - n30new D=355543, span rank19, Z=`18.92239902041133`
- Used the n21 scalar table along t* multiples from Phase97 w1 asymptotics:
  `Rtab = [R0=.9468978101681138, Rmin=.946302473908208,
  1.0258501554244877,1.0709741718441768,1.0709741718441768,
  1.0258501554244877,.946302473908208]`
  corresponding to c=0,±1,±2,±3, with `target21γ=.946584634992052`.
- **Independent full-cost evaluation** `cost(v)=Σ_c π_c Rtab[c]` over all
  functionals v on span W* (RREF pivot coordinates), seeds all original
  coordinate functionals + Phase101 known best v + multi-restart SA/ILS +
  random dense:
  - **n24new:**
    - Phase101 known best P1 v: P1 `.498456634824088`, **full cost
      `.951597682026217`** (bad-coset mass ±2 leads huge penalty; above
      target by `.005013047034165`).
    - Best full-cost found remains coordinate j13: **cost `.9466020152669323`**,
      P1 `.4968534945908391`, π=[.503147,.248427,0,0,0,0,.248427];
      cost above target by **`1.7380e−05`**; no below-target candidate.
  - **n30new:**
    - Phase101 known P1 `.510190441133538` has full cost **`.9465940752991431`**,
      π=[.489810,.255095,0,0,0,0,.255095]; the Phase101 P1 optimum equals
      coordinate j22 and has cost above target by **`9.4403e−06`**;
      no conflict with earlier cost quote.
    - Best full-cost remains this coordinate; no below-target candidate.
- **No P1>p* and no full-cost<target:** best effective rates above gamma:
  n24 cost/21=.045076286441282 >gamma; n30 cost/21=.045075908347574 >gamma.
  No new map; factor structure n24=A21/B=n3, n30=A21/B=n9 is contained in
  the all-v search over full D; no supported candidate lower.
- **Coverage / proof status:** SA/ILS optimization plus known seeds is not an
  exhaustive/rational BnB proof over all v∈W* (7^14/7^19 classes). No
  rigorous full-gain upper bound/certificate closed here; no arbitrary
  correctness claim from finite search. No counterexample found; no
  explicit K/rank/hitting/D/Decimal new candidate; recurrence-only; no
  Rphi≤0; no finite-only Θ(C7) claim.

## 1. Files / timings

- Wall15.4s (n24 ~1s; n30 ~14.5s including RREF/evals).
- [scripts/01_fullgain_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase102/pod_s_spectral/w4_independent_fullgain/scripts/01_fullgain_search.py>)
- [outputs/01_fullgain_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase102/pod_s_spectral/w4_independent_fullgain/outputs/01_fullgain_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase102/pod_s_spectral/w4_independent_fullgain/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase102/pod_s_spectral/w4_independent_fullgain/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths; no binary.
