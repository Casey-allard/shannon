# Phase 40 / W4 — alternative large-pool greedy general hitting cover at n21

**Worker:** `c7-pod-s/c7-s-w4` (task-189, tree-6be26c8968d658d3)
**Write scope:** `runs/phase40/pod_s_spectral/w4_alt_greedy/` only.

## 0. Bottom line

- Found a **new systematic general n21 hitting generator** with a larger
  candidate pool/different seed:
  `G_new=[I7 | 14 extra columns]` (seed20261240, pool16000 =
  10000 random F7^7 +1500 each random support1–4 nonzero columns).
  Greedy residual history over bad set78,124:
  `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`,
  **residual0 at step14**; runtime35.7s.
- Verification new G: rank7; all823,543 coefficient vectors checked,
  nonzero823,542, **hitting_bad=0**; MITM D21 size **8609**,
  `max|G D^t|=0`, Z7.832192218161.
  **R2=1.035291962244, R_phi=1.555506545093, R_J=.794299507409,
  R_full=−.829200746572, E_a=8.181779370661, target=4.817943919975,
  C_full=.018522979670.**
- Compared to Phase39 w1 G (reevaluated here to confirm evaluator):
  D9533, R2=1.082317860029, Rphi=1.594580738673, RJ=.786685063193,
  Rfull=−.927891573025, Ea8.334282935661,target4.907747566648,
  Cfull=.018688330383 (matches w1 exactly). New G improves R2 by
  .0470259 and Rphi by .0390742 over w1 greedy G, but both remain far above
  general n21 direct best R2 `.050201623218` and n9 min `.006290758767`.
  No R2/Rphi≤0; no drop below known minima.
- A second alternative trial (seed20261242, pool14000) also reached
  residual0 in24.8s; saved unevaluated at `outputs/01_alt_greedy_extra.json`
  (stopped per lead no more long runs). No finite-only Θ(C7) claim.

## 1. Method

Systematic K7×21=[I7|C14]; bad set
`A={a∈{0,1,2,5,6}^7\{0}}`, |A|78,124. Candidate pool built with
`build_pool(seed,nrand=10000,nstruct=1500)`: random uniform F7^7 plus random
support1,2,3,4 columns with nonzero entries1..6. At each greedy step compute
coverage counts `a·c∈{3,4}` on currently uncovered bad rows (chunked int16
matmul), choose argmax, update. Different pool/seed from Phase39 w1
(12000-pool seed20261239).

## 2. New generator and values

Full exact G7×21 is in `outputs/02_verify_eval.json`
(`candidates.new_alt_greedy_seed20261240.G`); extra14 columns also in
`outputs/01_alt_greedy.json`. First7 columns I7. Structure is sparse-ish
greedy cover: e.g. first extra cols [0,0,4,0,0,0,0],[0,0,5,0,0,0,0],
then support2,3 etc.

| metric | Phase39 w1 G | **new G (D8609)** | general n21 direct best | n9 baseline |
|---|---:|---:|---:|---:|
| D size | 9533 | **8609** | — | 39 |
| R2 | 1.082317860029 | **1.035291962244** | .050201623218 | .006290758767 |
| R_phi | 1.594580738673 | **1.555506545093** | 1.053952246 | .516431574789 |
| R_J | .786685063193 | .794299507409 | −.015467806 | −.020822570 |
| R_full | −.927891573025 | −.829200746572 | .099518007 | .003175785 |
| E_a | 8.334282935661 | 8.181779370661 | — | 2.801243956 |
| target | 4.907747566648 | 4.817943919975 | — | 1.649547815 |
| C_full | .018688330383 | .018522979670 | — | .191527553 |
| Z | 7.832192218161 | 7.832192218161 | — | — |
| hitting bad | 0 | **0** | 0 | 0 |

All823,542 nonzero words verified hitting; rank7; `max|G D^t|=0`.
New G has lower D size and lower R2/Rphi than w1 greedy G; R2/Rphi still
positive and huge relative to direct minima .0502/1.054 and n9.

## 3. Search stats / coverage

- Trial seed20261240 pool16000: found residual0 (35.7s), evaluated.
- Trial seed20261242 pool14000 (9000 random+1250 each support1–4): also
  residual0 (24.8s), exact G in `01_alt_greedy_extra.json`, not evaluated.
- No local repair needed because both hit residual0.
- Two new general hitting matrices total (one evaluated thoroughly, one saved).
- No counterexample/min drop below known minima; R2/Rphi positive. No
  finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_alt_greedy.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/scripts/01_alt_greedy.py>)
- [scripts/02_verify_eval.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/scripts/02_verify_eval.py>)
- [outputs/01_alt_greedy.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/outputs/01_alt_greedy.json>)
- [outputs/01_alt_greedy_extra.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/outputs/01_alt_greedy_extra.json>)
- [outputs/02_verify_eval.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/outputs/02_verify_eval.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_s_spectral/w4_alt_greedy/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
