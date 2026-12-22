# Phase 45 / W4 — local search around n12 witness: order permutations, edits, shears

**Worker:** `c7-pod-s/c7-s-w4` (task-204, tree-6be26c8968d658d3)
**Write scope:** `runs/phase45/pod_s_spectral/w4_local_search/` only.

## 0. Bottom line

- Own n12 D-trie evaluator built (D12=3^12=531,441 scanned; witness D=149) and
  **baseline validated exactly**:
  K witness rows
  `[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]`
  D=149, R2 `.04042893361482491`, Rphi `.6619989804046233`,
  RJ `−.003234735523713894`, Rfull `−.06503595227842762`,
  E=3.84309280552469,target=2.263053643645233,Cfull=.11102302226680162;
  hits all2400 nonzero k in F7^4, rank4.
- **Order permutation gives a major R2 drop below the Phase44 witness:**
  best permutation `[0,1,2,4,3,5,6,7,8,9,10,11]` (swap coords3,4):
  **R2=`.0193907911701241`** (target was `<.040428933615`), Rphi
  `.6470151951342253`, RJ `−.02093093216670061`, Rfull `−.06503595227842762`,
  D149,E/target/Cfull unchanged; **hits all2400 nonzero k true, rank4**.
  R2 dropped ~52% from witness (and below n6 min .021955432225!).
- Rphi order-search best `[0,1,2,5,6,4,7,9,10,11,3,8]`:
  **Rphi `.5970109562787651`**, R2=.16449530878734953,
  hitfull true. Still above target `.573899143626` and n9 `.429682791149` by
  `.0231118`; **no Rphi drop below target**.
- Local edits/shears did not improve baseline:
  - 54 single-entry edits of free last3 block rows0–2: best R2 .162232814684,
    best Rphi .624619401466 (all worse; hitting preserved by construction);
  - 8 hitting-line replacements for row3 last3: no improvement over baseline;
  - K9 single-entry edits: 41 of162 preserve K9 hitting342; all evaluated;
    best R2 baseline .040428933615, best Rphi .661998980405 (no improvement);
  - 120-step mixed hillclimb from baseline: R2 unchanged; Rphi best
    .629585777993 (R2 .276062385098), worse than permutation Rphi .597010956.
- **No R2≤0/Rphi≤0; no counterexample.** R2 drop is real and validated;
  Rphi target not reached. No finite-only Θ(C7) claim.

## 1. Permutation results (cheap D149 evaluations)

Witness D fixed; permuting K columns permutes D coordinates, so sequential
R2/Rphi can be recomputed without re-enumerating D.

| candidate | perm | R2 | R_phi | R_J | R_full | hitting |
|---|---|---|---:|---:|---:|---:|
| witness identity | [0..11] | .040428933615 | .661998980405 | −.003234735524 | −.065035952278 | true |
| **best R2 perm** | [0,1,2,4,3,5,6,7,8,9,10,11] | **.019390791170** | .647015195134 | −.020930932167 | −.065035952278 | true |
| **best Rphi perm** | [0,1,2,5,6,4,7,9,10,11,3,8] | .164495308787 | **.597010956279** | — | — | true |

4000 random permutations +3000 swap-hillclimb steps for R2 and3000 for Rphi
(timings in log) found these. Best R2 perm is simply transposition of
coordinates3,4; R2/R_J/Rphi are order-dependent (R_J here −.0032347→−.0209309),
while Rfull/E/target/Cfull are order-invariant. R2 .01939 is below n6 R2 min .021955 and
far below witness; still above n9 .006290759.

## 2. Local edit / shear results

- Last3 3×3 block rows0–2: free edits preserve hitting; all54 single-entry
  worse; best R2 .162232814684, best Rphi .624619401466.
- Row3 last3: 8 projective hitting lines in F7^3; replacing line yields no
  improvement (baseline best).
- K9 (first9 cols rows0–2) single-entry edits: 162 tried,41 preserve K9
  hitting342; all41 full-n12 evals; no improvement (best R2=.040428933615,
  best Rphi=.661998980405).
- Mixed 120-step hillclimb with free last3 edits + K9-preserving edits:
  R2 baseline unchanged; Rphi reached .629585777993 (R2 .276062385098),
  still worse than perm Rphi.

Baseline checks: witness D149 all values match Phase44; hit9 true; hitfull
true.

## 3. Coverage / obstruction

- R2 improved via coordinate ordering, not via new subspace; D and row values
  unchanged except order-dependent sequential EC/R2. No Rphi low enough.
- Search not exhaustive over 12! orders or arbitrary K12 perturbations;
  swaps around best R2 and best Rphi settled at local minima; random/local
  edits/shears all worse. Need stronger order optimization or non-witness
  subspace to approach n9/negative.
- No R2/Rphi≤0; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_n12_local.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase45/pod_s_spectral/w4_local_search/scripts/01_n12_local.py>)
- [outputs/01_n12_local.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase45/pod_s_spectral/w4_local_search/outputs/01_n12_local.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase45/pod_s_spectral/w4_local_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase45/pod_s_spectral/w4_local_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.

## Addendum (lead cross-coordinate, after this run)

- Worker w2 improved beyond this worker's R2 best: swap coords3↔4 then edit row3 col6=5 gives **R2=.0132830642853, D171, Rphi=.6382588224** (lead-verified). Our best local R2 `.01939079117` and best local Rphi `.5970109563` remain recorded above; w2's combined permutation+edit is the new Phase45 R2 best, still above n9 `.006290758767`, and Rphi .63826 above target .573899143626/n9 `.429682791149`. No long runs added.
