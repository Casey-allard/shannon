# Phase 50 / W4 — broad all343-shear R_phi search at n12

**Worker:** `c7-pod-s/c7-s-w4` (task-219, tree-6be26c8968d658d3)
**Write scope:** `runs/phase50/pod_s_spectral/w4_independent_Rphi/` only.

## 0. Bottom line

- Exhaustively evaluated **all 343 shear extensions s∈F7³ × all8 hitting L3
  lines × 8 n9 bases = 21,952 n12 evaluations** (~75s). Every extension is
  hitting (K9 hitting in first9; L hitting last3).
- **Best R_phi found `.5821734541027817`** (base n9 Rphibest, line h3=(1,2,3),
  s=[0,0,0]), which **does NOT beat the Phase47 n12 record
  `.5692533082091198`** and is far above n9 `.429682791149`.
  Best R2 found in this shear family `.04967530089528038` (base n9base,
  line h3, s=[1,6,6]); above n12 negative-R2 counterexamples from Phase46.
- **No R_phi below `.569253308209`, no R_phi≤0, no R2≤0 in this search.**
- Per-base best R_phi (all at line h3=(1,2,3), s=000 except noted):
  - n9 Rphibest: **.582173454103**, R2 .287143139921;
  - n9 base R2: .616756646360 (s=[1,6,6]), R2 **.049675300895**;
  - n6bestR2⊕line: .624269454536 (s=[0,0,5]);
  - n6orbit5⊕line: .624269454536 (s=[0,0,5]);
  - n6star⊕line: .625041982814 (s=[0,0,5]);
  - n6lead⊕line: .625667454901 (s=[0,0,2]);
  - n6Rphimin⊕line: .593694808683 (s=[0,0,2]);
  - shear(1,2)⊕line: .629585777993 (s=000).
  None beats `.569253308209`; h3 line dominates all best values.
- Total21,952 evals; wall75.4s. No long runs pending.

## 1. Construction / method

n9 base K9 rows3×9 (hitting) plus last3 hitting line L; n12 rows first3
`[K9_i | φ_i]`, last row `[0_9 | L]`, φ_3×3. For d3∈D3∩L⊥ (three vectors
{0,±v_L}), constraints K9 d9 + t(φ_i·v_L)=0; D12 enumerated by syndrome
groups of D9 over F7³; metrics via exact sequential prefix recursion
(D12 weights u1^wt). All343 s possible per (base,L).

Bases: n9 Rphibest, n9 baseR2, n6bestR2+line, n6orbit5+line, n6star+line,
n6lead+line, n6Rphimin+line, shear(1,2)+line. Lines: 8 projective hitting
lines in F7³: `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`.

## 2. Values / coverage

Best R_phi record `.582173454103` details: K base n9 Rphibest rows
`[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]]`; L=(1,2,3),
s=[0,0,0]; n12 rows first3 K9 with **last3 zero**, row4 `[0_9,1,2,3]`.
D size? per output `outputs/01_shear_Rphi.json`; R2 .287143139921;
R_phi .582173454103; RJ etc in JSON. It is direct-sum K9⊕line, not a shear
improvement; all nonzero shears are worse for Rphi.
Best R2 shear `.049675300895` base n9base,line h3,s=[1,6,6],Rphi in JSON.

No Rphi≤0/R2≤0; no drop below record .569253; no new n12 best. Local edits/
permutations around D141 not repeated here (Phase47 had 104 hitting edits no
improvement; Phase47 permutation record .569253); this worker focused all343
shears×bases×lines as assigned. No finite-only Θ(C7) claim.

## 3. Files

- [scripts/01_shear_Rphi.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase50/pod_s_spectral/w4_independent_Rphi/scripts/01_shear_Rphi.py>)
- [outputs/01_shear_Rphi.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase50/pod_s_spectral/w4_independent_Rphi/outputs/01_shear_Rphi.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase50/pod_s_spectral/w4_independent_Rphi/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase50/pod_s_spectral/w4_independent_Rphi/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
