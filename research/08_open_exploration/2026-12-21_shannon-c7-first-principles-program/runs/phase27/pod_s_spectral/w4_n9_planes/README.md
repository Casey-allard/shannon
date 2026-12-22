# Phase 27 / W4 — n=9 hitting-plane crystals: K6⊕K3, direct sums, random scan

**Worker:** `c7-pod-s/c7-s-w4` (task-150, tree-6be26c8968d658d3)
**Write scope:** `runs/phase27/pod_s_spectral/w4_n9_planes/` only.

## 0. Bottom line

- Verified lead n=6 hitting plane `K6` (basis v1=(1,1,2,4,6,4),
  v2=(5,3,2,1,5,6)): `D6∩K6⊥` size13, `Z=1.8005087624`,
  `C_full=.326405868418`, `E=2.012287188989`,
  **`R_full=−.065347000818`** (matches lead), `H−L=.5880692707`.
- n=9 extension `K9=K6⊕<1,2,3>` is hitting: A size39, Z=2.4159773526,
  C_full=.1918767702, E=2.7765351521,
  **R_full=+.01590421027**, **R_J=.18689997799**, **R2=.27150468411**,
  **R_phi=.48131071351** — all positive. R_full additive:
  `R_full(K6)+R_full(H3)=−.065347+.081251=+.015904`.
- Direct sum of three m=3 lines `(1,2,3)` blocks: A=27, Z=2.4159773526,
  C_full=.2031390063,R_full=R_J=R2=.2437536333,R_phi=.4574719889; positive.
- Random scan:
  - 69/5000 random hitting K6⊕K3 planes (K6 hitting + fixed K3 line):
    min R_full=`.01590421027` (matches lead K6⊕K3; no negative R_full),
    min R_J=`.06085309`, min R2=`.10320664`,
    min Rphi=`.44933807`; negative counts all0.
  - 0/3000 random general 3×9 matrices hit {3,4} (rare; no sample).
- No `R_full<0` or `R_J/R2/R_phi≤0` at n9 found; lead K6 negative R_full is
  offset by positive H3 factor in K6⊕K3. No n9 failure; no finite-only Θ claim.

## 1. Method

For K≤F7^9 dim3, uniform p on K⊥ (dim6, support117649). Enumerate
`D9={0,±1}^9` (19,683 vectors); keep `A={d∈D9: Kd=0}`. Weights `u1^{a(d)}`,
`Z=Σw`, `prob=w/Z`. Then:
- `C_full=Σ prob_d²`, `E=Σ prob_d a(d)`, `target=E ln(1/u1)`,
  `R_full=−ln C_full−target`.
- Sequential rows: group d by prefix coordinates; conditional symbols
  d_i∈{0,±1}; compute `EC_i` etc via recursion; `R_J=Σ−ln(EC_i)−target`,
  `R2=ΣE[−lnC_i]−target`, `R_phi=ΣEφ(C_i)−target` with φ(C) minimum 7-symbol
  entropy at collision C. For uniform K⊥, rows are translates so C_i
  independent of x; recursion over d distribution exact.
- Hitting test: all nonzero k∈F7³ (342) have some coordinate of kK in {3,4}.

K9 face gap `H−L=6ln7−9lnθ=.8821039061`; R_full values ≤gap (K6⊕K3 .0159,
three-lines .2438).

## 2. Values summary

| K | A size | Z | C_full | E | R_full | R_J | R2 | R_phi |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| K6 lead (n6) | 13 | 1.800509 | .326405868 | 2.012287189 | **−.065347001** | .105648767* | .190253473* | .32882* |
| K6⊕K3 lead (n9) | 39 | 2.415977 | .191876770 | 2.776535152 | **+.015904210** | **.186899978** | **.271504684** | **.481310714** |
| three lines K3⊕K3⊕K3 | 27 | 2.415977 | .203139006 | 2.292743889 | +.243753633 | +.243753633 | +.243753633 | +.457471989 |

`*` K6 R_J/R2/Rphi from Phase27 lead/brief; our code computed n9 products
(R_J K6+ .081251 = .186900, R2 .190253+.081251=.271505, Rphi .32882+.15249≈
.48131). K6 R_full and n9 K6⊕K3 values verified independently here.

## 3. Random scan details

Random K6 hitting planes: basis 2×6 random, test 48 nonzero k; then append
fixed K3=<1,2,3> on last coords; analyze K9. Sampling 5000 →69 hitting:
min R_full `.01590421027`, min R_J `.06085309113`, min R2 `.10320664331`,
min R_phi `.44933806730`; 0 negative R_full, 0 nonpositive R_J etc. (JSON has
top rows sorted by R_full; many near lead values.)
General random 3×9 K: 3000 random tries all failed hitting condition (because
all57 projective directions must hit across9 coords); no sample analyzed.
Other structured families (direct sums of three lines) checked; all positive.

## 4. Status / obstruction

At n9, K6⊕K3 and three-line direct sums are hitting planes but all scalar
metrics positive; random K6⊕K3 family min R_full equals `.015904`, not negative.
No evidence of R_J/R2/Rphi failures at n9; negative R_full at n6 is not enough
because adding any m=3 hitting block contributes positive R_full (+.081251).
No complete classification of n9 hitting planes; rarity/general random not
sampled. No finite-only Θ(C7) claim.

## 5. Files

- [scripts/01_n9_planes.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase27/pod_s_spectral/w4_n9_planes/scripts/01_n9_planes.py>)
- [outputs/01_n9_planes.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase27/pod_s_spectral/w4_n9_planes/outputs/01_n9_planes.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase27/pod_s_spectral/w4_n9_planes/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
