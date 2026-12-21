# c7-e-w5 — Phase 17: valid Jensen bound `R_J=Σ_i−ln(E C_i)−target`; hierarchy and tensor audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-120` (phase 17).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase17_report.json/.txt`).
**Status:** `partial` — per-level `E C_i`, `E[−ln C_i]`, `Eφ(C_i)` and actual
`E_q[Z]` independently computed by exact `x,y` path enumeration. Verified
`R_J=Σ_i−ln(E C_i)−target ≤ R2` (Jensen levelwise), hierarchy
`R_rep≤R2≤R_phi≤H−L` and `R_J≤R2`; `R_J` vs `R_rep` not comparable;
all tested four bounds positive; minimum `R_J=+.08125121` at H u1. No
uniform proof of `R_J≥c n>0` (or R2/R_phi) and no negative candidate found.
No invalid support-`E L(a)` used. No unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase17_harness}.py`,
`outputs/ptc_phase17_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase17_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `K_x(y)=p_yW_xy/m`; `q_i(·|x,y_<i)` 7-symbol sequential
conditional; `C_i=Σq_i²`; `target=μln(1/s)=nΛln(1/s)`;
`R_phi=Σ_i Eφ(C_i)−target`; `R2=Σ_i E[−ln C_i]−target`;
`R_J=Σ_i−ln(E C_i)−target`; `R_rep=−ln E_q[Z]−target`, `Z=∏C_i`.
Valid: `φ(C)≥−ln C`, `H(q_i)≥φ(C_i)`; Jensen per level
`−ln(E C_i)≤E[−ln C_i]`. Hence
`R_J≤R2≤R_phi≤H−L` and `R_rep≤R2` (Jensen over product). `R_J` and `R_rep`
are **not** ordered in general: `R_rep−R_J=ln(∏E C_i/E_q[∏C_i])`, sign varies.

---

## 1. Candidate table (independently computed; all positive)

| candidate | n | E C levels | R_J | R_rep | R2 | R_phi |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| p1 u1 | 1 | [.709737] | **.20499990** | .20499990 | .26396303 | .32795693 |
| p2 u1 | 2 | [.739722,.850667] | **.23469653** | .25355816 | .31146875 | .43168535 |
| p1² u1 | 2 | [.709737,.709737] | .40999981 | .40999981 | .52792605 | .65591386 |
| p1³ u1 | 3 | [.709737×3] | .61499971 | .61499971 | .79188908 | .98387080 |
| p1⊗p2 u1 | 3 | [.709737,.739722,.850667] | .43969643 | .45855807 | .57543177 | .75964228 |
| **H u1** | 3 | [.587847,1,1] | **.08125121** | .08125121 | .08125121 | .15249066 |
| H s=.6 | 3 | [.533161,1,1] | **.16662106** | .16662106 | .16662106 | .19729846 |
| uniform n1 | 1 | [.362994] | .70359941 | .70359941 | .70359941 | .73993289 |
| uniform n2 | 2 | [.362994×2] | 1.40719882 | 1.40719882 | 1.40719882 | 1.47986578 |
| uniform n3 | 3 | [.362994×3] | 2.11079823 | 2.11079823 | 2.11079823 | 2.21979867 |
| S62 s=.6 | 3 | [.770136,.874110,.929762] | **.21074461** | .23303594 | .28790137 | .40748063 |
| S65 s=.6 | 3 | [.759284,.856054,.932274] | **.23244166** | .25151389 | .31564481 | .43965000 |
| p* s=.6 | 3 | [.831871,.859100,.890986] | **.25273391** | .22822529 | .34380106 | .48309750 |
| n2 S20 s=.6 | 2 | [.803039,.880569] | **.19338871** | .20374654 | .26209752 | .35922273 |
| n1 BranchA s=.6 | 1 | [.721824] | .20850467 | .20850467 | .26166951 | .32912720 |
| H×H n6 u1 | 6 | [.587847,1,1]×2 | .16250242 | .16250242 | .16250242 | .30498133 |
| p1⁴ n4 u1 | 4 | [.709737×4] | .81999961 | .81999961 | 1.05585210 | 1.31182773 |
| p2² n4 u1 | 4 | [.739722,.850667]×2 | .46939306 | .50711632 | .62293749 | .86337070 |
| p1²⊗p2 n4 u1 | 4 | [.709737,.709737,.739722,.850667] | .64469634 | .66355797 | .83939480 | 1.08759922 |

- **Pilot R_J verified:** p1 `.205000`; p2 `.234697`; p1² `.410000`; p1³
  `.615000`; p1⊗p2 `.439696`; H u1 `.081251`; H s=.6 `.166621`; uniform
  n1 `.703599`, n2 `1.407199`, n3 `2.110798`; S62 `.210745`; S65 `.232442`;
  p* `.252734`; n2 S20 `.193389` (difference <3e−5; E C levels S62
  `[.770136,.874110,.929762]`, n2 S20 `[.803039,.880569]` match).
- **Minimum R_J:** H u1 `+.08125121` (per-n `.02708374`), also minimum of
  R2 and R_rep; H s=.6 `.16662106`; p1 `.20499990`; p2 `.23469653`.
- **All four bounds R_J,R_rep,R2,R_phi positive** on all 19 rows; no negative
  R_J found.
- **Hierarchy verified:** `R_J≤R2` (differences nonnegative; e.g. p2 R_J−R2
  =−.07677222), `R_rep≤R2`, `R2≤R_phi`. `R_J` vs `R_rep`: p2 R_J
  `.234697 <.253558`; p* R_J `.252734 > .228225`; not comparable. R_rep=R_J
  at p1 powers/H/Hdef/uniform/BranchA where `Z=∏E C_i` or all C_i constant.
  R2=R_rep at H/Hdef/H×H/uniform (Z constant).
- Per-level contributions: H u1 energy share/target per level `.15001235`;
  level1 `−ln(E C_1)=.53128826` gives margin `+.38127591`; levels 2,3
  `−ln(E C_i)≈0` give `−.15001235` each; total `+.08125121>0`. Thus
  **per-coordinate positivity fails** and target must be allocated across
  levels (cross-coordinate/KKT structure needed). S62 levels all positive
  margins; p* etc report per-level in JSON.
- Level values: `C_i∈[1/3,1]`; H/Hdef deterministic levels i=2,3 (`C_i=1`).

---

## 2. Tensor scaling and proof chain

For `q_{p⊗r}=q_p⊗q_r`: sequential `C_i` sequence concatenates; each block's
`E C_i`, `E[−ln C_i]`, `Eφ(C_i)` repeat; target and all R bounds add. Verified:
H×H n6 `R_J=.16250242=2×H`; `R2=R_rep=.16250242`, `R_phi=.30498133=2×H`;
p1⁴ `R_J=.81999961=4×p1`; p2² `.46939306=2×p2`; p1²⊗p2
`R_J=.64469634=R_J(p1²)+R_J(p2)`. `R_J` additive (and ≤R2 additive).

If uniform `R_J≥c n>0` were proved: `R_J≤R2` gives `R2≥c n`; then
`H−L≥H(Y|X)−target≥R2≥c n` (since `H(q_i)≥−ln C_i`) ⇒ `Δ≥c`;
`I_q/n≤lnθ` ⇒ `TRMI(β=c/lnθ)>0` ⇒ conditional Θ<θ via Phase-7. None proved;
all conditional/unproved. Any `c>0` would suffice conditionally.

---

## 3. Phase-17 member claim audit

- **w1 `rj_bound.json`:** no negative R_J; no R_J>R2 violations;
  min R_J H u1 `.081251211`, per-n `.027083737`; p1/p2 rows match ours;
  product checks all pass; H² scaled R_J `.16250242`; per-level margins at
  H deterministic levels negative but sum positive. Consistent.
- **w2 `01_rj_search.json`:** 53 points; `any_R_J_le_0`, `any_R2/Rphi/Rrep_le_0`
  all False; all hierarchy inequalities true; min R_J `.081251211` at H u1.
  Numeric search only.
- **w3 `01_RJ_analysis.json`:** all R_J positive, Jensen inequality all true,
  min H `.081251211`; order comparisons show `R_rep>R_J` at p2/p1⊗p2 etc and
  `R_J>R_rep` at p* etc; theory per-level delta at H = `+.381276,−.150012,
  −.150012`, total positive; support≤3, C_i∈[1/3,1]. Consistent.
- **w4:** `rj_analysis.log` present at run time (no JSON yet); no separate
  claim audited. Our table covers same candidates; no negative.
- No proof of uniform positive R_J/R2/Rphi; no counterexample/negative found;
  no invalid support-`E L(a)` argument used. No unconditional Θ claim;
  corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-17 brief; phase-5 w1 n2_minimizers; phase-0 pstar/W6;
phase-17 w1 `rj_bound`, w2 `01_rj_search`, w3 `01_RJ_analysis`, w4 log.
Writes only in this member dir.
