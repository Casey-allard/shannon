# 2026-12-23 — Convocation 3: Post-Moves 6a/6b/6c Radical First-Principles Synthesis

| Field | Value |
| :--- | :--- |
| Status | **closed** — 4-chair sequential convocation complete (`a1_conv3_probes.py`, `0.71 s`, `-B -W error`); corridor unchanged |
| Date | 2026-12-23 |
| Question | Move past incremental tweaks and invent genuinely $C_7$-specific (non-$C_5$-blind) or growing-alphabet first-principles mechanisms. |
| Corridor | `3.2588407547461085 < Theta(C_7) <= 3.3176672073940954` (Lean floor `3.258840066218353`; **both branches open**) |

## Chair Memos (Sequential Order)

1. **[`memos/01_T1_radical_structural_invention.md`](memos/01_T1_radical_structural_invention.md)** — Chair T1 (*Algebraic & Structural*): proposes `T1-C3-L` (continuous-torus bidirectional twisted-shear doubling) and `T1-C3-U` ($\mathbb{Z}_{\ge 0}[u_1]$ non-saturation $h_I(x) \neq 1$).
2. **[`memos/02_T2_radical_analytic_invention.md`](memos/02_T2_radical_analytic_invention.md)** — Chair T2 (*Analytic & Entropic*): diagnoses Move 6a's `[u_1, 0.65]` bulk liquid (`supp_3=69`), catches exact geometric-series Liouville collapse of `T1-C3-U`, proposes `T2-C3-1` (Voronoi `I_V`/`E_p`) and `T2-C3-2` (`deg1=0` jammed phase + `W_n(w)`).
3. **[`memos/03_A1_adversarial_redteam_conv3.md`](memos/03_A1_adversarial_redteam_conv3.md)** — Chair A1 (*Adversarial Red-Team Auditor*) + [`checks/a1_conv3_probes.py`](checks/a1_conv3_probes.py) (`0.71 s`, `N <= 343`): **kills `T1-C3-U`** (`Stage25Records.lean` `alpha1PowCoeff` + `13.1x` crash in `min|h-1|`), **kills `T2-C3-1`** (variance vs range mismatch + `E_32` drops `3–4.3x`), **wounds `T1-C3-L`** (`0/200` random `±1/6` twists feasible), **wounds `T2-C3-2`** (finds both `deg1=0` `I_33` orbits `467, 928`, shows `C_5^2/C_5^4` also have `deg1=0`).
4. **[`memos/04_A2_conv3_blueprint.md`](memos/04_A2_conv3_blueprint.md)** — Chair A2 (*Synthesis & Blueprint Architect*): reconciles all 4 verdicts, runs matched `s/u_1 = 1.08116` `C_5` vs `C_7` check, and locks the ranked **Move 7a / 7b / 7c** local blueprint.

## Reconciled Verdict Ledger

| Proposal | Seam | Verdict | Key Evidence |
| :--- | :--- | :--- | :--- |
| **`T1-C3-U`** ($\mathbb{Z}_{\ge 0}[u_1]$, $h_I(x) \neq 1$) | `S3` | **KILLED** | Recurrence already in Lean (`Stage25Records.lean#L862-L886`, `alpha1PowCoeff`); `\|S_{<=2}\|/\|I^c\|` crashes `1.0 -> 0.290..0.474` (`d=2->3`), `min\|h-1\|` drops `13.1x` (`0.1099 -> 0.00836`), geometric-series Liouville kill (`M=12: 3.241e-7`) & Bucket 50. |
| **`T1-C3-L`** (continuous-torus twisted doubling) | `S4` | **WOUNDED** | `22/45` (`48.9%`) tight gap-`1.0` pairs in `I_10`; `0/200` random `{0,±1/6}` twists feasible; single-fiber half-grid opens `0` cavities. Only coordinated recursive half-grid twists remain untested. |
| **`T2-C3-1`** (Voronoi `I_V`/`E_p`, `Repair C3.2`) | `S3/S1` | **KILLED** | Variance vs range mismatch (`0.0031` vs `0.2041`), `C_5^4` keyed-flat matches `I_5×I_5` MC noise, `E_32` drops `3.0–4.3x` (`I_10 -> I_33`), zero soundness theorem linking `I_V`/`E_p` to `\|C\|`. |
| **`T2-C3-2`** (`deg1=0` `orb 467/928` + `W_n(w)`) | `S4/S1` | **WOUNDED** | Real extreme (`2/1016` orbits; `deg2=114/128`), and `C_5^2(I_5)` / `C_5^4` keyed-flat also have `deg1=0` (most `C_5`-like `I_33` codes). Diagnostic/LB seeding only; `s_c=0.5939` linear fit is circular. |

## Honest Synthesis After 6 Moves + 3 Convocations

Zero cheap upper bounds survived 6 Moves + 3 Convocations: every finite-level, conic, submodular, rank, local-shadow, Track-W, Voronoi, and $\mathbb{Z}[u_1]$-norm shortcut is closed. Three narrow empirical pockets remain (none yet a proof route):

1. **Move 7a (`S1`, diagnostic → primal UB seed, `< 60 s`):** Exact KKT at matched `s/u_1 in {1.00, 1.04, 1.08116, 1.12, 1.17}` on `C_7^{2,3}` + `C_5^{2,4}`; decompose `supp_3(0.60) = 69` overlap against `orb 467/928/0/503` (testing for an extensive multi-defect gas vs. `C_5` zero gain at `s_5 = 0.66820`).
2. **Move 7b (`S4`, diagnostic / LB only, `< 60 s`):** `deg1/deg2/min_h(0.6)` on `I_108, I_367`, 1-swap isolation of `orb 467/928`, and `d=6` (`3+3`) cavity packings (`orb 467/928` vs `orb 0/503`, record `1,120`).
3. **Move 7c (`S4`, LB only, `< 60 s`):** Exact coordinated half-grid twists `{0, 0.5}^2` on `I_10 × I_10` (`C_5` control `<= 25`).
