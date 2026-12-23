# 2026-12-23 — Convocation 4: Post-Move-9 First-Principles Synthesis

| Field | Value |
| :--- | :--- |
| Status | **closed** — 4-chair sequential convocation complete (`pre_conv4_cohom.json` + `a1_conv4_probes.json`, `0.73 s`, `-B -W error`); corridor unchanged |
| Date | 2026-12-23 |
| Question | Reconcile Move 8a, Move 9 (`Q_H^2`), the fixed `Step-19 Thm D2` erratum, and `H_8 <= C_7 <= Q_H` to identify the sharpest surviving next experiment. |
| Corridor | `3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954` (Lean floor `3.258840066218353`; log-gap `0.0178903522`; **both branches open**) |

## Chair Memos & Check Receipts

1. **[`memos/01_T1_conv4_structural_invention.md`](memos/01_T1_conv4_structural_invention.md)** — Chair T1 (*Algebraic & Structural*): proves the `R_lin_avg` zero-gap kill table (`0.0419..0.0608/c`), proves the Host-Graph Ceiling Lemma (`ln 3.5 / ln 7 = 0.6438 > 0.6163`), and proposes `T1-C4-1` (`TC(q_X)`) and `T1-C4-2` (fixed `Thm D2` `p*` + `Q_H` `minrk`).
2. **[`memos/02_T2_conv4_analytic_invention.md`](memos/02_T2_conv4_analytic_invention.md)** — Chair T2 (*Analytic & Entropic*): catches T1's marginal-Jensen overstatement on `R_phi`, catches **Move 8a's submultiplicativity local-basin artifacts** (`I_367` genuinely crosses below `0.4 L_2 + 0.6 L_3` inside `(0.5772, 0.6000)`), and proposes `T2-C4-1` (`A_phi` arch-gap) and `T2-C4-2` (multi-seed `L_n^*(s)` crossing).
3. **[`memos/03_A1_conv4_redteam_audit.md`](memos/03_A1_conv4_redteam_audit.md)** — Chair A1 (*Adversarial Red-Team Auditor*) + **[`checks/a1_conv4_probes.py`](checks/a1_conv4_probes.py)** / **[`checks/a1_conv4_probes.json`](checks/a1_conv4_probes.json)** (`0.73 s`, `-B -W error`): verifies `R_lin_avg` kill, Host-Graph Lemma, and Move 8a catch; triggers **huge `A_phi` alarm on `R_phi`** (`0.0304..0.0594/c` vs corridor `0.017890`); catches `q/|q|` vs `p*_Lov`, `Step-19 Thm D1` (`371 > 367.5886`), and `PHASE4` `H_f(Q_H)` bracket `[4.5826, 6.125]`.
4. **[`memos/04_A2_conv4_blueprint.md`](memos/04_A2_conv4_blueprint.md)** — Chair A2 (*Synthesis & Blueprint Architect*): delivers the post-Move-9 distance-to-proof scorecard, reconciled verdict ledger, and ranked **Move 10 / Move 11** blueprint (noting both Move 8a and A1's quick `d=2` FW showed local-basin trapping).
5. **Co-homomorphism check:** **[`checks/pre_conv4_cohom.json`](checks/pre_conv4_cohom.json)** — verifies exact **`H_8 <= C_7 <= Q_H`** (HiGHS MILP, `0` violations; `C_7 <= C_5` infeasible).

## Reconciled Verdict Ledger

| Item / Proposal | Verdict | Key Evidence |
| :--- | :--- | :--- |
| **T1 `R_lin_avg` kill table** | **SURVIVES** | Demands gap `0.0419..0.0608/c` (`2.3×–3.4×` full corridor `0.017890`). |
| **T1 `R_phi` low-$\bar\alpha$ claim** | **KILLED** | Jensen mistake (`{0}+a*` mix loses `0.64%`, not `16.9%`); **superseded by A1's `A_phi` alarm below**. |
| **T1 Host-Graph Lemma** | **SURVIVES** | `ln(3.5)/ln(7) = 0.643793 > 0.616299` — no $\mathcal{H}_f$-certified host (incl. `G_27`) beats `3.5`. |
| **T2 Move 8a submult. catch** | **SURVIVES** | `L_4, L_5, L_6` (`r=1.04`) & `L_4, L_6` (`r=1.0812`) are local-basin artifacts; `I_367` beats `p_2 ⊗ p_3` at `0.60` (`-0.00178`). |
| **`T1-C4-1`** (`TC(q_X)` identity) | **WOUNDED** | Exact identity, zero non-polymatroidal bound (`TC` hits Bucket 07 `3.5`); diagnostic only. |
| **`T1-C4-2`** (`p*` `C_5[q]` + `Q_H` `minrk`) | **WOUNDED** | `q/|q|` bug (`366.86` vs `367.59`), `H_f(C_5[q])=371` proved, `H_f(Q_H) in [4.5826, 6.125]`; only non-linear `minrk(Q_H)` & `p*_Lov` gap survive. |
| **`T2-C4-1`** (`A_phi` arch-gap) | **WOUNDED** | **Alarm triggered:** `A_phi/c = 0.0304..0.0594 >= 0.017890` on `P_2, n3_base, P_3`, and `I_33 s=0.560` (`93%–100%` asym3 rows). |
| **`T2-C4-2`** (Multi-seed `L_n^*(s)` crossing) | **SURVIVES** | **#1 proposal:** fixes local-basin trapping in Move 8a & A1 FW; maps true `s_cross(n)` and `Lam_n^*(r)` across `r = 1.005..1.12`. |

## Ranked Next Moves

1. **Move 10 (primary, `< 60 s` local, matrix-free Kronecker):** **`T2-C4-2`** — global multi-seed `L_n^*(s)` envelope for `d = 2..6` (`p_2^k, p_2 ⊗ p_3`, `I_n` defect gas, and random/bulk starts) across `r in {1.005, 1.01, 1.02, 1.04, 1.06, 1.0812, 1.12}` with exact `C_5^{2,4}` control (`0.000000`), Fekete subadditivity gate, and zero-shared-code verifier.
2. **Move 11 (secondary, `< 60 s` local):** **11a:** non-linear `minrk(Q_H)` over `F_2, F_3, F_7` (`N=49`; `<= 5` kills `Theta(Q_H)=vartheta(Q_H)` one-way, control `minrk(G_27) <= 7`). **11b:** exact `S_n`-symmetrized `C_5[q]` fixed-type gap at true `p*_Lov = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)` (`367.5886^{1/5} = 3.2589102`).
3. **Analytic implication for `S1`:** Drop `R_lin_avg` and `R_phi` collision relaxations — any all-`n` `S1` proof must target a **zero-loss** mechanism on `H - n ln vt` (the `L_n^*(s)` envelope or non-polymatroidal `TC(q_X)`).
