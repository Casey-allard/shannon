# 2026-12-23 — Convocation 5: All-$n$ Proof Architectures & Missing-Lemma Falsifiers

| Field | Value |
| :--- | :--- |
| Status | **closed** — 4-chair sequential convocation complete (`a1_conv5_probes.py`, `0.186 s`, `-B -W error`); corridor unchanged |
| Date | 2026-12-23 |
| Question | Design genuinely all-$n$ proof architectures (with weakest-lemma falsifiers) after Move 10 and Move 11a/11b. |
| Corridor | `3.258840066218353` (Lean) `<= 3.2588407547461085` (`C23 d=700`) `<= Theta(C_7) <= 3.3176672073940954` (log-gap `0.0178903522`; **both branches open**) |

## Chair Memos & Check Receipts

1. **[`memos/01_T1_conv5_algebraic_proof_arch.md`](memos/01_T1_conv5_algebraic_proof_arch.md)** — Chair T1 (*Algebraic & Structural*): fixes Stage 39's `rho*` erratum (`0.6061939060977815`, `eta_max = 0.0828528628`), confirms `F14-C1` (`T_{d(n)}^{tr}`) is the sole unsealed escape outside Buckets 16 + 38 + 39, and proposes `Arch 1` (`Open Lemma T4-DenseV` `lam`-shift dual) and `Arch 2` (`Q_H` `W_41` `d=1` Schur bicliques).
2. **[`memos/02_T2_conv5_analytic_proof_arch.md`](memos/02_T2_conv5_analytic_proof_arch.md)** — Chair T2 (*Analytic & Entropic*): catches **Stage 41 Move 4 (`th_219`, `Thm M4-3`)** superseding 2-block `T4-DenseV`, proves the exact Move 10 crossing bound (`ln(s_cross/u_1) <= eps_n / lambda_0`), and proposes `T2-C5-1` (`Lemma A33-1` twisted-section `gamma_k` cap) and `T2-C5-2` (`q_stay` / isolated-core `C_n(tau)`).
3. **[`memos/03_A1_conv5_redteam_audit.md`](memos/03_A1_conv5_redteam_audit.md)** — Chair A1 (*Adversarial Red-Team Auditor*) + **[`checks/a1_conv5_probes.py`](checks/a1_conv5_probes.py)** / **[`checks/a1_conv5_probes.json`](checks/a1_conv5_probes.json)** (`0.186 s`, `-B -W error`): verifies `rho*`, `M4-3`, and crossing bound; **kills `T1 Arch 2`** (`25,723` bicliques in T1's basis), **kills `T2-C5-1`** (`mean_gamma > u_1` on all 6 real codes `I_10..I_367`), **kills `T2-C5-2`** (Markov LB vacuous unless `eps_n = O(1/n)`), and **wounds `T1 Arch 1`** (must re-aim to 3-block `[I_r|M|B_3]`).
4. **[`memos/04_A2_conv5_blueprint.md`](memos/04_A2_conv5_blueprint.md)** — Chair A2 (*Synthesis & Blueprint Architect*): updated distance-to-proof scorecard, reconciled verdict ledger, and ranked **Move 12 / Move 13** blueprint with explicit scope boundaries.

## Reconciled Verdict Ledger

| Item / Proposal | Verdict | Key Evidence |
| :--- | :--- | :--- |
| **T1 `rho*` / `eta_max` erratum fix** | **SURVIVES** | `rho* = 0.6061939060977815` (corrects `0.6063103647`), `eta_max = 0.0828528628`. |
| **T2 Stage 41 `M4-3` & crossing bound** | **VERIFIED** | `th_219` already pushed 2-block cut to `0.9978^6` ($\vartheta$) / `0.9787^6` ($\vartheta'$); `Thm M4-3` collapsed it at 3-block; `ln(s_cross/u_1) <= eps_n / lambda_0` matches `I_367, I_1120`. |
| **`T1 Arch 1`** (2-block `T4-DenseV`) | **WOUNDED** | Must re-aim off dead 2-block cut onto **3-block `[I_r\|M\|B_3]` / Edmonds re-pairing**. Scope strictly `Theta_lin` + `NL-1` (`eta < 0.082853`), NOT full `Theta(C_7)`. |
| **`T1 Arch 2`** (`Q_H` `W_41` bicliques) | **KILLED** | Exact **`25,723`** maximal compatible bicliques in T1's basis (`51×` over `500` bar; `move9` basis: `26,878`; `one_term = 331`); `Q_H`-only scope. |
| **`T2-C5-1`** (`gamma_k` phase cap) | **KILLED** | Refuted on all 6 real codes `I_10..I_367` (`mean_gamma = 0.5648..0.5727 > u_1 = 0.5550`); `n3_base` was a linear crystal; normalized deficit tracks `1 - \|I_n\|/vt^n`. |
| **`T2-C5-2`** (Markov `q_stay` core) | **KILLED** | Markov LB `<= 0` whenever `n*eps >= ln(1/tau)`: `-0.319` (`I_367, tau=0.9`), `-0.666` (`n=100, eps=0.01789`), `-0.987` (`eps=1/sqrt(n)`). Needs `eps_n = O(1/n)`. |

## Ranked Next Moves

1. **Move 12 (PRIMARY, `< 60 s` local):** Re-aimed **`T1 Arch 1`** — adversarial 3-block `[I_r|M|B_3]` search at `r=6` testing whether **any** linear code evades all 4 `Thm M4-3` tools (`A2-Blade`, Sinkhorn, `Prop R32-6`, Edmonds re-pairing, `Thm S32-1A.1` `D_min=2`) — strictly targeting **`Theta_lin(C_7) < vartheta(C_7)` + `NL-1`** (plus `S4` check for `m_3=4`, `n/r=2.667 > 2.545` beating `C23`!). Zero duplication of `m4_wp43_3block_fusion.py`.
2. **Move 13 (SECONDARY — distinct scopes):** **13a (`F14-C1`):** design/theory check on growing-degree tracial SOS `T_{d(n)}^{tr}` (only unsealed escape for unrestricted `Theta(C_7)` outside Buckets 16 + 38 + 39). **13b (`wick`):** `Q_H 45v minrk_{F_5} <= 5` (`Q_H`-only, one-way). **13c (`wick`):** `d=7 I_{3686}` crossing check (diagnostic only).
