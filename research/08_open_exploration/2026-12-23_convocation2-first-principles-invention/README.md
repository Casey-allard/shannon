# 2026-12-23 — Convocation 2: Post-Moves 1–5 Theoretical & Adversarial Synthesis

| Field | Value |
| :--- | :--- |
| Status | **closed** — 4-chair sequential convocation complete (`a1_conv2_probes.py` executed in `0.24 s`); corridor unchanged |
| Date | 2026-12-23 |
| Question | How close are we to solving $\Theta(C_7)$ after Moves 1–5, what blind spots remain, and what brand-new first-principles mechanism should we synthesize next? |
| Corridor | `3.2588407547461085 < Theta(C_7) <= 3.3176672073940954` (Lean floor `3.258840066218353`; **both branches open**) |

## Chair Memos (Sequential Order)

1. **[`memos/01_T1_post_move5_algebraic_invention.md`](memos/01_T1_post_move5_algebraic_invention.md)** — Chair T1 (*Algebraic & Structural*): acknowledges Convocation 1 `Z_b, Y_2, Y_3, Y_4` error; catches 3 false-fresh leads (`F13-C1`, `F13-C2`, JL); proposes `T1-C2-U` (`S3`, Class #1 `2+2` partition-rank border invariant) and `T1-C2-L` (`S4`, twisted-transpose catalytic switching + `C_5 ⊠ C_5bar ⊠ Q_H` & `H_8 ⊠ Hbar_8 ⊠ C_7`).
2. **[`memos/02_T2_post_move5_analytic_invention.md`](memos/02_T2_post_move5_analytic_invention.md)** — Chair T2 (*Analytic & Entropic*): explains why `w_eff = 0.333..0.352` stays high on linear crystals (`r <= floor(n/3) => H - L >= 0.0980 n`), why `k_3(xi) = 1` alone is `C_5`-blind, catches bugs in `T1-C2-U` and `T1-C2-L`'s `2×2`-clique LP, and proposes `T2-C2-1` (off-face $s = 1 - \varepsilon$ `R_lin_avg`) and `T2-C2-2` (`S6 × S1` weighted `C_5` Marton–Lovász face).
3. **[`memos/03_A1_adversarial_redteam_conv2.md`](memos/03_A1_adversarial_redteam_conv2.md)** — Chair A1 (*Adversarial Red-Team Auditor*) + [`checks/a1_conv2_probes.py`](checks/a1_conv2_probes.py) (`0.24 s`, `-B -W error`, `N <= 49`): **kills `T1-C2-U`** via missed `Stage 41 Thm CS41-Class1-2x`, **wounds `T1-C2-L`** (`M_1=2e_{0,0}+2e_{0,1}, M_2=M_1^T -> sqrt(8)=2.8284 > sqrt(5)` even with `sum(M)<=11`!), **wounds `T2-C2-2`** (repairs `W^*_{ii}=x_i^{-1}` to exact dual `W^*_{ii}=x_i/P_i`, flags `P_6` finite-size excess `0.1459/coord`), confirms **`T2-C2-1` survives** on exact $W_s^{\otimes 2}$ KKT minimizers (`supp=14`), identifies the deepest blind spot (**scale-invariance / `C_5`-blindness** vs **fixed finite boundary alphabets**), and proposes `eta_n^{KKT}(s)`.
4. **[`memos/04_A2_synthesis_and_new_mechanism_blueprint.md`](memos/04_A2_synthesis_and_new_mechanism_blueprint.md)** — Chair A2 (*Synthesis & Blueprint Architect*): catches that constant `eta_n^{KKT}(s) >= c` alone does NOT block $g_n(s) = e^{-\beta n} \to 0$, fixes the `c_7 + c_7^2 = 0.862937 < 1` notation ($u_1 = 0.554958$, not $\vartheta/7$), and delivers the ranked **Move 6a / 6b / 6c** blueprint.

## Honest "How Close Are We?" Verdict

Not close to a finished proof on either branch (`3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`, gap `0.058826`, `1.773%`). Moves 1–5 closed `S2` (`r_{2->3} = 0.4142 < 3/7`, `Z_b,Y_2,Y_3,Y_4 <= 4e-9`) and capped `(\Sigma_7, \sep)` at `3.25884409`. The single deepest blind spot across Buckets 1–50 and Moves 1–5 is **scale-invariance / `C_5`-blindness** on the upper side (missing `u_1 + u_1^2 = 0.862937 < 1` and `(7) = (1 + 2u_1)^3`) and **fixed finite boundary alphabets** on the lower side.

## Reconciled Verdict Ledger

| Proposal | Seam | Verdict | Key Finding |
| :--- | :--- | :--- | :--- |
| **`T1-C2-U`** (`2+2` `pr`, $\Lambda^2$) | `S3` | **KILLED** | Superseded by `Stage 41 Thm CS41-Class1-2x` (`minrk <= 2 pr`; `CS41-All-s-PR` closes all $s \ge 2$). Border $\underline{\mathrm{pr}}_{\mathbb{C}}$ blocked until Naslund soundness is proved. |
| **`T1-C2-L`** (`G_{C5}` / `C_5; Q_H`) | `S4` | **WOUNDED** | Clique + `sum(M)<=11` LP fails `B=C_5` control (`sqrt(8) > sqrt(5)`). Valid-matrix `lyap_ub` + `G_{C5}` `L=3,4` and `C_5 ⊠ C_5bar ⊠ Q_H` survive. |
| **`T2-C2-1`** (off-face $s=1-\varepsilon$ `R_lin_avg`) | `S1` | **SURVIVES** | Exact $W_s^{\otimes 2}$ global min (`14 = I_10 + 4` deg-1 shadow verts) gives `rho/crit = 4.122 -> 13.444`. Pure `a=n` twin kills `R_lin` only when exponentially non-KKT. |
| **`T2-C2-2`** (weighted `C_5` Marton–Lovász) | `S6×S1` | **WOUNDED** | Repaired from false `W^*_{ii}=x_i^{-1}` to exact PSD dual `W^*_{ii}=x_i/P_i`; must subtract finite-size Lovász excess (`P_6`: `0.1459/coord`). |
| **A1 `eta_n^{KKT}(s)`** | `S1` | **SURVIVES AS DIAGNOSTIC** | Constant `eta_n^{KKT}(s) >= c` alone does NOT block $g_n(s) = e^{-\beta n}$; anchor directly on `g_n(s) = (1/n)ln(1/(alpha_n m_n(s))) = int_s^1 Lambda_n(t) dt/t`. |

## Ranked Move 6 Blueprint (`< 60 s` Local, Single-Threaded, `N <= 343`)

1. **Move 6a (`S1`, `#1` `SD-KKT`):** Exact KKT $W_s^{\otimes n}$ at `s in {0.60, 0.70, 0.80, 0.90, 0.95}` on `C_7^2 (49)`, `C_7^3 (343)` + `G_27` & `C_5^2` controls; log `g_n(s)`, `Lambda_n(s)`, `R_lin_avg`, `eta_n^{KKT}(s)`, and `I_33` deg-1/deg-2 shadow histogram (+ zero-shared-code verifier). `g_3(0.70) >= 0.015` → Move 7 (`wick` `C_7^4`); `g_3/g_2 <= 0.55` → kill/reframe.
2. **Move 6b (`S4`, repaired `T1-C2-L`):** Valid-matrix-only `G_{C5}` (`L=3 -> 3.2075`, `L=4 -> 3.2237`, `lyap_ub`, zero LP) + `C_5 ⊠ C_5bar ⊠ Q_H` (`L=2 > 4.0`, target `4.5826`, record `4.9441`). Pass → Move 7 (`wick` `k=2`, `L <= 8`).
3. **Move 6c (`S6×S1`, repaired `T2-C2-2`):** Exact dual `W^* = D_{1:,1:}/(dd^T)` on `P_6` (`|T|=360`) / `P_5` (`60`) minus `eps_fs(n, P)` (`0.1459/coord` on `P_6`). Pass → Move 7 (`wick` `n=12`).
