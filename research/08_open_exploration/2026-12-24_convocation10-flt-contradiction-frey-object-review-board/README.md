# 2026-12-24 — Convocation 10: FLT Proof-by-Contradiction ("Frey Object") Design Board & Move 41–43 Build/Test Plan

| Field | Value |
| :--- | :--- |
| Status | **closed** — 6-chair two-round convocation complete ([`checks/a1_conv10_probes.py`](checks/a1_conv10_probes.py), **zero-matmul AST `0` violations**, `-B -W error`, exit `0`, `0.958 s` independently re-verified); corridor unchanged |
| Date | 2026-12-24 |
| Question | Design an explicit **FLT / Frey-Object proof-by-contradiction architecture** for $\Theta(C_7)$ vs $\vartheta(C_7)$ (both Branch A: assume $\Theta = \vartheta \implies \mathcal{F}_A \implies$ contradiction, and Branch B: assume $\Theta < \vartheta \implies \Phi \in \Delta(\mathcal{G}) \implies$ contradiction), audit every claim with live zero-matmul falsification probes, and produce a complete **Moves 41–43 Build & Test Plan**. |
| Corridor | `3.258840066218353` (Lean) `<= 3.2588407547461085` (`C23 d=700`) `<= Theta(C_7) <= 3.3176672073940954` (log-gap `0.0178903522`; **both branches open**) |

## Chair Memos & Verification Receipts

0. **[`memos/00_BLACKBOARD_BRIEF.md`](memos/00_BLACKBOARD_BRIEF.md)** — Post-Move-40 ground truth (`95aa81a9f`), 51 closed buckets, FLT/Frey-object mandate, calibration quartet (`C_5`, `C_5^4` KF, `W32.3`, `G_27`), and mandatory zero-matmul compute law.
1. **[`memos/01_T1_conv10_algebraic_frey.md`](memos/01_T1_conv10_algebraic_frey.md)** — Chair T1 (*Algebraic & Operator-Algebraic*): cubic Galois non-integrality `t^3+7t^2-49t+49=0` (`Thm T1-A2`), exact `Cay(S_7, S_{30})` `630` disjoint `K_8`s & isolated cyclic shifts (`Thm T1-A3`), `H_9` `V_+(5) ⊕ V_-(4)` anatomy (`Thm T1-B1`), and `Theta_tr` / `Track M` escape (`Thm T1-B2`).
2. **[`memos/02_T2_conv10_analytic_frey.md`](memos/02_T2_conv10_analytic_frey.md)** — Chair T2 (*Analytic, Fourier & Entropic*): `T2-Ribet-1` keying-invariant slice-Gram defect bound, `T2-Ribet-2` (`Phi(eta) > ln vt_7` target), `Prop T2-Ribet-3` replica/3-pt DFT map, and **`M40A-1` / `Thm T2-M2*`** (all 7 Move 40A `beta=100` entries equal `367·vt_7^{d-5}`!).
3. **[`memos/03_T3_conv10_equality_frey.md`](memos/03_T3_conv10_equality_frey.md)** — Chair T3 (*Constructive Combinatorics & Equality*): **`W32.3` stratum fix** (`Delta_{C_5}` only), exact **`Phi(H_8bar) = Phi(H_9bar) = 3`**, **`Thm T3-1-NoGo`**, brand-new **32-regular supergraph `Q_H^+`** (`0` prior-art hits, `Q_H^+bar = (Cbar_7^3)[H^perp]`, `alpha=4, vt=vt'=5.216755`), and **`C_5^6` triangular keyed-flat `I_3(f)`** (`Thm T3-STRESS`).
4. **[`memos/04_T4_conv10_crossdomain_frey.md`](memos/04_T4_conv10_crossdomain_frey.md)** — Chair T4 (*Cross-Domain Provocateur*): tilted-handle Bessel existence (`T4-1a`), shift-invariant Rényi-2 reduction (`T4-1b`), `M_{U^2}/Q_slice/E_fib` (`T4-2`), escape hypergraph & Karp max-plus (`T4-3A/B`), `W32.3` / `NPA-omega` on `Cbar_7` (`T4-4`), and `S1×S3×S4` synthesis (`T4-5`).
5. **[`memos/05_A1_conv10_redteam_audit.md`](memos/05_A1_conv10_redteam_audit.md)** + **[`checks/a1_conv10_probes.py`](checks/a1_conv10_probes.py)** / **[`checks/a1_conv10_probes.json`](checks/a1_conv10_probes.json)** — Chair A1 (*Adversarial Red-Team Auditor*): AST zero-matmul `0` violations, `0.958 s` independently re-verified, exit `0`.
6. **[`memos/06_A2_conv10_flt_blueprint.md`](memos/06_A2_conv10_flt_blueprint.md)** — Chair A2 (*Chief Synthesis & Blueprint Architect*): reconciled 19-row verdict ledger, formal Branch A (`F_A`) & Branch B (`Phi`) Frey-object architecture, closed-bucket escape table, 5-graph calibration survival proof, distance-to-proof scorecard, and complete **Moves 41–43 Build & Test Plan**.

## Reconciled Verdict Totals (`19` Audited Claims)

- **`SURVIVES (proved)`: 7** (`Thm T1-A2`, `Thm T1-A3`, `Thm T2-M2* + M40A-1`, `T3-1b Q_H^+`, `T3-3 Thm T3-STRESS`, `T4-1a`, `Thm T2-Ribet-2`)
- **`SURVIVES`: 3** (`Thm T1-A1`, `Thm T1-B2`, `Prop T2-Ribet-3`)
- **`WOUNDED`: 7** (`Thm T1-B1`, `Thm T2-Ribet-1`, `T3-1a`, `T4-1b`, `T4-2`, `T4-3A`, cross-chair `W32.3` unconditional overclaim)
- **`KILLED` (as written): 2** (`T3-0` literal `Kbar_7 ⊠ Q_H <= C_7^3` — true map is **lexicographic blowup `Q_H[Kbar_7] <= C_7^3`**; `T4-4c` literal `X_0(Cbar_7)[0,3] = -0.07928` — exact value is **`0.0`**)

### Key Overrides Enforced in the Blueprint
- `W32.3` (`Phi(Cbar_7) <= sqrt(5)`) holds **only** on the `C_5`-tight stratum `Delta_{C_5}(G)` (unconditionally `(2.109916, 7/3]`).
- `T1-B1` `X_{14}` acts as `±1` per factor on `e_{14}^±` (not uniform `(-1)^r`); `H_9` `odd-F_1` `99.0%` gap captures stand exact.
- `T2-Ribet-1` `k=1` exact formula is `(vt_q/q) p_1` (prior art disclosed in `c7_new_math` Cycles 4/7/10).
- `T4-1b` asymptotic `n^{-1} vt_7^{-n} > 7^{-2n/3}` crossover is **`n >= 37`**.
- `T4-2` `M_{U^2}` broke below `1.0` on `KF_chiral`, `KF_quad`, `I_3_block`, and `I_3_chiral`; `Q_slice` must project orthogonal to constant-coordinate characters.

## Moves 41–43 Build & Test Plan (Summary — Full Spec in [`06_A2_conv10_flt_blueprint.md`](memos/06_A2_conv10_flt_blueprint.md))

1. **Move 41 (`move41-frey-first-strike`):**
   - **`M41-A` (`Q_H^+`):** Exact `alpha((Q_H^+)^2)` vs `21`, `C_5` analogue `Q_{H_5}^+`, pure-scalar `vt'`, and single-copy `alpha_qc(Q_H^+)` (`49v`, `16` non-edges).
   - **`M41-B` (Branch A Full-`n`):** Relaxed `RLT-3 + edge_zero` `delta_n^min` on `C_7^{2,3,4}`, `T2-Ribet-1` defect on `I_367..I_134705` vs `I_3(f)`, and Rader-7 full-`n` `P_4, P_5` `||p||_2^2 <= 7^{-2n/3}` + `Lambda_n`-ball `Phi(eta)`.
   - **`M41-C` (`Cay(S_7)` & `H_9`):** Fine-step (`lr=0.1/sqrt(it)`) `Cay(S_7, S_{30})` `full` vs `noshift` dual + `H_9^{3,4}` `V_+(5) ⊕ V_-(4)` `Z_2^k`-graded `odd-F_1` scaling vs `O(1/k)` collapse.
2. **Move 42 (`move42-frey-contradiction-sharpening`):**
   - **`M42-A`:** `NPA-omega` / `B49` `W32.3` check on `Cbar_7^{2,3}`, `H_9^2`, `Q_H^2/(Q_H^+)^2`, plus `B46` `p in (0, 0.1238182)` sweep.
   - **`M42-B`:** `M40A-1`-corrected multi-fiber `Track M` (`(6,5)..(9,5)`) + tropical Karp `M_1` Bellman–Ford cert.
   - **`M42-C`:** Two-scale Rader-7 split (`E_1` vs `E_2`), `T2-Ribet-3` replica/3-pt DFT, and sanitized `T4-2`/`T4-3A` census on `I_367..I_134705`.
3. **Move 43 (`move43-frey-cert-synthesis`):** Conditional Branch A dual-multiplier cert (`M43-A`), Branch B exact dual / `Theta_tr` escalation (`M43-B`), and Lean-4-ready unification spec (`M43-C`, `ShannonC7/` untouched).
