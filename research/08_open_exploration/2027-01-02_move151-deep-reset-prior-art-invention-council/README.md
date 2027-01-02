# Move 151 — Deep-Reset Repo-Prior-Art + All-of-Math Invention Council for Exact $\Theta(C_7)$

| Field | Value |
| :--- | :--- |
| Status | **closed** (Phases 0–4 complete & integrated into `main`; see `INVENTION_BLUEPRINT.md` for `wick` execution queue) |
| Started | 2027-01-02 |
| Base HEAD | `f78da16d7` (post-Move 150) |
| Question | Mine all 200 obstruction buckets (`B1–B200`) + Moves 1–150 to isolate shared hidden assumptions, invent cross-disciplinary Branch-B ($\Theta < \vartheta$) and Branch-A ($\Theta = \vartheta$ / lower corridor) attack programs, torture-test them adversarially (`Claude Opus 5.5`), and execute zero-shared-code exact Phase 3 kill-tests (`R1–R7`, `KT-H1..KT-H4`). |
| Builds on | [`docs/OBSTRUCTION_MATRIX.json`](../../../docs/OBSTRUCTION_MATRIX.json) (`B1–B200`), [`memory/WORKING_STATE.md`](../../../memory/WORKING_STATE.md), [`docs/SOCRATIC_NOTEBOOK.md`](../../../docs/SOCRATIC_NOTEBOOK.md), [`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md), Step 12 `track_a/`, Step 19 `r3_dual_prover.md` & `r7_tight_fill.md`, Step 20 `seat_omega.md` & `seat_psiC.md`, Moves 101–150. |
| Assumptions broken | Isolates the **Top 5 shared hidden assumptions (`HA-1..HA-5`)** across all 200 buckets and funnels compute exclusively into mechanisms breaking `HA-1` (char-$\neq 2$ non-border `Crack 2A` rigidity) and `HA-4`/`HA-5` (unconditional Fritz boundary derivations `Thm BD-Fin` + orbit-rank-deficient Class A core `G_43`). |

---

## Capacity status

$$\mathbf{3.258840066218353\;\text{[Lean 4]}} \;<\; 3.2588407547461085\;\text{[d=700 C23]} \;<\; \mathbf{3.258858884021\;\text{[Ocean]}} \;<\; \Theta(C_7) \;\le\; \mathbf{3.3176672073940954}\;\text{[Lovász }\vartheta\text{, Lean 4]}.$$

- **Corridor change in Move 151:** **UNCHANGED.** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
- **What became proved / exact-certified:**
  - `Thm H1.1` (`proved` + `R1`): unconditional 7-subspace char-$\neq 2$ Non-Fano linear rank inequality (`F_2: -1`, `F_3/F_5/F_7/Q: 0`).
  - `KT-H1a` (`computer-assisted (exact)` in $\mathbb{Q}(\zeta_5)$): Step 12's `S_21` ($n=4$) and `S_87` ($n=6$) break supports have exact primitive Farkas norm **`gcd N(y(0)) = 16 = 2^4`** — unconditionally **unliftable over EVERY field of char $\neq 2$**; `0/15,538` 1-freq extensions of `S_87` over $\mathbb{F}_{11}, \mathbb{F}_{31}$; `S_365` ($n=8$) infeasible over $\mathbb{F}_{11,31,41,61}$.
  - `KT-H1c` (`computer-assisted (exact)`): closes `seat_omega` §1.5 with exact **$\mathrm{minrk}_{\mathrm{circ}}^{\mathbb{F}_7}(\overline{C_7}^{*2}) = 6$** (char-7 circulant drop from generic `7`, countering char-7 circulant rise).
  - `Thm BD-Fin` (`proved`), `Prop H2.1` (`R6`, exact $\mathbb{Q}(u_1)$ 42v core $K_{42}$), `Thm R12-Sym` (`proved`, orbit-invertibility preserves $\Phi_s(K_{42}^2)=\Phi_s(K_{42})^2$ despite `+43.2 s^2` `(★x)` gap!), and `KT-H2` structural findings (`Q_H` vertex-critical `49v`; `MELODY` has `48v` tight cores; **`G_43`** is $D_2$-symmetric with `13` orbits, `rk_orb = 9/13`, true-SDP `Phi_0.05 = 9.8211 < 10.0024`).
  - `Thm H6.1–6.2` (`proved` + `R2`): **$\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$** via `T_MDS`, permanently burying `H6`.
  - `Thms H5-1..4` (`proved` + `R4`) & `Props 2.1–2.2` (`proved` + `R3`, 3D Lovász umbrella refutes tracial `L4.3` $\forall n \ge 1$), permanently burying `H5`.
  - `Thm D2` chain independently re-verified from raw `g710_verts.txt` (`32 K_1 + G_678 -> R -> P_R`, `2,014` edges) + corrected Ocean thresholds (`R7`: `367.559604` / `P_R > 335.559604`, `eta_Ocean = 0.9479`).
- **What only ruled out a route:**
  - `KT-H3` (`H3`, `Class U` 4-tensors): **HALTED at Step 2 (`failed G_27 positive control`)** — `best_gibbs = 9.0` on $G_{27}$ (`Sym^4(U_7)` has `0`-dim clique-fitting space); NOT an impossibility proof, but blocks $C_7^{\boxtimes 2}$ compute until $G_{27} < 9$ is achieved.
  - `KT-H4` (`H4`, weighted-pentagon $P^*/P_R$ Ocean prong): **CLOSED as non-Ocean route** — `eta(M, 4)` decays with $M$ (`0.8256 -> 0.4250`, certified dual UBs `eta(5,4) <= 0.8458`, `eta(10,4) <= 0.5179 << 0.9479`) and stalls at `0.8256` on `M = 2` through `k = 6`.
  - Permanent stop-list (`INVENTION_BLUEPRINT.md` §3): `H4` (Ocean prong), `H5`, `H6`, `H7`, `P2.2`, `P2.3-I`, `P3.2-B`, `P4.1-A`, `P4.1-B` upper, `P4.2`, `P5.2`, `P5.3-B`, `KT-3.1B` subgraph SAT.

---

## Current decision

Execute the ranked blueprint in [`INVENTION_BLUEPRINT.md`](INVENTION_BLUEPRINT.md):
1. **Rank #1 (`H1` — `wick`):** Run `S_365` (`n=8`) over $\mathbb{F}_{81}/\mathbb{F}_{2401}$ AND full-graph **`2,401v`** $\overline{C_7}^{*4}$ `r <= 19` search over $\mathbb{F}_7$ and $\mathbb{F}_{29}/\mathbb{Q}$ (verifying all `2,401 × 2,401` entries). Any verified lift kills `Crack 2A` in that char; simultaneously investigate `exp206/211` + `Thm 16-B3` subspace-restricted `DualNPA^{tr}` for $\Theta_{\mathrm{tr}} < \vartheta_7$ (`Ω-4`).
2. **Rank #2 (`H2` — `wick`):** Compute $D_2 \times D_2$ symmetry-reduced **true-SDP-face** $\Phi_s(G_{43} \boxtimes G_{43})$ (`1,849v`, dual-solver `CLARABEL` + `SCS`) and test `343v` cores of $C_7^{\boxtimes 3}$ for Class B $\sigma_2$-inadmissibility (`Thm BD-Fin` Farkas LP with mandatory `G_27` & `C_5` controls).
3. **Park `H3`** until an explicit certified $G_{27} < 9$ witness breaks the positive-control wall; **close `H4`** as an Ocean-breaking route (shift any lower-corridor effort to multi-frame `G_710`/`G_bridge900` + `d6_M1120` + all-$n$ permutohedron).

---

## Evidence

| Deliverable / Artifact | Purpose | Status / Key Result |
| :--- | :--- | :--- |
| [`INVENTION_BLUEPRINT.md`](INVENTION_BLUEPRINT.md) | Final ranked research blueprint (Prior-Art/HA-1..5 + Top Survivors + Graveyard) | Complete (integrates Phases 0–3) |
| [`phase3_verification/AUDIT_B_KILLTESTS_AND_CALIBRATION.md`](phase3_verification/AUDIT_B_KILLTESTS_AND_CALIBRATION.md) | Independent Phase 3 receipts `R1–R7` & live kill-tests `KT-H1..KT-H4` | `R1–R7` 7/7 PASS; `H1, H2` survive; `H3` halted at `G_27`; `H4` closed |
| [`phase2_audit_repair/AUDIT_A_POST_REPAIR_VERDICT_OPUS55.md`](phase2_audit_repair/AUDIT_A_POST_REPAIR_VERDICT_OPUS55.md) | Opus 5.5 Phase 2C post-repair certification & locked Phase 3 spec | `0` refuted claims; locked checklist honored 100% |
| [`phase2_audit_repair/AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md`](phase2_audit_repair/AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md) | Opus 5.5 Phase 2A 10-gate audit + reusable lemmas `L1–L9` | 12 Phase 1 proposals distilled into 7 hybrids (`H1–H7`) |
| [`phase0_archaeology/00_PRIOR_ART_AND_BLINDSPOTS.md`](phase0_archaeology/00_PRIOR_ART_AND_BLINDSPOTS.md) | Full 200-bucket taxonomy, Top 5 hidden assumptions, Top 10 assets, 8 fusions | Complete (`B1–B200` + Moves 120–150) |
| [`phase2_audit_repair/00_OPUS55_CALIBRATION_AND_TRAPS.md`](phase2_audit_repair/00_OPUS55_CALIBRATION_AND_TRAPS.md) | 10-Gate Adversarial Torture-Test Rubric | Complete |
| Phase 1 Dossiers (`phase1_inventions/`) | Chairs 2–5 (`CHAIR2_ADDITIVE_HARMONIC.md`, `CHAIR3_ALGEBRAIC_TOPOLOGICAL.md`, `CHAIR4_STATPHYS_QUANTUM_INFO.md`, `CHAIR5_EQUALITY_ARCHITECT.md`) | Complete (12 proposals) |
| Phase 2B Repairs (`phase2_audit_repair/`) | `REPAIR_CHAIR2..5.md` (`Thm H1.1`, `Thm BD-Fin`, `Prop H2.1`, `Thm R12-Sym`, `Prop H3.1`, `Prop H4.1`, `Thms H5-1..4`, `Props 2.1–2.2`, `Thms H6.1–6.2`) | Complete (all verified in `R1–R7`) |
| JSON Receipts (`data/`) | [`receipts_r1_r7.json`](data/receipts_r1_r7.json), [`kt_h1_results.json`](data/kt_h1_results.json), [`kt_h2_results.json`](data/kt_h2_results.json), [`kt_h3_results.json`](data/kt_h3_results.json), [`kt_h4_results.json`](data/kt_h4_results.json) | All 5 generated cleanly under `-W error`, single-threaded |

---

## Reproduction

All Phase 3 scripts are standalone (zero shared code with Phase 1/2), single-threaded, and `-W error` clean:

```bash
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
       VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
       PYTHONDONTWRITEBYTECODE=1

python3 -B -W error research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/run_receipts_r1_r7.py
python3 -B -W error research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h1_crack2a_lift.py
python3 -B -W error research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h3_classu_4tensor.py
python3 -B -W error research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h2_gadget_pair_bd.py
python3 -B -W error research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h4_weighted_pentagon.py
```
