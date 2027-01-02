# Move 153 — Cross-Disciplinary Gap-Closing Council (`SyncNPA_2^{comm}`, `H3`, `H2`, `B188`, & Ocean `372`-Cover Tightening)

| Field | Value |
| :--- | :--- |
| Status | **closed** (reconciled in [`MOVE153_REPORT.md`](MOVE153_REPORT.md)) |
| Started | 2027-01-02 |
| Question | Attack both upper (`SyncNPA_2^{comm}` on $C_7^{\boxtimes 2, 3}$ + `T_1/T_2` $N$-representability, `H3` $C_7^{\boxtimes 2}$ corner, Hauptman–Karle quartets) and lower/equality (`H2` catalytic `BD-Fin` + $J$-Leibniz, Frank–Kasper disclinations / `B188` imperfect-base towers, variable-boundary Ocean `372`-ceiling escape) |
| Builds on | [`2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/MOVE152_REPORT.md`](../2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/MOVE152_REPORT.md) · [`2027-01-02_move151-deep-reset-prior-art-invention-council/INVENTION_BLUEPRINT.md`](../2027-01-02_move151-deep-reset-prior-art-invention-council/INVENTION_BLUEPRINT.md) · [`2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_AUDIT.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_AUDIT.md) |
| Assumption it breaks | Phase 0 killed four dead routes prior to compute (`Thm 1B.1` `T_1/T_2`, `Lemma 2B.1` quartets, `Lemma 4.1` local disclination tax, `5B` 11th-decimal polish). Live tracks broke: exact Parseval-diagonal ADMM (`Prop T1.0`) scaling lossless 80-block `SyncNPA_2^{comm}` to $C_7^{\boxtimes 3}$ (`343v`); pure-algebraic mode-0 tridiagonal rank + 316-clause MUS closing `H3` corner & $\theta_{\mathrm{unif}}$ without float orbits; exact catalyst cancellation in $J'$ + 50-digit `mpmath.iv` $G_{43}^{\boxtimes 2}$ $J$-Leibniz test; Box-Cover Shadow + `SEP7` multi-scale towers; and exact-over-$\mathbb{Q}$ Schur-handle Gershgorin tightening over all Ocean schedules on $U_{1352}$ + Markov $(k+4)$-bar gluing. |

---

## Current decision

- **Certified Corridor (UNCHANGED from Move 152):**
  $$3.258840066218353\;[\text{Lean 4}] \;<\; \mathbf{3.25885888404125}\;[\text{Move 152 Ocean}] \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954\;[\text{Lean 4}].$$
  *(Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**.)*
- **Post-Audit Strategic Decisions (reconciling Audit A [`AUDIT_A_PROOFS_A.md`](phase3_audit/AUDIT_A_PROOFS_A.md) + Audit B [`AUDIT_B_REPLAY_B.md`](phase3_audit/AUDIT_B_REPLAY_B.md)):**
  - **Phase 0 Proved Kills (zero compute):** `Thm 1B.1` (`T_1/T_2` $\subseteq$ `Las_2`), `Lemma 2B.1` (quartets $=$ `Las_2`), `Lemma 4.1` (local disclination tax vanishes on `T_MDS`), `5B` (11th-decimal Ocean polish).
  - **Track 1 (`SyncNPA_2^{comm}` on $C_7$): PARK fixed-level-2.** Exact `t=0` crossings `C_7^2 = 10.006735`, `Cbar_7^2 = 4.018189`, $C_7^{\boxtimes 3}$ `k=34` (`0/80` neg, `34.030` infeas, `Las_2^+ <= 34.094969`, sign-free `FULL Las_2 <= 34.413596 < 35`, $L_3/L_2 \ge 3.3991 > \vartheta_7$, $\sigma(C_7) \ge 3.239612$), and `Lemma 1A.3` hard wall `1.000000 * \vartheta_7^2` across all real (`64/100/175`) + Audit A's **343-param complex Hermitian** cones (`Prop T1.2` & `G_{27}^3=27` withdrawn).
  - **Track 2 (`H3` on $C_7^{\boxtimes 2}$): RETIRE $m=2$ `Class U` as a prioritized decision.** `Thm 2.1` (`proved`, $\theta_0 + \theta_3 > 0.73896$, all $\theta_0 > 0.81383$, `Cor 2.1b` $n=1..6$) and `Thm 2.2` (`316/316` exact minimal MUS, triple-solver UNSAT, Audit A 2-line Block 3 proof, closing $\theta_2 + \theta_3 > 0.48685$ incl. $\theta_{\mathrm{unif}} \ge 11.071068$) close both live targets (intermediate band $\theta_0 \in [0.269723, 0.608439)$ & $n \ge 3/7$ formally open).
  - **Track 3 (`H2` `BD-Fin`): GATE strictly on $\dim(W_H^{\mathrm{Aut}(H)}) > 0$** (or dual-Class-B $Z'_H = \emptyset$). `Thm Cat-JPrime` (Part 1 with $Z'_G \neq \emptyset$) + Audit A 4-line Reynolds proof show $\dim(W_H^\Gamma) = 0$ unconditionally forces $J'(H)$ & closes `49 G_43^2 C_7` (`numerical`); Audit B sharpened 50-digit `mpmath.iv` refutation of $J$-Leibniz on $G_{43}^{\boxtimes 2}$ to `gap >= +1.478679 > 0` (mod. Slater).
  - **Track 4 (`B188` imperfect-base & towers): ESCAPE `SEP7 g5` (`<= 3.259317`).** `Thm 4A.1`/`4A.2` Box-Cover Shadow + sharper 5D dual collapse `vt(d5_I367_3shift) <= 367.148197 < Ocean^5` + bit-exact `SEP7 g5` $m=1..4$ (`49,496,015`, `>= 18,165,037,505`) certified (`d4` super-Ocean $\vartheta$ claims & `Thm 4B.2(2)` $\gamma_k \to 1$ withdrawn; `1,099/1,102/1,103` archive caveat noted).
  - **Track 5 (Ocean `372`-cover): ABANDON $U_{1352}$ & single-bar decoding.** `Thm 5.1` proves bit-exact over $\mathbb{Q}$ that ALL Ocean schedules over $U_{1352}$ are capped at `369.519678^{1/5} = 3.26232718`, while `Thm 5.2` pins the sharp cover jump at **`k^* = 3` (`7`-bar `373.991940 = 3.270186^5`)** and `Probe IIc`/`7`-bar prove single-bar decoding collapses to `367` (`Lemma 5.3` withdrawn; `Probe IIb` scoped strictly to `B1`/`deg<=8`). Next: multi-bar / multi-frame decoding grammar.

---

## Evidence

- **Reconciled Master Report:** [`MOVE153_REPORT.md`](MOVE153_REPORT.md)
- **Phase 0 Preflight & Setup:** [`phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md`](phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md) · [`phase0_blueprint/00_WICK_AND_PRIOR_ART_SETUP.md`](phase0_blueprint/00_WICK_AND_PRIOR_ART_SETUP.md)
- **Phase 1 Track Reports:**
  - [`phase1_moves/TRACK1_SYNCNPA2_C7_CEILING_AND_FOURIER_DUAL.md`](phase1_moves/TRACK1_SYNCNPA2_C7_CEILING_AND_FOURIER_DUAL.md)
  - [`phase1_moves/TRACK2_H3_C7SQ_CORNER_GIBBS_PROBE.md`](phase1_moves/TRACK2_H3_C7SQ_CORNER_GIBBS_PROBE.md)
  - [`phase1_moves/TRACK3_H2_CATALYTIC_AND_G43SQ_JLEIBNIZ.md`](phase1_moves/TRACK3_H2_CATALYTIC_AND_G43SQ_JLEIBNIZ.md)
  - [`phase1_moves/TRACK4_B188_IMPERFECT_BASE_RANK2_COUPLING.md`](phase1_moves/TRACK4_B188_IMPERFECT_BASE_RANK2_COUPLING.md)
  - [`phase1_moves/TRACK5_OCEAN_NEW_ALPHABET_BEYOND_372.md`](phase1_moves/TRACK5_OCEAN_NEW_ALPHABET_BEYOND_372.md)
- **Phase 3 Independent Dual Audits:**
  - **Audit A (Opus 5.5 line-by-line proof & code audit):** [`phase3_audit/AUDIT_A_PROOFS_A.md`](phase3_audit/AUDIT_A_PROOFS_A.md) (`45` rows: `23 CERTIFIED`, `17 FIX`, `5 REFUTED`).
  - **Audit B (Gemini 4 Neon zero-shared-code replays):** [`phase3_audit/AUDIT_B_REPLAY_B.md`](phase3_audit/AUDIT_B_REPLAY_B.md) + [`replay_t1.py`](phase3_audit/replay_t1.py), [`replay_t2.py`](phase3_audit/replay_t2.py), [`replay_t3.py`](phase3_audit/replay_t3.py), [`replay_t4.py`](phase3_audit/replay_t4.py), [`replay_t5.py`](phase3_audit/replay_t5.py) (`5/5 ALL_PASS`, `31` rows: `21 CERTIFIED`, `9 FIX`, `1 REFUTED`).

---

## Claims (Post-Audit Reconciled)

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **Phase 0 kills: `Thm 1B.1` (`T_1/T_2`), `Lemma 2B.1` (quartets), `Lemma 4.1` (local defect tax)** | `proved` | [`00_OPUS55_PREFLIGHT_VETTING.md`](phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md) | Audit A `1.1, 2.1, 4.1, 5.1` | Zero wasted compute |
| **`SyncNPA_2^{comm}` on $C_7^{\boxtimes 2, 3}$ (`10.006735`, `k=34` `0/80` neg, `Las_2^+ <= 34.094969`, sign-free `Las_2 <= 34.413596 < 35`) + `Thm T1.1` & `343`-param `Lemma 1A.3` wall** | `proved` (`T1.0`, `T1.1`) · `numerical` (SDPs/ADMM/opt) | [`t1_syncnpa2_circulant_n12.json`](data/t1_syncnpa2_circulant_n12.json), [`t1_c7_cube_admm.json`](data/t1_c7_cube_admm.json), [`t1_lemma1a3_product_fourier_dual.json`](data/t1_lemma1a3_product_fourier_dual.json) | Audit A §1 (`343`-param Hermitian, `Prop T1.2` refuted) + Audit B [`replay_t1.py`](phase3_audit/replay_t1.py) (`t=0` fix, sign-free UB) | `C_5^2 = 5.0` PASS; `W32.3` `Cbar_7^2 = 4.018189` (`40.21 <= 49`) |
| **`Thm 2.1` ($\theta_0 + \theta_3 > 0.73896$, all $\theta_0 > 0.81383$, `Cor 2.1b` $n=1..6$) & `Thm 2.2` (`316/316` minimal MUS closing $\theta_2 + \theta_3 > 0.48685$ incl. $\theta_{\mathrm{unif}} \ge 11.0711$)** | `proved` + `computer-assisted (exact)` | [`t2_unif_mus_certificate.json`](data/t2_unif_mus_certificate.json), [`t2_exact_gibbs_results.json`](data/t2_exact_gibbs_results.json) | Audit A §2 (2-line Block 3 proof) + Audit B [`replay_t2.py`](phase3_audit/replay_t2.py) (`316/316` vertex + minimality + 3-solver UNSAT) | `C_5=3`, `C_5^2=9`, `comp=5`, `70 >= 49`, `>= Ocean^2` |
| **`Thm Cat-JPrime` (Part 1 w/ $Z'_G \neq \emptyset$), Reynolds `J'`-rigidity, `Fraction` NP Farkas (`13525/158, 325/6, 1900/49`), CP-SAT 49v, & 50-digit `G_43^2` $J$-Leibniz refutation (`gap >= +1.4787`, mod. Slater)** | `proved` + `computer-assisted (exact)` + `numerical` (`dim(W^\Gamma)=0`) | [`t3_part3a_catalytic_filter.json`](data/t3_part3a_catalytic_filter.json), [`t3_part3b_g43sq_exact_face_jleibniz.json`](data/t3_part3b_g43sq_exact_face_jleibniz.json), [`t3_part3b_dual_face_check.json`](data/t3_part3b_dual_face_check.json) | Audit A §3 (4-line Reynolds proof) + Audit B [`replay_t3.py`](phase3_audit/replay_t3.py) (exact $\mathbb{Q}[u]$ `B_q`, 50-digit `+1.478679`) | Live `BD-Fin` controls: `C_5=True`, `G_27=False`, `C_7=-0.302840` |
| **`Thm 4A.1`/`4A.2` Box-Cover Shadow, `vt(d5_I367_3shift) <= 367.148197 < Ocean^5`, `d3` escapes, & bit-exact `SEP7 g5` $m=1..4$ (`49,496,015`, `>= 18,165,037,505`)** | `proved` + `computer-assisted (exact)` + `numerical` (`\vartheta/\vartheta_w`) | [`t4_imperfect_base_census.json`](data/t4_imperfect_base_census.json), [`t4_rank2_coupling_results.json`](data/t4_rank2_coupling_results.json), [`t4_part4c_refinement.json`](data/t4_part4c_refinement.json) | Audit A §4 (`4.4` & `4.8` withdrawn/repaired) + Audit B [`replay_t4.py`](phase3_audit/replay_t4.py) (sharper 5D UB, Lean `SEP7` replay) | `C_5^2` (`120 C_5s`, `a*=5`); `d3_pi_d4M108_c0` (`34.821 > Ocean^3`) |
| **`Thm 5.1` bit-exact over $\mathbb{Q}$ (`U_1352 <= 369.519678 = 3.262327^5`, `X_{0123}uJ <= 369.382426`), `Thm 5.2` Markov `k^*=3` (`373.991940`), & `Probes I/IIa/IIb(scoped)/IIc/7-bar`** | `proved` + `computer-assisted (exact)` + `numerical` (IPM LPs) | [`t5_dual_cert_U_1352_full.json`](data/t5_dual_cert_U_1352_full.json), [`t5_dual_cert_X0123_u_J.json`](data/t5_dual_cert_X0123_u_J.json), [`t5_markov_sliding_curve.json`](data/t5_markov_sliding_curve.json), [`t5_step23_decoding_probes.json`](data/t5_step23_decoding_probes.json) | Audit A §5 (`Lemma 5.3` withdrawn, `IIb` scoped) + Audit B [`replay_t5.py`](phase3_audit/replay_t5.py) (both 14-digit $\mathbb{Q}$-margins bit-for-bit!) | Zero-trust `strongest.json`/`atoms.json`/`ocean372.txt` (`1,352/1,352` tight) |

---

## Closing summary

Move 153 held the certified corridor unchanged (`3.25885888404125 < Θ(C_7) <= 3.3176672073940954`) while executing a clean, dual-audited synthesis across all five open fronts: four dead routes were killed analytically in Phase 0; fixed-level-2 `SyncNPA_2^{comm}` on $C_7$ (`k=34` `0/80` neg, `Las_2^+ <= 34.095`, sign-free `Las_2 <= 34.414`, `343`-param `Lemma 1A.3` wall) and $m=2$ `Class U` 4-tensors on $C_7^{\boxtimes 2}$ (`Thm 2.1` + `316/316` minimal MUS `Thm 2.2`) are retired/parked; `H2` is sharpened to $\dim(W_H^{\mathrm{Aut}(H)}) > 0$ with a 50-digit `G_43^2` $J$-Leibniz refutation (`+1.4787`, mod. Slater); `B188` proved the Box-Cover Shadow, collapsed `d5_I367_3shift <= 367.148 < Ocean^5`, and pinned exact `SEP7 g5` towers (`49,496,015`, `>= 18,165,037,505`); and `Thm 5.1` sealed ALL Ocean schedules over $U_{1352}$ bit-exact over $\mathbb{Q}$ at `369.519678^{1/5} = 3.26232718`, pointing lower-bound work squarely at multi-bar / multi-frame decoding grammars (`k^* = 3`, `B1`, `S_2`) and genuinely super-Ocean imperfect bases.
