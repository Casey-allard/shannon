# `r2_p6_w11` — Duplicate / Kill Detector for Buckets 35–37 (`pod6_redteam`)

Deterministic 3-channel detector identifying duplicates, disguised renamings, and
retired candidate traps from closed obstruction Buckets 35–37 in
[MASTER_OBSTRUCTION_MAP_2026-12-20.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md)
(§7–§8) and
[ROUND2_AGY_BRIEF.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/ROUND2_AGY_BRIEF.md).

## Files
- [script.py](script.py) — runnable detector, `--input` CLI, live exact/numerical reference verifications, and 28-case control suite.
- [output.json](output.json) — captured deterministic output (reference verifications + per-case verdicts and channel scores).
- [submission.json](submission.json) — contract metadata (`is_candidate: false`, `status: "numerical"`).

## Detection Architecture
Each bucket evaluates three independent channels:
1. **Keyword channel (capped at 3.0):** canonical terms with a same-clause negation guard (ignores disclaimer clauses such as *"does not use Kelley-Meka"*, *"not a polar-paired reciprocal corner"*, *"avoids p2_w11 T_7(1.75)"*).
2. **Mathematical-primitive channel (capped at 4.0):** regexes over structural primitives (`E[f^p] >= 0`, `M_2(J)` KKT with `B_0=0`, `K_Lov * r_{A-A}`, `r(z)=M^2/N`, `3*{0,2,5}={0,6,1}`, polar reciprocal identity, `D(P_lambda) < 0`, `2^{H_alpha(M/n)} >= vartheta`, `P_6 <=> Kbar_3`, `(61,0,49,21,21,49)/201`, `I+(4/7)A_{P_6}`, `40729/40000`, `1+sqrt(5)=3.236068`, mode `(3,1^{d-1})`).
3. **Behavioral fingerprint channel (capped at 5.0):** exact/tolerance numeric signatures covering:
   - **Bucket 35:** `km_p3_diag_sub_lb < 0`, `p_diag_blowup_crit = 2.606194`, `m2_j_kkt_d4..d7` & collapse ratio `>= 100x`, `gamma(C_7)=1.692021` / `gamma(C_5)=1.381966`, constant-`r` collapse (`r_is_constant & B0_zero & r_hat_nonneg` or `min_E3_frac = max_Phi_d = 1.0`), `B`-core thresholds `(37, 15)`, `4*vartheta(C_7)/7 = 1.895810`, `step_minus2_0_2_4ap_implied`.
   - **Bucket 36:** polar-paired reciprocal law `(C7_sq/C7^2)*(Cbar7_sq/Cbar7^2) = 1`, `F5_polar_KL` (`10.807918 > 10.674872`), `D_P_lambda < 0` (`-5.24e-5`), `P_6 -> u_7` jump pair `(0.145207, 0.077186)`, stiffness sum `>= 1`, barycentric `VP-TH-STAB` `t*log2(5/4)` excess, quantum Rényi lock at `vartheta(C_7)`, anti-S failing all 3 Gate-1 products.
   - **Bucket 37:** `Petbar` pinch `1+sqrt(5)=3.236068` (`Pet` cap `3.223717`), `P2-W22` exact `phi(P_6) = 201/61 = 3.295082`, `P2-W04` values & `C7_sq_weight = 40729/40000`, `p2_w11` `T_7(1.75)` values (`C5=2.357023, C7=3.299832, Cbar7=2.474874, P6=3.266140, Cbar7-C5=0.117851, Cbar9-Cbar7=0.179081, C7_sq_excess=1.762857, C19_unif=8.956686`), `POD1C` `Cbar_7 ⊔ K_1` (`1.0180 > 1`) & `Paley(17) = 1+sqrt(5)`, 4-walk MS `c=0.75` trap (`phi_u=3.288105`, `h/dc^3 = -0.00012457`).

**Verdict rule:** `KILL` if `(channels_active >= 2 and total_score >= 4.0)` or `behavioral_score >= 4.0`; `FLAG` if not `KILL` and `total_score >= 2.0`; else `CLEAR`. Overall record verdict: `KILL_DUPLICATE`, `FLAG_CLOSE_REVIEW`, or `PASS_BUCKETS_35_TO_37`.

## Usage
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --input candidate.json
```

## Proved / Exact / Numerical / Killed Summary
- **Exact (`Fraction` / combinatorics inside `script.py`):**
  - Bucket 35: `3 * {0, 2, 5} mod 7 == {0, 1, 6}` (`mod7_step_bijection_ok = true`).
  - Bucket 37: `P2-W22-MS-QUAD-47` KKT witness `x = (61, 0, 49, 21, 21, 49)/201` on `I + (4/7) A_{P_6}` gives `sum(x) = 1`, `q(P_6) = 61/201`, `phi(P_6) = 201/61` (gap above `3` is `18/61`), `grad = [61/201, 440/1407, 61/201, 61/201, 61/201, 61/201]` (`p2_w22_kkt_verified = true`).
  - Bucket 37: `P2-W04` `C_7^2` weight `40729/40000`, excess `729/40000 = 0.018225`.
  - Bucket 37: verified co-homomorphism maps `P_6 -> Kbar_3` (`[0,0,1,1,2,2]`), `Kbar_3 -> P_6` (`[0,2,4]`), `P_6 -> C_7` (`[0,0,2,2,4,4]`); negative test map `C_5 -> P_6` `[0,2,1,3,5]` rejected.
- **Numerical (computed fresh in Python 3.15):**
  - Bucket 35: `vartheta(C_7) = 3.317667207394096`, `vartheta(Cbar_7) = 2.109916264174742 > 2`, `p_diag_blowup_crit = 2.606193906097782`, `gamma(C_7) = 1.6920214716300956`, `gamma(C_5) = 1.3819660112501055`, `4*vartheta(C_7)/7 = 1.8958098327966262 < 2`, `B`-core first `k > 1`: `C_7` at `k=37` (`0.980325 -> 1.034202`), `C_5` at `k=15` (`0.953791 -> 1.066305`), constant-`r` fractional `P_d(vartheta)` strictly below `2^d M` (`ratio = 0.947905` at `d=1`, `0.898524` at `d=2`; DFT rounding min `-3.25e-16, -5.02e-15`).
  - Bucket 36: `P_6 -> u_7` jump sum `0.1452066772177313 + 0.07718574411871656 = 0.22239242133644788` (`abs_err = 1.3878e-16` vs `log2(7/6)`), `F5_polar_KL` `r(C_7^2) = 1.012463474971878`, reciprocal `0.9876899510155425`, product `1.0`, `log2(5/4) = 0.32192809488736235`.
  - Bucket 37: `Petbar` pinch `1 + sqrt(5) = 3.23606797749979` (`0.0227720887185634` below `Theta_LB = 3.258840066218353`), `vartheta(Cbar_7 ⊔ K_1) = 3.109916264174742`.
- **Control suite (`28/28` exact matches, zero warnings):**
  - Positive controls: `14/14` killed (B35: `4/4`, B36: `4/4`, B37: `6/6`).
  - Hybrid controls: `2/2` exact matches (`[35, 36]`, `[36, 37]`).
  - Negative controls: `8/8` `PASS_BUCKETS_35_TO_37` (`0` false kills, `0` false flags), including 3 negation-disclaimer controls and out-of-scope Buckets 3, 16, 34.
  - Adversarial edge cases: `4/4` `PASS_BUCKETS_35_TO_37` (empty record, `NaN`/`Inf`, `null` fields, wrong types).
  - Per-bucket recall: B35 `5/5`, B36 `6/6`, B37 `7/7`.
- **Killed / scope limits:**
  - Tool only (`is_candidate: false`); covers Buckets 35–37 only and does not replace proof-level verification or Gate v8 screening.
  - `p2_w11` (`T_7(1.75)`), `P2-W04`, `P2-W22`, and `POD1C` global extension are treated as retired/killed traps per `ROUND2_AGY_BRIEF.md`.
