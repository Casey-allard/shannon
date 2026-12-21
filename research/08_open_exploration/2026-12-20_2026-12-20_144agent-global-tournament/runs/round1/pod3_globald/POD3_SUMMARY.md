# Pod 3 Global-in-$d$ Dichotomy Audit Summary (`POD3_SUMMARY.md`)

**Auditor / Lead:** `p3_lead`  
**Pod:** `pod3_globald`  
**Current verifier:** `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v7"`)  
**Evidence directory:** `runs/round1/pod3_globald/p3_lead/` (`script.py`, `output.json`, `gate_reruns/`, `README.md`, `submission.json`)

---

## Executive Verdict

- **Official roster (`workers_lead/p3-w01..p3-w23` + `candidates_lead/`):**
  - **23/23** official workers complete and schema-clean (`0` errors; `17/17` worker-vs-candidate `gate_passed` flags agree).
  - **17/17** official candidate manifests were stored under `gate_version = "2026-12-20-v5"`. Fresh reruns under current **`2026-12-20-v7`** (saved in `p3_lead/gate_reruns/official_*.json`) agree **17/17** on both `passed` and `failed_checks`: **13 passed, 4 failed** (each `< 0.65 s`, exit `0`/`2`, `-W error`).
  - **Non-trivial certified all-$7^d$-coordinate Species 1 bounds beating `(3/7)^d` at $d=5,6,7$:** **`0 / 17`**.
  - **Upper bounds on $\Theta(C_7)$:** **`0 / 17`**.
  - Of the 13 `v7`-passing official candidates: **8** are empirical measurements on 5 fixed staged record codes only, **3** are trivial/tautological all-code lower bounds (`P3-SIZE-ENTROPY`, `P3-SLAB3`, `P3-FOURIER-L1L2`), **1** is counterexample-refuted as a universal claim (`P3-BOHR-RANK`), and **1** is explicitly `killed` as a Bucket-22 duplicate (`P3-PHASE-KILL`).
- **Unrostered / quarantined backup directories (excluded from the official 24-member roster):**
  - `quarantine_backup/` holds **28** entries. Five additional root-spawned backup worker directories sit unquarantined at top-level (`p3_w18`, `p3_w20`, `p3_w21`, `p3_w22`, `p3_w23`).
  - **Important separate finding — `p3_w23` (`P3-W23-EDGE-SHELL-GIBBS-KL`):** passes fresh `v7` (`0.463 s`, `failed=[]`) and is a **genuinely dual-certified all-$7^d$-coordinate KL lower bound** (verified directly over all $7^d$ coordinates without orbit compression to `<= 1.78e-15`). **However**, it is (i) unrostered/quarantined, (ii) conditioned on $|I| = \vartheta(C_7)^d$ which is **irrational for all finite $d=4..7$** (vacuous for literal finite 0–1 sets), (iii) strictly positive on tight $C_5$ at $\sqrt{5}$ too (`0.015421..0.005916`, beating $(2/5)^d$ at $d=5..7$), (iv) driven purely by a $B_{\ge 1}$ $e_1$-mean shift giving $\Omega(d(25/49)^d)$ vs $(21/49)^d$ while the minimizing Gibbs $q^*$ is flat (`max q*/cap = 0.0298 -> 0.0032`), and (v) dual to degree-2 edge-zero equations (Bucket 25). **It does NOT prove $\Theta(C_7) < \vartheta(C_7)$.**
  - **Upper bounds on $\Theta(C_7)$ from unrostered dirs:** **`0`**.

---

## 1. Official 23-Worker Audit (`workers_lead/p3-w01..p3-w23`)

All 23 official workers have `submission.json`, valid `output.json`, non-empty `README.md`, and at least one `.py` script, with valid status vocabulary and valid `closed_bucket_check` (`closest_buckets` in `1..28`, `why_not_closed >= 40` chars).

| Worker | Subteam | Status | Candidate | `gate_passed` (v7 rerun) | Closest Buckets |
|---|---|---|---|---:|---|
| `p3-w01` | `provenance` | `computer-assisted (exact arithmetic)` | — | `False` | `[18]` |
| `p3-w02` | `spectral_bohr` | `numerical` | — | `False` | `[18, 12, 17]` |
| `p3-w03` | `prior_art` | `numerical` | — | `False` | `[7, 9, 12, 17, 18, 19, 21, 22, 25, 26, 27]` |
| `p3-w04` | `global_in_d_optimal_face_dichotomy` | `numerical` | `P3-BOHR-LINF` | `True` | `[17, 18, 3]` |
| `p3-w05` | `global_l4_additive_energy` | `numerical` | `P3-L4-ENERGY` | `True` | `[12, 18, 26]` |
| `p3-w06` | `global_in_d_optimal_face` | `killed` | `P3-B1-SURPLUS` | `False` | `[18]` |
| `p3-w07` | `entropy_method_full_grid_spectral_flatness` | `numerical` | `P3-SPEC-ENTROPY` | `True` | `[18, 21, 7]` |
| `p3-w08` | `clique_fourier_balance` | `killed` | `P3-CLIQUE-BALANCE` | `False` | `[12, 19, 26]` |
| `p3-w09` | `global_l6_spectral_concentration` | `numerical` | `P3-SIXTH-MOMENT` | `True` | `[12, 21, 17]` |
| `p3-w10` | `bohr_rank_certificate` | `numerical` | `P3-BOHR-RANK` | `True` | `[18, 17, 27]` |
| `p3-w11` | `global_fourier_slab_structure` | `numerical` | `P3-SLAB3` | `True` | `[17, 18]` |
| `p3-w12` | `scaling_analysis` | `numerical` | — | `False` | `[18, 22, 12, 21, 20, 27]` |
| `p3-w13` | `size_entropy` | `numerical` | `P3-SIZE-ENTROPY` | `True` | `[7, 18, 19]` |
| `p3-w14` | `global_in_d_optimal_face` | `killed` | `P3-LOCAL-DECAY-KILL` | `False` | `[27, 25, 20]` |
| `p3-w15` | `global_in_d_phase_coherence_diagnostic` | `killed` | `P3-PHASE-KILL` | `True` | `[22]` |
| `p3-w16` | `global_in_d_optimal_face` | `numerical` | `P3-B0-LEAK` | `True` | `[22, 18]` |
| `p3-w17` | `global-in-d spectral concentration / L1-L2 uncertainty` | `numerical` | `P3-FOURIER-L1L2` | `True` | `[17, 21, 12]` |
| `p3-w18` | `global_in_d_optimal_face_dichotomy` | `killed` | `P3-PAIRMI-KILL` | `False` | `[7, 18, 19]` |
| `p3-w19` | `globald_optimal_face` | `numerical` | `P3-HEAVY-MASS` | `True` | `[18, 17]` |
| `p3-w20` | `adversarial_audit` | `computer-assisted (exact arithmetic)` | — | `False` | `[18, 17, 20]` |
| `p3-w21` | `global_in_d_scaling_and_regression` | `numerical` | `P3-IPR` | `True` | `[18, 21]` |
| `p3-w22` | `global_in_d_collision_energy` | `numerical` | `P3-COLLISION` | `True` | `[12, 18]` |
| `p3-w23` | `artifact_validation` | `computer-assisted (exact arithmetic)` | — | `False` | `[27]` |

Note on `p3-w03`: `p3-w03` checked prior art via SSH to `wick` (since local `scripts/archive_search.py` fails on macOS due to hardcoded `/home/callard/shannon`); `p3-w20` confirmed exact integer independence on all 5 `stage12/stage25` codes and matched `canonical_stats.json` to `<= 1.11e-16`; `p3-w23` validated `23/23` workers and `17/17` candidates with `0` errors.

---

## 2. Fresh `verify_candidate.py` (v7) Reruns & Certification Classification

Baseline `(3/7)^d`: `d4 = 0.0337359434`, `d5 = 0.0144582614`, `d6 = 0.0061963978`, `d7 = 0.0026555990`.  
Independent zero-shared-code recomputation on the 5 `stage12/stage25` codes matches every `candidates_lead/*/output.json` to `max_abs_diff <= 2.075e-15`.

| Candidate ID | Stored (`v5`) -> Rerun (`v7`) | Runtime (s) | `d4` / `d5` / `d6` / `d7` (`stage12/25`) | Certified all-$7^d$ bound? | Classification |
|---|---|---:|---|---|---|
| `P3-B0-LEAK` | `True` -> `True` | `0.316` | `0.06929 / 0.05993 / 0.03869 / 0.01751` | **No** | Empirical record-code diagnostic (Bucket 22); decays toward 0; exact $B_0$ floor given $M$ is below $(3/7)^d$. |
| `P3-B1-SURPLUS` | `False` -> `False` (`d7`) | `0.369` | `0.21757 / 0.16376 / 0.03462 / -0.06513` | **No** | Killed (gate fail at $d=7$; Bucket 18). |
| `P3-BOHR-LINF` | `True` -> `True` | `0.599` | `0.68461 / 0.67406 / 0.67918 / 0.69248` | **No** | Empirical record-code diagnostic (Bucket 18; map R2 flat codes drop to `0.3479` at $d=4$, `0.1491` at $d=7$). |
| `P3-BOHR-RANK` | `True` -> `True` | `0.271` | `1.0 / 1.0 / 1.0 / 1.0` | **No** | **Counterexample-refuted** universal claim: `[5,3]` linear code in $C_7^5$ (`M=343`) has rank `2/5 = 0.40` (also map R1). |
| `P3-CLIQUE-BALANCE` | `False` -> `False` (`d5..d7`) | `0.326` | `0.02448 / 0.01173 / 0.00529 / 0.00238` | **No** | Killed (gate fail; algebraically `(3/7)^d - 1/M`). |
| `P3-COLLISION` | `True` -> `True` | `0.283` | `0.19844 / 0.13502 / 0.04041 / 0.03737` | **No** | Empirical record-code diagnostic (Bucket 12; `stage22 d6_1109` drops to `0.02739`). |
| `P3-FOURIER-L1L2` | `True` -> `True` | `0.294` | `2.35101 / 2.36959 / 2.45460 / 2.32697` | **Yes (trivial)** | Tautological: `>= 1` by $\ell_1 \ge \ell_2$ on every nonzero vector; *higher* on flatter spectra (`stage22 d6_1109` = `2.51069`). |
| `P3-HEAVY-MASS` | `True` -> `True` | `0.417` | `0.41220 / 0.29069 / 0.07920 / 0.05570` | **No** | Empirical record-code diagnostic (Bucket 18; steep decay; fails on flat codes). |
| `P3-IPR` | `True` -> `True` | `0.481` | `0.29495 / 0.30369 / 0.25839 / 0.28387` | **No** | Empirical record-code diagnostic (Bucket 12 rescaling; `C5^4` keyed-flat = `0.34330`). |
| `P3-L4-ENERGY` | `True` -> `True` | `0.571` | `3.41166 / 5.18343 / 3.28654 / 7.34909` | **No** | Empirical record-code diagnostic (Bucket 12; non-monotone; `stage22 d6_1109` = `1.90542`). |
| `P3-LOCAL-DECAY-KILL` | `False` -> `False` (`d5..d7`) | `0.035` | `0.03374 / 0.01446 / 0.00620 / 0.00266` | Yes (control) | Killed negative control: exact `(3/7)^d` (Bucket 27). |
| `P3-PAIRMI-KILL` | `False` -> `False` (`d5`) | `0.068` | `0.05123 / 0.00548 / 0.00735 / 0.06584` | **No** | Killed (gate fail at $d=5$; Bucket 7). |
| `P3-PHASE-KILL` | `True` -> `True` | `0.643` | `0.35181 / 0.24066 / 0.11072 / 0.09471` | **No** | **Killed** Bucket-22 duplicate (`status="killed"` in worker; weak `v7` gate passes numerically only). |
| `P3-SIXTH-MOMENT` | `True` -> `True` | `0.203` | `1.11991 / 1.47852 / 0.48543 / 1.22647` | **No** | Empirical record-code diagnostic (no universal LB; `stage22 d6_1109` = `0.21644`). |
| `P3-SIZE-ENTROPY` | `True` -> `True` | `0.365` | `0.77538 / 0.76484 / 0.77737 / 0.77272` | **Yes (trivial)** | Tautological: `>= log(7/vartheta(C7)) = 0.74667755` for every $|I| \le \vartheta^d$ (restates $\vartheta < 7$). |
| `P3-SLAB3` | `True` -> `True` | `0.213` | `0.46171 / 0.44007 / 0.47405 / 0.45923` | **Yes (trivial)** | Tautological: `>= 3/7 = 0.42857143` by pigeonhole over 7 cyclic 3-windows for every nonzero function on $\mathbb{Z}_7^d$. |
| `P3-SPEC-ENTROPY` | `True` -> `True` | `0.243` | `0.46938 / 0.47165 / 0.32492 / 0.39192` | **No** | Empirical record-code diagnostic (`C5^4` keyed-flat = `0.47923`, higher than $C_7$ at $d=4..7$; `stage22 d6_1109` = `0.22793`). |

---

## 3. $C_5$ Calibration, `stage12` vs `stage22` Sensitivity, & `[5,3]` Counterexample

- **$C_5$ calibration (`C5_d1_M2`, `C5_d2_M5`, nonlinear keyed-flat `C5_d4_keyed_flat_M25` — all verified 0-conflict, Parseval `1.0`):**
  None of the 13 `v7`-passing official metrics separates $C_7$ from tight $C_5$ ($\Theta(C_5)=\sqrt{5}$). On `C5_d4_keyed_flat_M25`, the values equal or exceed the $C_7$ `d=4..7` values on `P3-BOHR-LINF` (`1.0000`), `P3-L4-ENERGY` (`8.0000`), `P3-SIXTH-MOMENT` (`4.8000`), `P3-SPEC-ENTROPY` (`0.4792`), `P3-IPR` (`0.3433`), `P3-SIZE-ENTROPY` (`0.8047`), `P3-SLAB3` (`0.6250`), `P3-HEAVY-MASS` (`0.4667`), `P3-COLLISION` (`0.3600`), and `P3-PHASE-KILL` (`0.6276`), while `P3-B0-LEAK = 0.0` (exact Lovász face).
- **`stage12/stage25` vs `stage22` record-code files:**
  Four of the five `stage22` files listed in the brief are **distinct** 0-conflict independent sets from `stage12/stage25` (intersections: `d4_108: 6`, `d5_367: 258`, `d6_1109: 9`, `d7_3670: 18`; only `d7_3686` is identical). On `stage22` `witness_wa_d6_func_1109.txt`, empirical metrics drop sharply relative to `seed_d6_1109.txt` (`P3-BOHR-LINF`: `0.6792 -> 0.5274`, `P3-L4-ENERGY`: `3.2865 -> 1.9054`, `P3-SIXTH-MOMENT`: `0.4854 -> 0.2164`, `P3-SPEC-ENTROPY`: `0.3249 -> 0.2279`, `P3-COLLISION`: `0.0404 -> 0.0274`, `P3-HEAVY-MASS`: `0.0792 -> 0.0602`, `P3-PHASE-KILL`: `0.1107 -> 0.0768`, `P3-IPR`: `0.2584 -> 0.2359`), while `P3-FOURIER-L1L2` rises (`2.4546 -> 2.5107`).
- **Explicit `[5,3]` linear code counterexample in $C_7^{\boxtimes 5}$ ($M=343 = 93.46\%$ of `367`):**
  Generator `G = [[1,0,0,2,1],[0,1,0,1,5],[0,0,1,3,3]]` over $\mathbb{F}_7$ (exact `0` conflicts, `0` duplicates, Parseval `1.0`) has `heavy_b1_count = 24` and **`heavy_b1_rank = 2/5 = 0.40`** (dual dimension 2), directly refuting any universal `P3-BOHR-RANK = 1.0` claim. (`P3-PAIRMI-KILL = 0.0` on this code too.)
- **Documentation erratum confirmed:** `POD3_DEFINITIONS.md` §2 prints *non-principal* $\sum_{\chi\neq 0}|\hat{x}|^4/M^4$ (`3.4117, 5.1834, 3.2865, 13.2889, 7.3491`), whereas `POD_REPORT.md` §6 and `canonical_stats.json` print *all-mode* $\sum_\chi|\hat{x}|^4/M^4$ (`4.4117, 6.1834, 4.2865, 14.2889, 8.3491`), differing by exactly `1.0` (the DC term).

---

## 4. Unrostered Top-Level Backup Directories (Excluded from Official Roster)

Five backup dirs sit at `pod3_globald/p3_w{18,20,21,22,23}` (timestamps `18:52–19:42`), separate from `quarantine_backup/` (28 entries) and `workers_lead/`:

| Dir | Role / Candidate | Stored (`v6`) -> Rerun (`v7`) | Independent Audit Finding |
|---|---|---|---|
| `p3_w18` | Diagnostic (`is_candidate=false`) | — | Exact $E_{\mathrm{add}}, U^3, B_0$-leakage, $S_3$ ledger on the 5 `stage22` codes (non-monotone `d6_1109`). |
| `p3_w20` | Diagnostic (`is_candidate=false`) | — | Primal ADMM-FW lower bounds on $\Phi_d, \Psi_d$ / upper bounds on $\min E_{\mathrm{edge}}$ on $P_d(\vartheta), P_d(3.30)$ ($d=4..7$); no dual upper bound on $\Phi_d$ or $\Theta(C_7)$; `parents[6]` bug left `record_codes_check` empty. |
| `p3_w21` | `P3-W21-BOHR-FLAT-DICHOTOMY` | `False` -> `False` (`d5..d7`) | Exact Delsarte LP Bohr+flat dichotomy gap is identically `0.0` for all $d=1..7$ (Bucket 18/21). |
| `p3_w22` | `p3_w22_booleanity_certified_defect_envelope` | `False` -> `False` (`d5..d7`) | Verified via 100-digit `Decimal`: `env = 1.065e-3, 1.173e-3, 1.920e-4, 2.865e-5` (12.3×–92.7× below `(3/7)^d` at $d=5..7$). |
| `p3_w23` | `P3-W23-EDGE-SHELL-GIBBS-KL` | `True` -> `True` (`0.463 s`) | **Direct all-$7^d$-coord dual check matches to `<= 1.78e-15`:** `d4=0.0475434595, d5=0.0407116624, d6=0.0320926652, d7=0.0239467081` nats (`1.41x..9.02x` above `(3/7)^d`). **NOT a $\Theta(C_7)$ obstruction:** (1) unrostered backup; (2) assumes $|I|=\vartheta(C_7)^d$ which is non-integer for all finite $d=4..7$; (3) float64 `exp`/`log` (not interval/Lean); (4) beats `(3/7)^d` purely via $B_{\ge 1}$ mean shift $\mathbb{E}_{u_{B\ge 1}}[e_1] = -d\frac{4}{5}\cos(\pi/7)\frac{5^d}{7^d-5^d}$ (`-1.0146, -0.8231, -0.6623, -0.5288`) yielding Gaussian $e_1$-only KL `0.03171, 0.02223, 0.01429, 0.00870` $\sim d(25/49)^d$ vs $(21/49)^d$; (5) tight $C_5 @ \sqrt{5}$ is also positive (`0.015421, 0.012019, 0.008650, 0.005916`, beating $(2/5)^d$ at $d=5..7$); (6) minimizing $q^*$ is flat (`max q*/cap = 0.0298 -> 0.0032`) and constraints are dual to degree-2 edge-zero equations (Bucket 25). |
