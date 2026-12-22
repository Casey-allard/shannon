# Team `Gamma-Verifier` — Chunk 13 Independent Audit Report

**Overall Verdict:** **`PASS`** (`overall_pass: true`)  
**Zero Shared Code:** All checks in [verify_chunk13.py](verify_chunk13.py) were implemented independently from scratch without importing any code from the 4 Chunk 13 team directories or `chunk6/`–`chunk12/`.  
**Machine-Readable Report:** [gamma_chunk13_report.json](gamma_chunk13_report.json) (strict RFC 8259 JSON, `allow_nan=False`).  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`

---

## 1. Hygiene & Isolation Audit (`PASS`, `2.978 s`)

- **`__pycache__` / `.pyc` / iCloud `* 2.*`–`* 9.*` conflicts / `.npz`, `.npy`, `.log`, `.stdout`, `.dylib`, `.so`, `.o`, `.a`, `.exe` / `.c` leftovers / compiled ELF or Mach-O binaries:** **`0`** across all of `chunk13/`.
- **`py_compile` (to temp dir, `-B -W error`):** **`17/17`** `.py` files clean (all 4 teams + `verify_chunk13.py`).
- **Strict RFC 8259 JSON (`parse_constant=reject`):** **`66/66`** team JSON files clean (zero `NaN`, `Infinity`, `-Infinity`).
- **AST Audit (4 teams):** **`0`** `time_limit` caps, **`0`** `allow_nan=True`. Only expected transient C99 compilation/loading (`subprocess.run` / `ctypes.CDLL`) in `alpha_d6_anew_4layer/prove_exact_k15_special.py` and `alpha_d6_anew_4layer/t4_cond03_exact.py` (with zero `.c`/`.dylib`/`.so`/`.o` retained on disk).
- **Git Isolation:** **`0`** tracked modifications inside `chunk1/`–`chunk12/`, `research/campaigns.json`, `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`. (`31` unrelated concurrent repo entries / pre-existing untracked `chunk11/` dylibs noted separately.)

---

## 2. Isolated Verify-Only & Temp-Copy Re-runs (`PASS`, `rc = 0`, `0` warnings)

| Team | Mode | Exit | Warnings | Runtime | Integrity / Match |
|---|---|---:|---|---:|---|
| `beta_f1c_c72xk1` | `script.py --verify-only` | `0` | `0` | `0.012 s` | `VERIFY-ONLY PASS` |
| `alpha_schrijver_d5` | `script.py --verify-only` | `0` | `0` | `~3m 34s` | All raw witnesses match `< 1e-10`; `results.json` SHA-256 unchanged (`4c810e37...`) |
| `alpha_d6_anew_4layer` | `script.py --verify-only` | `0` | `0` | `< 0.1 s` | `VERIFY PASS`; `results.json` SHA-256 unchanged (`ed518204...`) |
| `beta_asym_chain` | Temp-copy full `script.py` | `0` | `0` | `56 s` | **`0`** numerical/structural diffs vs saved `results.json` (tol `1e-4` rel; excl. elapsed/runtime) |

---

## 3. Independent Mathematical Audits (`PASS`, `178.971 s`, `rc = 0`, `0` warnings)

### 3.1 `beta_f1c_c72xk1` (`PASS`, `127.264 s`)
- **`C_7^2` `10`-IS & `H_1 = C̄_9` `4`-clique system:** Independently enumerated **`980`** `10`-ISs (`200` containing `(0,0)`, `Aut(C_7^2)` orbit sizes **`[392, 392, 196]`**). Confirmed `Q_q = {q, q+2, q+4, q+6} mod 9` are `K_4` cliques in `H_1` and **`5`** exact `D_9` classes (`P0..P4`) at `∑ m_h = 22, S_q ≤ 10`.
- **Exact `α(C_7^2 ⊠ H_1) = 21` proof:**
  - Positive self-test `SELFTEST_21` (`[3,2,1,1,3,3,2,3,3]`): **`found = True`**, `0` edges (`1,034,743` nodes).
  - Independent `10`-IS pattern-decomposition proof ruled out **all 5/5** classes `P0..P4`: `P0` (`4.02 s`), `P1` (`16.98 s`), `P2` (`4.99 s`), `P3` (`33.69 s`), `P4` (`25.79 s`).
  - Independent pure-graph `HiGHS` MILP (zero time limit, `451` `K_16` clique/fiber/fix constraints) on `P0`: **`Infeasible` (`Status 8`, `22.722 s`)**.
- **Hamiltonian `C_9` bound:** `⌊9·21/2⌋ = 94 < 95.580388 = 9/r_0^2`; `u_81` max `0.983465 < 1` (slack `0.016535`), `e_v` max `0.941616 < 1`.
- **Zero-edge witness checks:** Verified `SELFTEST_21`, `chunk12_witness_21`, `C_7^2 ⊠ C_9` `44`-IS, **all `11/11`** `C_7^2 ⊠ K_1` ISs, and **all `4/4`** `C_7^3 ⊠ H_1` ISs (both `67`-ISs `free_sa_400k` & `warm66_sa_400k`, plus both `66`-ISs).
- **Independent `CLARABEL` certifications (`optimal`):**
  - `C_7^2 ⊠ C_9` `44`-IS `h_{TH(C̄_9)}`: **`10.16949215`** (vs saved `10.16949231`, `min_eig = -3.02e-10`).
  - `C_7^2 ⊠ K_1` `skew_h1_08` (`88`-IS) `h_{TH(K̄_1)}`: **`10.20045557`** (exact match, `min_eig = -3.58e-9`).
  - `C_7^3 ⊠ H_1` `free_sa_400k` (`67`-IS) `h_{TH(C_9)}`: **`32.62303339`** (vs saved `32.62303370`, `min_eig = -1.11e-9`).
- **`C_7^2 ⊠ C̄_7` profiles:** Confirmed unique `m23 = [3,3,3,3,3,4,4]` and exact `20` `D_7` classes at `∑ m = 22`.

### 3.2 `alpha_schrijver_d5` (`PASS`, `45.938 s`)
- **Integrity:** `results.json` SHA-256 confirmed `4c810e37c8ccda96b6e8e21c7c9b5a61799653568d4fe857cbcb991c2f774bc4`.
- **Exact disjoint-union theorem (`d = 2, 3, 4`):** Confirmed `A = (C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7` and `B = N_{d-1}[0] × {5}` lie inside both `H_{(0^{d-1}, 3)}` (exact equality `V = A ∪ B`) and `H_{(0^{d-1}, 2)}`, with `0` edges between `A` and `v* = (0^{d-1}, 5)` and `v*` universal in `B` (diagnostic: boundary of `B` has `6` edges to `A` at `d=2` and `96` at `d=3`, so the disjoint union is strictly `A ⊔ {v*}` as claimed).
- **`C_7^5` counts & constants:** Verified `ϑ(C_7)^5 - 2 = 399.9426585010709` and `|V|` counts `00003: 16,321`, `00002: 16,402`, `33333: 16,321`, `22222: 16,322`, `00002_00005: 16,240`.
- **Zero-shared-code `B_4 × Z_2` Artin-Wedderburn dual checks (independent irrep construction & Gram-orthogonalized eigenvalue check, plus 200-vertex direct submatrix bound):**
  - `00003` `theta` (`d5_00003_lbfgs_theta_s3.json`): **`λ_max = 399.63660176`** (`diff = 1.71e-12`, `sym_err = 1.28e-13`, `sub200 = 279.39`).
  - `00003` `theta'` (`d5_00003_lbfgs_thetap.json`, `3,829` `y ≥ 0`): **`λ_max = 399.63139838`** (`diff = 1.59e-12`, `sym_err = 1.14e-13`).
  - `00002` `theta` (`d5_00002_lbfgs_theta_s3.json`): **`λ_max = 399.91624071`** (`diff = 2.73e-12`, `sym_err = 7.58e-14`, `sub200 = 322.91`).
  - `00002` `theta'` (`d5_00002_lbfgs_thetap_s3.json`, `4,613` `y ≥ 0`): **`λ_max = 399.91346124`** (`diff = 1.59e-12`, `sym_err = 8.53e-14`).
- **Full-dense `np.linalg.eigvalsh(M)` checks on `C_5^5` (zero symmetry reduction):**
  - `00002` (`|V| = 2,720`, exact strong product `(C_5^4 \ N[0]) ⊠ C_5`, exact `24√5 = 53.66563146`): `theta` **`53.66675656`** (`diff = 7.46e-13`), `theta'` **`53.67675559`** (`diff = 1.63e-13`).
  - `22222` (`|V| = 2,640`, exact `25√5 - 2 = 53.90169944`): `theta` **`53.90279773`** (`diff = 1.92e-13`), `theta'` **`53.91538062`** (`diff = 1.28e-13`).

### 3.3 `alpha_d6_anew_4layer` (`PASS`, `0.876 s`)
- **`E2_01` bug in read-only `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156`:** Confirmed missing `(a, b) ↔ (b, a)` symmetrization directly from source. On a freshly constructed valid `0`-edge `(0,0,0,0,5,0,10)` `15`-IS of `C_7^3`, `E2_01_orig` gives error **`1.09e-2`** while `E2_01_sym` gives **`0.0`** (and `0.0` on `seed_C7_d3_M33.txt`). All `7/7` saved entries in `e2_01_sym_bug_fix.per_witness_audit` pass `e01_sym_err <= 1e-14` and show `e01_orig_err > 1e-3`.
- **Exact `D_7` profile counts:** Independently confirmed **`k = 15: 3,276`** and **`k = 16: 4,116`**.
- **Residual blocks (all `10` required fields):** Verified on `t4_cond03.final`, `t4_cond03.best_strict_rig`, and `c12_a_pure_t3a0_e02` (`minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`, `rig_identity_err = 0.0`). Note: `t4_cond03.final` has `solver_status = "NumericalError"` (`RIG_UB = +0.101505`), while `best_strict_rig` (round 9) is `"AlmostSolved"` (`RIG_UB = +0.097062`), faithfully disclosed in the team's report.
- **`audit_t4_cond03.json`:** Confirmed `dp1_max_diff`, `dp2_max_diff`, `nosym_max_diff`, all `6` witness `map_err` & `max_viol` `<= 1e-12`, and `pool_v5_max_viol = -0.0 <= 0.0`.
- **Independent `t4_cond03` coordinate map on `seed_C7_d3_M33.txt` (`33`-IS, `0` edges):** Confirmed `p03_cnt = 0`, `p03 = 0.0` matching `n_2 / (6k)` with `diff = 0.0`.

### 3.4 `beta_asym_chain` (`PASS`, `1.913 s`)
- **Exact `HiGHS` MILP (zero time limit):** Confirmed **`α(H_8 ⊠ C̄_7) = 6 < 7 = α(C_7 ⊠ C̄_7)`**.
- **Disjoint-union co-homomorphism backtracking:** Independently verified **`P_6 ⊔ K_2 ≤ H̄_1` (`YES`)**, **`C_5 ⊔ K_2 ≤ H̄_1` (`YES`)**, **`C_5 ⊔ H_1 ≤ P_6 ⊔ C̄_7` (`YES`)**, and **`C_7 ⊔ K_2 ≤ H̄_1` (`NO`)**.
- **Exact algebraic law `|I| = 2K + a, h_D([a×5, b×2]) = K + (1/r_0 - 3)a` (`K = 2a + b`):** Verified via independent `CLARABEL` solves at `(19, 70), (27, 48), (30, 41), (34, 36)` (all `diff ≤ 4.84e-8`).
- **`C_7^4 ⊠ C̄_7` witnesses:** Verified `0` edges on **all `15/15`** `certified_unique_profiles`. Independent `CLARABEL` `h_D` checks match:
  - `|I| = 231` (`[27×5, 48×2]`): **`108.98870043`** (`diff = 2.64e-8`).
  - `|I| = 232` (`[30×5, 41×2]`): **`108.76522266`** (`diff = 1.27e-7`).
- **Rank-constrained Lovász umbrella dimension separation:** Independent multi-start SLSQP confirmed **`C_7` `r = 3` hits `3.31766721 (= ϑ(C_7))`**, **`H_8` `r = 3` stays `< ϑ(H_8)`** (`3.00000000` in our 12 random starts; team found `3.236074`), and **`H_8` `r = 4` hits `3.30169434 (= ϑ(H_8))`**.

---

## 4. Non-Blocking Observations

1. **`t4_cond03.final.solver_status`:** Round 10 terminated with `"NumericalError"` (`RIG_UB = +0.101505`); round 9 (`best_strict_rig`) is `"AlmostSolved"` (`RIG_UB = +0.097062`, `minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0`), accurately reported in `alpha_d6_anew_4layer/REPORT.md`.
2. **Audit note on `chunk8` `E2_01` bug:** Confirmed in read-only `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156`; `chunk8`–`chunk12` `k = 31` profile results that used `E2_01` should be re-audited with `E2_01_sym` in a future pass (read-only campaigns left untouched).
3. **`unique_lp_keys` minor note:** Our script used ordered pairs `(ct[i], ct[i+1])` for `dist_p` (`3,267` for `k=15`), whereas `alpha_d6_anew_4layer` canonicalizes unordered pairs under `D_7` reflection (`3,257`). Total `D_7`-canonical counts (`3,276` and `4,116`) match identically.
