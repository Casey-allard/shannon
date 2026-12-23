# Team `Gamma-Verifier` — Chunk 15 Independent Audit Report

- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/gamma_verifier/`
- **Deliverables:** [verify_chunk15.py](verify_chunk15.py) · [gamma_chunk15_report.json](gamma_chunk15_report.json) · [REPORT.md](REPORT.md)
- **Overall Verdict:** **`OVERALL: PASS`** (all 4 teams pass hygiene, isolated `--verify-only`, and independent zero-shared-code mathematical checks; 2 minor non-blocking prose/label typos flagged in `beta_f1c_generator` below — underlying theorem holds).
- **Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (`0` warnings, `0` shared imports from any team directory).

---

## 1. Hygiene & Isolation Audit (`PASS`, `5.258 s`)

- **Files scanned under `chunk15/` (4 teams):** `10` `.py` files, `66` `.json` files.
- **Stray artifacts:** `0` `__pycache__`, `0` `.pyc`/`.dylib`/`.so`/`.o`/`.a`/`.exe`/`.c`/`.npz`/`.npy`/`.log`/`.stdout`, `0` iCloud `* 2.*`–`* 9.*` conflict files, `0` ELF/Mach-O binaries.
- **Strict RFC 8259 JSON:** `66 / 66` pass (`0` `NaN`/`Infinity`).
- **`py_compile -B -W error` (to temp dir):** `10 / 10` pass (`0` errors, `0` warnings).
- **AST audit:** `0` `time_limit` hits, `0` `allow_nan=True` hits, `0` `subprocess`/`ctypes`/compiler invocations.
- **Git isolation:** `0` modified/deleted entries inside `chunk1/`–`chunk14/`, `research/campaigns.json`, `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`. *(Pre-existing unrelated entries noted separately in JSON: `3` untracked `.dylib` files in `chunk11/`–`chunk12/` and `28` unrelated concurrent repo entries.)*

---

## 2. Isolated `--verify-only` Runs (`PASS` — all 4 `rc=0`, `0` warnings)

| Team | `rc` | Warnings | SHA-256 unchanged | Expected hash match | Runtime |
|---|---:|---:|---|---|---:|
| `beta_f1c_generator` | `0` | `0` | `YES` (`d1a443b3…dc1620`) | n/a | fast |
| `beta_asym_paradigm` | `0` | `0` | `YES` (`0b41dde5…e309`) | **`YES`** | fast |
| `alpha_global_entropy_fourier` | `0` | `0` | `YES` (`4f9d398f…efeb1`) | n/a | `6.623 s` |
| `alpha_averaged_schrijver` | `0` | `0` | `YES` (`80cec2c7…d88ad`) | **`YES`** | `92.8 s` |

---

## 3. Zero-Shared-Code Independent Mathematical Spot-Checks (`PASS`, `12.646 s` total)

### `beta_f1c_generator` (`PASS`, `1.155 s`)
- **`D_∞(C_5)^2 ⊄ STAB°(C_5^2)` at `r_0 = 0.30`:** Exact `α(C_5) = 2`, `α(C_7 ⊠ C_5) = 7`, `r_0 ϑ(C_7) = 0.995300 < 1`, `t* = 0.449325`, `k = 0` LHS `0.898651 ≤ 1`, `k = 1` LHS `0.943583 ≤ 1`, and **`5(t*)^2 = 1.0094663587 > 1`**.
- **Generator 1 Axiom Set I infeasibility:** `α(C_7 ⊠ C̄_7) = 7`, `ϑ(C_7) = 3.3176672074`, `ϑ(C̄_7) = 2.1099162642`, `B_{C̄_7, C_7} = 3.3176672073`, `B_{C_7, C̄_7} = 2.1099162663`, diagonal IS `{(v,v)}` gives `r_0 m^T y* = 1.0180513431 > 1`.
- **Generator 2 universal strict-closure obstruction:** Theorem **`TRUE`**, with **true** functional `w = (1/ϑ(C̄_7)) 1_7 ⊗ e_0 = (ϑ(C_7)/7) 1_7 ⊗ e_0` giving `max_{TH(overline{C_7 ⊠ C̄_7})} w^T y = 1.0000000004`, `w^T ((1/7)1_49) = 0.473952 < 1`, `w^T (r_0 1_7 ⊗ e_0) = 1.0180513431 > 1`.
- **Generator 3:** `dist_2(r_0 1_7, TH(C̄_7)) = 0.0143954613`, `min c_out = 1.0180513431`, `10 r_0^2 = 0.9416157674 < 1`.

### `beta_asym_paradigm` (`PASS`, `0.025 s`)
- **`T_2` exact functoriality failure on `C_5^2`:** `|T_2(C_5)| = 25`, `|T_2(C_5)^{⊗2}| = 625 < 1,025 = |T_2(C_5^2)|`; explicit extra triple `(0, 1, 9) ∈ T_2(C_5^2) \ T_2(C_5)^{⊗2}`.
- **`T_VC(C_7)` collapse:** `P(u, u, {u, u+1 mod 7}) = 1/7` gives all 3 marginals uniform on `7` items (`H_2 = log_2 7 = 2.8073549221`), matching `|V| = |max_cliques(C_7)| = 7` ⇒ `ρ_θ(T_VC(C_7)) = 7` identically for all `θ ∈ Δ_2`.
- **`C_7` `d = 5` Lovász umbrella divergences (`CLARABEL` + exact analytic check):** `exp(min D_0^{Petz}) = 3.3176672074`, `exp(min D_1) = 4.60728060` (`analytic = 4.60728057`), `exp(min D_∞) = 4.78856914` (`dual = 4.78856915`), pure-state duality `|D̃_2 - D_{1.5}^{Petz}| = 0.0` (`max` over all 7 states `4.44e-16`).

### `alpha_global_entropy_fourier` (`PASS`, `0.443 s`)
- **Zero conflicts:** `C5_d4_lin`, `C5_d4_kf` (`M = 25`), `C7_d5_M367` (`367`), `C7_d6_M1118` (`1,118`), `C7_d7_M3686` (`3,686`) — all `0` conflicts.
- **Optimal-face fields `f_Q, f_P0, f_M, f_Z` on `C_5^4`:** `max |f - 1| ≤ 4.44e-16` (linear) and `≤ 1.11e-15` (keyed-flat).
- **Test 2 enlarged-body no-go:** exact MILP confirms `max |B| = 2^d` for `(n, d) ∈ {4,5,7} × {1,2}`. Half-cube disjointness confirmed (`0` collisions) on `C7_d5_M367` (`|H| = 11,744`, `|R| = 5,063`) and `C7_d7_M3686` (`|H| = 471,808`, `|R| = 351,735`).
- **Test 3:** semigroup `|L_2(0.5)^2 - S_{0.25}| = 2.17e-19` on `C7_d5_M367`; `H = 1` slice degree identically `0` on `C5_d4_kf`.

### `alpha_averaged_schrijver` (`PASS`, `11.023 s`)
- **Exact `B_d` non-adjacent pair orbits (`C_7^d`):** `d=2: 7` (`40`), `d=3: 16` (`316`), `d=4: 30` (`2,320`).
- **`C_5^4` keyed-flat:** `300` 2-subsets partition into `6` `B_4` orbits (`60, 40, 40, 40, 80, 40`); explicit `23`-IS in `H_{(0,1,2,2)}` verified (`0` conflicts); full `469 × 469` matrix eigenvalue `λ_max = 23.005326729421547` (`diff = 7.11e-15`).
- **Full dense `m × m` matrix verification of `C_7^4` raw dual witnesses (`sym_err = 0.0`, `diag_err = 0.0`, `min_ne = 1.0`, `min_y_raw = 0.0`):**
  - `(0,0,0,3)` (`2239 × 2239`): `λ_max = 118.66495899834139` (`diff = 1.14e-13`, margin `-0.487234` vs `ϑ^4 - 2`).
  - `(2,2,2,3)` (`2239 × 2239`): `λ_max = 119.14964112667528` (`diff = 1.99e-13`, margin `-0.002552` vs `ϑ^4 - 2`).
  - `(0,1,1,2)` (`2251 × 2251`): `λ_max = 119.13723126161089` (`diff = 1.14e-13`, margin `-0.014962` vs `ϑ^4 - 2`).
- **Independent `Z_7^d` Fourier optimal-face LP fixed points (`max_witness_json_mismatch = 0.0` for all `d = 2, 3, 4`):**
  - `d = 2`: `M*(2) = 10.3048198921` (`diff = 1.08e-7`).
  - `d = 3`: `M*(3) = 36.0140988035` (`diff = 1.97e-7`).
  - `d = 4`: `M*(4) = 121.1332782647 < 121.1521932086` (rigorously confirms `α(C_7^4) ≤ 121`).

---

## 4. Non-Blocking Defects Flagged

1. **`beta_f1c_generator` — minor formula-label typo (`script.py` L1846–1856, `results.json`, `REPORT.md`):** Wrote `w = (1/ϑ(C_7)) 1_7 ⊗ e_0` and `val_on_ray_1_over_7 = 1/ϑ(C_7) = 0.301417`, whereas the true separating functional on `TH(overline{C_7 ⊠ C̄_7})` is `w = (1/ϑ(C̄_7)) 1_7 ⊗ e_0 = (ϑ(C_7)/7) 1_7 ⊗ e_0` (which gives `max_TH = 1.0`, `ray = 0.473952 < 1`, `corner = r_0 ϑ(C_7) = 1.018051 > 1`). The literal written vector evaluates to `(0.635964, 0.301417, 0.647444)`. **Underlying theorem is TRUE.**
2. **`beta_f1c_generator` — minor prose typo (`script.py` L1900/1903, `results.json` `part_b_gen2_pnorm.verdict`):** Verdict string writes Spec A fails for `p=1..3/2` and Spec C passes weak `STAB°` for `p >= 2`; the actual JSON data and `REPORT.md` table correctly show Spec A survives at `p=1` (`0.9206`) and fails for `p >= 4/3`, and Spec C passes weak `STAB°` for `p <= 2` and fails for `p >= 3`.
