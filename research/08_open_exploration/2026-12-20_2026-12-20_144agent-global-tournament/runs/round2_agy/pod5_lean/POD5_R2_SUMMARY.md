# Pod 5 (`pod5_lean`) Round-2 AGY Summary

**Lead:** `r2_p5_lead`  
**Audit Timestamp (UTC):** `2026-12-21T05:53:51.316380+00:00`  
**Toolchain:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)` (`/opt/homebrew/bin/lean`, pure `Init`-only, zero external/Mathlib imports)  
**Auditor:** [`r2_p5_w22/audit_lean_r2.py`](r2_p5_w22/audit_lean_r2.py) `--self-test` (`9/9` negative controls passed), outputs in [`r2_p5_lead/audit_lean_r2_output.json`](r2_p5_lead/audit_lean_r2_output.json) and [`r2_p5_lead/audit_lean_r2_log.txt`](r2_p5_lead/audit_lean_r2_log.txt).  
**Pod Roster:** `23/23` workers (`r2_p5_w01`–`r2_p5_w23`) + `r2_p5_lead` (`24` seats total). All `23` worker submissions report `is_candidate: false`, `gate_passed: false` (`0` `manifest.json` files in `pod5_lean/`).

---

## 1. Headline Audit Counts (`runs/round2_agy/pod5_lean/staging/`)

| Metric | Value |
|---|---|
| Staging `.lean` modules (non-`.lean` entries: `0`, R1 filename overlaps: `0`) | **21** (`32,816` lines, `1,543,810` bytes) |
| **Strict zero-warning `audit_lean_r2.py` result** (`exit_code = 1`) | **19 / 21 PASS**, **2 / 21 FAIL** (warnings only) |
| **Compilation (`rc = 0`, `errors = 0`) & `.olean` kernel soundness (`ok = True`)** | **21 / 21** (`0` errors) |
| Total compiler warnings | **14** (`Bucket31S4Gauge.lean`: `13`; `Bucket34NeutralFlips.lean`: `1`) |
| Forbidden source token hits / flagged `set_option` / external (non-`Init`) deps | **0 / 0 / 0** |
| `#print axioms` diagnostics checked / non-standard | **429 / 0** |
| Exhaustive `.olean` constants audited (`trustLevel := 0`) | **8,750** (`5,324` theorems, `3,087` defs, `89` compiler `._unsafe_rec`) |
| Custom `axiom` / `opaque` / user `unsafe` / user `partial` / `@[extern]` / thm unsafe deps | **0 / 0 / 0 / 0 / 0 / 0** |
| Non-`Init` imports / non-standard `.olean` axioms | **0 / 0** |
| Global axiom union | `['Classical.choice', 'Quot.sound', 'propext']` |
| Negative-control self-test (`--self-test`) | **9 / 9 PASS** |
| Compile time / batched `.olean` kernel audit time | `99.423s` / `14.836s` |
| Stray `__pycache__` / `.olean` / `.pyc` / `.so` / `.o` in `pod5_lean/` | **0** |

### Why 2 / 21 Failed the Strict Audit (Both Kernel-Clean, Zero Errors)

Both failing files compiled with `rc = 0`, `errors = 0`, `forbidden_hits = 0`, `non_init_deps = 0`, `olean ok = True`, and `non_std_axioms = 0`:

1. **`Bucket31S4Gauge.lean`** (`r2_p5_w15`, `sha256=71a642bdda15`): `0` errors, **`13` warnings**, `12` `#print axioms` (`0` non-std), `679` `.olean` constants (`368` theorems, `268` defs):
   - 12 unused `simp` argument warnings at lines `556, 582, 584, 597, 1684, 2173, 2174, 2175, 2177, 2180, 2280, 2298`.
   - 1 unused variable warning (`r`) at line `1339`.
2. **`Bucket34NeutralFlips.lean`** (`r2_p5_w17`, `sha256=42752c1a0cc5`): `0` errors, **`1` warning**, `23` `#print axioms` (`0` non-std), `899` `.olean` constants (`576` theorems, `320` defs):
   - 1 unused `simp` argument warning (`h`) at line `567:8`.

*(Progression vs. earlier worker snapshots: `r2_p5_w23` at `05:33:55Z` saw `Bucket34` with `79` errors and `Bucket35` with `47` errors; `r2_p5_w22` at `05:47:08Z` saw `18/21` strict pass with `Bucket34` at `56` errors / `14` non-std `#print axioms` and `Bucket35` at `2` errors / `2` non-std; after `r2_p5_w17` and `r2_p5_w18` finished, this fresh audit records **`0` errors and `0` non-standard axioms across all `21/21` modules**, with `Bucket35ConstR.lean` now strictly passing `0` errors / `0` warnings and `Bucket34NeutralFlips.lean` down to `1` unused-`simp` warning.)*

---

## 2. Complete Module-by-Module Audit Table

| File (`staging/`) | Owner | Audit | Lines | Bytes | SHA-256 (12) | Err | Warn | `#print` | `.olean` const / thm / def / urec | Axioms | Time |
|---|---|---|---:|---:|---|---:|---:|---:|---|---|---:|
| `AlphaC13Sq39.lean` | `r2_p5_w04` | **PASS** | 1,307 | 56,771 | `98ef68354002` | 0 | 0 | 14 | 240 / 134 / 97 / 3 | `C, Q, p` | 6.95s |
| `AlphaC9Sq18.lean` | `r2_p5_w03` | **PASS** | 839 | 38,412 | `60e9e7c266e9` | 0 | 0 | 27 | 212 / 122 / 84 / 2 | `C, Q, p` | 2.31s |
| `BaseV8.lean` | `r2_p5_w01` | **PASS** | 1,262 | 50,117 | `6e3cfb542c45` | 0 | 0 | 0* | 486 / 202 / 272 / 10 | `C, Q, p` | 1.82s |
| `Bucket29Gamma2.lean` | `r2_p5_w13` | **PASS** | 2,756 | 138,751 | `d0d7db3c5bde` | 0 | 0 | 0* | 520 / 332 / 146 / 3 | `C, Q, p` | 3.25s |
| `Bucket30DiagSlice.lean` | `r2_p5_w14` | **PASS** | 2,370 | 112,569 | `1b77345e38db` | 0 | 0 | 17 | 455 / 247 / 153 / 2 | `C, Q, p` | 2.37s |
| `Bucket31S4Gauge.lean` | `r2_p5_w15` | **FAIL (warn)** | 2,784 | 154,102 | `71a642bdda15` | 0 | **13** | 12 | 679 / 368 / 268 / 3 | `C, Q, p` | 16.61s |
| `Bucket33Pinching.lean` | `r2_p5_w16` | **PASS** | 1,983 | 78,267 | `4aa8bc431fdc` | 0 | 0 | 36 | 434 / 278 / 141 / 7 | `C, Q, p` | 1.85s |
| `Bucket34NeutralFlips.lean` | `r2_p5_w17` | **FAIL (warn)** | 2,919 | 150,576 | `42752c1a0cc5` | 0 | **1** | 23 | 899 / 576 / 320 / 31 | `C, Q, p` | 11.65s |
| `Bucket35ConstR.lean` | `r2_p5_w18` | **PASS** | 1,811 | 93,607 | `1dab3a1959a4` | 0 | 0 | 43 | 461 / 294 / 158 / 12 | `C, Q, p` | 2.47s |
| `Bucket36PolarRecip.lean` | `r2_p5_w19` | **PASS** | 1,026 | 44,188 | `7dc23c6998b9` | 0 | 0 | 35 | 277 / 157 / 105 / 2 | `C, Q, p` | 1.09s |
| `Cbar9CoHom.lean` | `r2_p5_w10` | **PASS** | 1,631 | 74,258 | `2f48dfd77775` | 0 | 0 | 42 | 436 / 340 / 90 / 0 | `C, Q, p` | 4.17s |
| `HaemersCbar7Exact.lean` | `r2_p5_w07` | **PASS** | 1,848 | 85,278 | `814adb76aeb2` | 0 | 0 | 15 | 464 / 285 / 159 / 4 | `C, Q, p` | 4.10s |
| `P6EquivKbar3.lean` | `r2_p5_w02` | **PASS** | 914 | 41,787 | `8490e9ede82d` | 0 | 0 | 15 | 205 / 120 / 76 / 1 | `C, Q, p` | 6.32s |
| `Paley17SRG.lean` | `r2_p5_w09` | **PASS** | 725 | 29,133 | `540142adbf56` | 0 | 0 | 18 | 171 / 138 / 33 / 1 | `C, Q, p` | 1.68s |
| `PetbarPinch.lean` | `r2_p5_w06` | **PASS** | 1,542 | 77,863 | `bf0745f4abed` | 0 | 0 | 0* | 443 / 265 / 169 / 2 | `Q, p` | 10.18s |
| `RefuteP2W22.lean` | `r2_p5_w12` | **PASS** | 1,321 | 61,944 | `d642a920acca` | 0 | 0 | 25 | 354 / 209 / 136 / 0 | `Q, p` | 7.62s |
| `RefutePod1c.lean` | `r2_p5_w08` | **PASS** | 1,230 | 58,244 | `273f4b8e7e99` | 0 | 0 | 19 | 372 / 231 / 132 / 1 | `C, Q, p` | 2.82s |
| `SmallPosetCoHom.lean` | `r2_p5_w11` | **PASS** | 1,002 | 42,755 | `14054b958b58` | 0 | 0 | 29 | 373 / 203 / 155 / 1 | `C, Q, p` | 1.12s |
| `Species1V8Verifier.lean` | `r2_p5_w21` | **PASS** | 1,014 | 42,012 | `b8f6e86689af` | 0 | 0 | 14 | 348 / 200 / 134 / 1 | `C, Q, p` | 0.76s |
| `Species2V8Verifier.lean` | `r2_p5_w20` | **PASS** | 1,209 | 54,574 | `4f9914e59c6d` | 0 | 0 | 24 | 405 / 214 / 161 / 1 | `C, Q, p` | 3.50s |
| `VarthetaIrrational.lean` | `r2_p5_w05` | **PASS** | 1,323 | 58,602 | `bf67b188f62e` | 0 | 0 | 21 | 516 / 409 / 98 / 2 | `C, Q, p` | 6.78s |
| **Total (21 modules)** | `w01`–`w21` | **19/21** | **32,816** | **1,543,810** | — | **0** | **14** | **429** | **8,750 / 5,324 / 3,087 / 89** | `C, Q, p` | **99.423s** |

Axiom legend: `C = Classical.choice`, `Q = Quot.sound`, `p = propext`.  
\* `BaseV8.lean`, `Bucket29Gamma2.lean`, and `PetbarPinch.lean` omit in-file `#print axioms`; all `1,449` of their `.olean` constants (`799` theorems) were exhaustively audited via `importModules` (`trustLevel := 0`) with zero non-standard axioms.  
Notes: `r2_p5_w04/AlphaC13Sq39.lean` is a byte-for-byte identical copy of `staging/AlphaC13Sq39.lean` (`sha256=98ef68354002...`, `56,771` B). Zero top-level namespace collisions and zero code references to `ShannonC7` across all 21 files.

---

## 3. Root `ShannonC7/` Zero-Modification Verification (Read-Only, Zero `git`)

Verified independently by [`r2_p5_lead/script.py`](r2_p5_lead/script.py) (output in [`r2_p5_lead/output.json`](r2_p5_lead/output.json)):

- **Root file inventory:** `74` files (`59` core `.lean` + `15` `ShannonC7/Tests/*.lean`, `0` non-`.lean`, `34,367,782` bytes). Root `ShannonC7.lean` absent (`false`).
- **Round-1 mirror comparison:** **`59 / 59`** core `.lean` files match `runs/round1/pod5_lean/staging/ShannonC7/` byte-for-byte (SHA-256, `0` mismatches, `0` missing, `0` extra non-test files).
- **Timestamps:** **`0 / 74`** files modified at or after `2026-12-20T00:00:00Z` (all `74` files have UTC mtime `2026-12-14T21:16:50Z`).
- **Manifest integrity:** Canonical 74-file manifest SHA-256 = `c75f221396a06462a731dd72cfcee494a350e5208bec7eb1b15606ab16bcd398` (matches `r2_p5_w23` `74/74` per-file SHA-256 + byte-size).

---

## 4. Epistemic Classification (No Corridor Move)

- **Proved (Lean 4.32.2, pure `Init`-only, strict zero-warning — 19 modules):**
  - *Core library & Gate v8 verifiers:* `BaseV8` (13 co-hom witnesses, Gate v8 graphs, `ExactRat`), `SmallPosetCoHom` (`P_3<=Kbar_2`, `C_4<=Kbar_2`, `P_6<=Kbar_3<=C_7`, exact `alpha`), `Cbar9CoHom` (`K_2<=Cbar_9<=Cbar_7`, `C_7<=C_9`, `C_7<=Pet`, `C_9*Cbar_9>=9`, `Pet*Petbar>=10`), `Paley17SRG` (`SRG(17,8,3,4)`, `omega=alpha=3`), `Species1V8Verifier` (5 pass / 20 fail `decide` tests, `C_5@sqrt(5)` control, `vartheta^d` floors `d=1..7`), `Species2V8Verifier` (19 keys, 37 exact rational predicates).
  - *Exact witnesses & refutations:* `P6EquivKbar3` (`P_6 <=> Kbar_3`, kills `P2-W22` & `p2_w11`), `RefuteP2W22` (rank-4 SOS uniqueness `q(P_6)=61/201`, `phi(P_6)=201/61 > 3`, zero `Classical.choice`), `RefutePod1c` (`Cbar_7 ⊔ K_1` refutation: `c*q > 1`, `1.01802611895 > 1`, exact `7x7` `LDL^T` PSD cert), `AlphaC9Sq18` (`alpha(C_9^2)>=18`, kills `T016` & `T004`), `AlphaC13Sq39` (`alpha(C_13^2)>=39`, `theta(C_13)<=129/20`, kills `T097`), `VarthetaIrrational` (irrationality of `vartheta(C_7)^d` in `Z[rho]` for all `d>=1`, disqualifies `P3-W23` literal `|I|=vartheta^d`), `PetbarPinch` (`1+sqrt(5)` bracket `< 3.258840`, zero `Classical.choice`), `HaemersCbar7Exact` (10-row `H_f^F(Cbar_7)=7/3` over every cancellative ordered additive monoid).
  - *Closed-bucket grounding theorems:* `Bucket29Gamma2` (`M_k`-amplified Schur, Paulsen `2x2`, `gamma_2`-gap collapse to `vartheta`), `Bucket30DiagSlice` (diagonal-slice Haemers embedding, `H_f^F(C_7)>=7/2` all char), `Bucket33Pinching` (`alpha(I_n)<=alpha(A)` sign-flip pinching), `Bucket35ConstR` (all-`d` constant-`r` feasibility on fractional `P_d(vartheta)` with `4*vartheta/7 < 2`), `Bucket36PolarRecip` (polar-paired reciprocal law + `F5` exact rational points).
- **Proved (Lean 4.32.2, kernel-clean `.olean`, warning-only strict fail — 2 modules):**
  - `Bucket31S4Gauge` (all 30 subgroups `H <= S_4`, universal rank-3 `Q8` witness; `13` unused-`simp`/var warnings, `0` errors).
  - `Bucket34NeutralFlips` (`N_0(d) = 5^d - 3^d`, `c_1..c_4` wrapping-girth blindness, `k=5` sharpness `53^d - 51^d`; `1` unused-`simp` warning, `0` errors).
- **Computer-assisted (exact arithmetic / audit infrastructure — 3 agents):** `r2_p5_w22` (`audit_lean_r2.py`), `r2_p5_w23` (`STAGING_R2_INDEX.md`), `r2_p5_lead` (`script.py` + `POD5_R2_SUMMARY.md`).
- **Numerical:** None.
- **Killed / Refuted (Pod 5 scope):** Pod 5 introduces **zero** candidate upper bounds on `Θ(C_7)` (`is_candidate: false`, `24/24`). The certified corridor remains `3.258840066218353 ≤ Θ(C_7) ≤ 3.3176672073940954`. Closed Buckets 1–37 and the 3 Round-2 exclusions remain closed.

## 5. Minor Follow-Up Cleanup (Optional)
- Remove 12 unused `simp` args + 1 unused var `r` in `staging/Bucket31S4Gauge.lean` and 1 unused `simp` arg `h` in `staging/Bucket34NeutralFlips.lean` to move `audit_lean_r2.py` from `19/21` strict to `21/21` strict (0 warnings).
- Optionally remove the duplicate `r2_p5_w04/AlphaC13Sq39.lean` if deduplicating outside `staging/`.
