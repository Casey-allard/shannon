# Chunk 20 Synthesis — Plotkin / Elias–Bassalygo Delsarte, `𝔽_7` `C̄_7^{*2}` 3-Orbit Sweep & `G_27` Prime Spectrum (Verified)

- **Date:** 2026-12-23
- **Campaign:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`
- **Independent Audit:** `gamma_verifier/verify_chunk20.py` (`Gamma-Chunk20-Lightweight-SingleThread`) — **`OVERALL: PASS`** (`failed_sections: []`, `elapsed_s: 1.066`, `0` warnings under `-W error`, `0` stray files, `0` isolation violations, zero shared code, both `--verify-only` SHA-256 digests unchanged).
- **Host-Safety Mode:** Strictly sequential, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1`, `CUDA_VISIBLE_DEVICES=""`), zero multiprocessing, zero dense `N > 500` `float64` matrices (`< 35 MB` peak RAM).
- **Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954` (`d=700` LB vs. `ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7))`).

---

## 1. Verified Team Outcomes & SHA-256 Receipts

| Team Folder | Program | Verdict | Key Verified Findings | `results.json` SHA-256 |
|---|---|---|---|---|
| `alpha_near_max_dH_ball/` | Alpha | `opt_face_hits_plotkin = True`, `any_C7_EB_beats_vartheta = False` | `2.637 s`, `< 35 MB` RAM. **Part A (`11` real codes):** all 5 optimal `C_5` codes (linear + quad/cubic/asym keyed-flat) hit `E_1(I) = 0.000000` exact (Plotkin ceiling); real `C_7^{2..7}` codes have `E_1(I) = 0.120000, 0.034894, 0.002229, 0.001461, 0.009859, 0.030663` (`36×–760×` below `s_1^{⊗d}`'s `1.1099`), pushing `E[d_H]/d → 6/7`. **Part B (Lovász optimal face):** `max E[d_H]/d` hits the exact Plotkin uniform-marginal ceiling for **all `d = 2..10`** (`min` hits `0.7684 → 0.6986 = (ϑ-1)/ϑ`). **Part C (bounded-diameter Elias–Bassalygo LP):** `s_crit/d = 1.0000` for all `d = 2..10`; `EB(d, w)/ϑ^d` diverges `5.4414` (`d=3, w=1`) → `85.6130` (`d=10, w=4`). | `064ebf25ad7a24bce7d89036f0239123864aa29237a0de9d87ee16d4ecf1b64b` |
| `beta_f7_noncirculant_or2/` | Beta | `any_F7_or2_below_9 = False`, `any_G27_prime_below_7 = False` | `2.229 s`, `< 35 MB` RAM. **Part A:** field-independent proofs & witness checks for `minrk_𝔽(C_7) = 4` and `minrk_𝔽(C̄_7) = 3` across `p ∈ {2,3,5,7,11,13}`; unique `𝔽_7` rank-3 symmetric circulant `[1,0,4,6,6,4,0]` on `C̄_7`. **Part B (`C̄_7^{*2}`, `49×49`):** exact 3-orbit sweeps (`p^3` triples) give min rank `49 (p=2)`, `36 (p=3)`, `36 (p=5)`, `25 (p=7, [0,2,1])`; Kronecker square `M_{C̄_7}^* ⊗ M_{C̄_7}^*` hits exact rank **`9`** over `𝔽_7` with `0` non-edge violations, and all `168` single/pair fine-orbit perturbations stay `≥ 9`. **Part C (`p ∈ {2..23}`):** `G_27 = SRG(27,10,1,5)` eigenvalue `1+10c` explains `p=11, c=1 → rank 26` (`1+10 ≡ 0 mod 11`), while `I - G_27` gives exact `rank = 7` for all 9 primes (`never < 7`). Bonus resonance: **`𝔽_13` (`13 ≡ -1 mod 7`, splitting `ℚ(cos(2π/7))`) drops `I + c A(C̄_7)` to `4` and `I + c A(C_7)` to `5`!** | `9e6f472d392e444e65596ec6403a4d3cef1e85a14156390299e4acb9c1e07634` |

---

## 2. Independent Gamma-Verifier Receipt (`gamma_verifier/gamma_chunk20_report.json`)

- **Overall:** **`PASS`** (`failed_sections: []`, `elapsed_s: 1.066`, zero shared code).
- **Hygiene:** `3` `.py` files compiled into a `TemporaryDirectory` (zero `__pycache__`), `2` strict RFC 8259 `.json` files, `0` AST violations, `0` stray files, `0` tracked isolation violations.
- **Alpha independent checks:** `E_1` diffs `≤ 2.22e-16`, Plotkin residuals `≤ 1.11e-16` across `C_5^4_quad_kf`, `C_7^2_opt_10`, `C_7^3_M33`, `C_7^4_M108`; `eb_formula_ok: true`; `opt_face_ceiling_ok: true`.
- **Beta independent checks:** `kron_fits_or2: true`, `kron_rank_F7 = 9`, `F7_3orb_best_rank_ind = 25`, `g27_minus_eq_7_all_primes: true`, `g27_p11_plus = 26`.

---

## 3. Proposed Lightweight Single-Threaded Chunk 21 Next Wave

1. **`chunk21/alpha_weight2_and_oa_strength/`**: Chunk 20 proved `E_1(I) ≈ 0` (`0.0015` at `d=5`) on real `C_7^{4..7}` codes and `T = 1` OA strength sits on the Lovász optimal face (`d = 2..10`). Compute exact **weight-2 Fourier energy `E_2(I)`**, **weight-3 energy `E_3(I)`**, and exact `D_7 ≀ S_d` Delsarte compatibility of the observed `(E_1, E_2, E_3)` shell vector across all 6 staged `C_7^{2..7}` codes vs `C_5^4` (`lin` + `quad_kf` + `asym_kf`)!
2. **`chunk21/beta_f13_splitting_prime_audit/`**: Follow up Chunk 20's brand-new **`p ≡ ±1 (mod 7)` splitting-prime observation** (`𝔽_13` drops `I + c A(C̄_7)` to `4`, `I + c A(C_7)` to `5`!). Sweep exact `C_7`, `C̄_7`, `C_7^2`, `C̄_7^{*2}` (`49 × 49`), and `G_27` `𝔽_p` fits over splitting primes `p ∈ {13, 29, 41, 43}` (where `cos(2π/7) ∈ 𝔽_p`!), testing whether `B_*(C_7) mod 𝔭` over a prime ideal `𝔭 | p` produces a strictly lower `𝔽_p`-rank on `C_7^2` (`< 16`) or `C̄_7^{*2}` (`< 9`)!
3. **`chunk21/gamma_verifier/verify_chunk21.py`**: Independent single-threaded zero-shared-code verifier.
