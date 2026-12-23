# Chunk 16 Synthesis — Asymptotic Pivot Wave 2 (Verified)

- **Date:** 2026-12-23
- **Campaign:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`
- **Independent Audit:** `gamma_verifier/verify_chunk16.py` (`Gamma-Chunk16-Lightweight-SingleThread`) — **`OVERALL: PASS`** (`failed_sections: []`, `elapsed_s: 3.282`, `0` warnings, `0` stray files, `0` isolation violations, all `4/4` `--verify-only` SHA-256 digests unchanged).
- **Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954` (`d=700` LB vs. `ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7))`).

---

## 1. Verified Team Outcomes & SHA-256 Receipts

| Team Folder | Program | Verdict | Key Verified Findings | `results.json` SHA-256 |
|---|---|---|---|---|
| `beta_pdf_poly_cert/` | Beta | Exact hypothesis-failure proof | Direct port of `Arithmetic tensor geometry` (OpenAI Dec 9, 2026 PDF) fails: Appendix A (`Thm A.1`, `Lem A.2/A.4`, eq. `(A.7)`) broken by `C_5^4` keyed-flat (`r=3`, SVs `[√10, √10, √5]`, line-cut integral `6.228819` vs `4.643856`), `C_5^4` asym keyed-flat (`r=2 ≠ 1.8`, `disj_or_eq=False`), and `C_7^2` `opt_10` (`10 ∤ 49`, `r=5 ≠ 4.9`, row sizes `[1,2]`, integral `2.321928 < 2.807355`). Zero `w - g` gap across `ϑ, ϑ', ϑ^+, min‖M‖_op` on 12 graphs; `θ_2(C_5)=2.0<√5`; `minrk_{𝔽_2}(C_7)=4`; `rank_{𝔽_2}(I+G_27)=7`; `ℚ(cos(π/7))` Galois conjugates violate `Thm 16.4` (`B_*(C_7)` `[3.318, 5.159, 16.751]`, trace `-7.0`); Appendix B fails `K̄_2, K̄_3` (`exp(F)=1<m`) and is non-monotone (`H_1: 170.75 > H̄_1: 64.24`). | `f65c160fd213ba2d27884f9f6fff425fb184051d3f864da8d63cde59c270937d` |
| `beta_f1c_nonth_closure/` | Beta | `NO_FREE_LUNCH` | `STAB(Ḡ)` is self-closed across all `45/45` `P_9` pullbacks. Minimal closure `D_bare` (`+ r_0 1_7`) soundness ⇔ `∀k ≥ 0, α(C_7^k) ≤ r_0^{-k}`. Exact `HiGHS` MILPs: `α(C_7^2 ⊠ C_5) = 23` (`23 r_0^2 / √5 = 0.968538 < 1`), `α(C_7^2 ⊠ C̄_7) = 21`, `α(C_7 ⊠ C_5^2) = 15`, `α(C̄_7^4) ≥ 17`; `s_max = 1/(r_0 ϑ(C_7)) = 0.982269`. Full non-`TH` `D_S` (`+(1/√5)1_5, (1/9)1_81`) strictly excludes `y_t` (`I_8` LHS `0.960616 < 1`), fails disjoint-union gauge additivity (`0.008103` gap on `(C_7^2 \ N[0]) ⊔ {0}`), and soundness is tautologically equivalent to assuming `α(C_7^a ⊠ C_5^b ⊠ K_1^c) ≤ r_0^{-a} 5^{b/2} 9^c`. | `791f02ca2abf30b2b4fd61231e09865cd73d7fd99c3497dce70f2e6d9ac17906` |
| `alpha_omega_d_schrijver/` | Alpha | Complete `C_7^3` `k=3` atlas; relative gap decays `3.27×` along `k=d` | Complete `406/406` `Aut(C_7^3)` 3-IS orbit atlas (`5,242,755` unordered 3-ISs, `31,456,530` labeled; `406` witnesses in `witnesses_c7_d3_k3/`). Exact fixed point `M*^{(3)}(3) = 35.804357` (`-0.712927`, **`-1.9523%`**, `Δ_3/Δ_2 = 1.417×` vs `1.180×` at `d=2`, yet diagonal `(2,2): -6.38% → (3,3): -1.95%`). `16/16` linear + keyed-flat `C_5^4` `k=3,4` controls exact zero null (`max_abs_drop = 4.19e-13`). Dense `2,401×2,401` `C_7^4` Part B intentionally removed for host memory safety. | `d5380e810ae05f2eb784e3429ea35fe5d59c8f4f6c18d54eb9ac5eb5b26022c5` |
| `alpha_h1_slice_polygap/` | Alpha | `NO_LINEAR_FOURIER_GAP_ON_OPT_FACE` | Pure-orbit `C(d+r, d)` Fourier LP (`23.250 s`, `< 25 MB` RAM). Exact `C_5^d` proof: `H=1` pair forces `M ≤ 5^{d/2} + (2 - √5)`, so `deg_{H=1} = 0` identically on all optimal `C_5^d` codes. Real `C_7^d` `deg_{H=1}` means: `d=2: 1.200`, `d=3: 0.727`, `d=4: 0.500`, `d=5: 0.114441`, `d=6: 0.725`, `d=7: 0.766`. `G_d^{(1)} := C_7^d ∪ E_{H=1}` hits `1.000000 × ϑ(C_7)^d` exact for `d=4..12`; `G_d^{(1,3)}` hits `1.000000` for `d=2..12`; `G_d^{(≤2)}` grows at ratio `ϑ(C̄_7) = 2.109916` and hits `1.000000` for `d=6..10`. Lovász optimal-face `min deg_{H=1} = 0.000000` exact for `C_7^{4..6}`. | `680ccec22daacbec0426aef40d872b73dac67cb5d27098be55f7f379c2d58a8a` |

---

## 2. Gamma-Verifier Audit Fixes Applied Before Final Pass

1. `alpha_omega_d_schrijver/script.py`: patched witness lookup `tid_{tid:03d}.json` → `t{tid:03d}.json` with `assert wp.exists()` so all 10 sampled `C_7^3` witness files are strictly parsed.
2. `gamma_verifier/verify_chunk16.py`: updated `c10` to match the exact optimal size-10 `C_7^2` code stored in `beta_pdf_poly_cert/results.json` (`rank = 5`, `(A.7)` prediction `4.9`). (The alternate valid size-10 code originally listed in the verifier gives `rank = 6`, an even larger `(A.7)` failure.)
3. Removed `__pycache__/` directories left inside `alpha_h1_slice_polygap/` and `alpha_omega_d_schrijver/`.
4. Re-ran `gamma_verifier/verify_chunk16.py` single-threaded → `OVERALL: PASS | failed=[] | elapsed=3.282s` (`gamma_verifier/gamma_chunk16_report.json`).

---

## 3. Why Direct Appendix A Fails — And What Carries Forward

Direct `Theorem A.1` fails as a $\Theta(C_7)$ upper bound because:
1. It measures cross-cut entanglement `r_{T_C}(S) = |π_S C||π_{S^c} C| / |C|`, not `log |C|` (non-monotone: keyed-flat `C_5^4` inflates `4.644 → 6.229`, while `C_7^2` `opt_10` drops `2.807 → 2.322`).
2. It requires abelian subgroup closure `C - C ⊆ C`, broken by `C_7^d` (`10 ∤ 49`, `α(C_7^3) = 33 < 49`) and keyed-flat `C_5^4`.
3. It acts on Euclidean flats rather than the graph strong-product semiring `(G, ⊔, ⊠)`.

Two **genuinely new generalizations** of Appendix A carry forward directly into Chunk 17:
- **Alpha (non-subgroup entropy all-cuts integral):** Replace `log_2 r_{T_C}(S)` by $f(S) = H(X_S)$ for $X \sim \mathrm{Unif}(I)$ — always polymatroidal/submodular without subgroup closure, computable directly from coordinate marginals via hash/bitpacked counting.
- **Beta (graph-to-modular-tensor functor):** Construct $G \mapsto T_G$ for `Theorem 1.1` / `Theorem 8.1` using lightweight bitwise / ternary popcount / XOR / `uint8` `ℤ/256ℤ` modular arithmetic (zero dense `float64` matmuls).

---

## 4. Mandatory Host-Safety Discipline (Enforced Going Forward)

Two earlier host restarts occurred when parallel Chunk 16 Alpha subagents ran uncapped dense `2,401 × 2,401` `float64` matrix ops. Every Chunk 17+ run strictly enforces:
1. Env prefix on every command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`.
2. **Sequential execution** (1 step / 1 subagent at a time; never parallel heavy jobs).
3. **Zero multiprocessing** (`Pool`, `ProcessPoolExecutor`) and **zero dense `N × N` `float64` matrices for `N > 500`**.
4. Pure-orbit bases, hash sets, `uint8` packed coordinates, and bitwise/ternary popcount/`ℤ/256ℤ` arithmetic (`< 100 MB` RAM target).

---

## 5. Proposed Lightweight Single-Threaded Chunk 17 Plan

1. **`chunk17/alpha_entropy_allcuts/`** (Alpha, `< 50 MB` RAM, single-threaded):
   - Compute exact coordinate-marginal Shannon-entropy all-cuts functional $f(S) = H(X_S)$ (always submodular, no subgroup closure) + mutual-information/Shearer gap vs `log |I|` and `H=1` conflict-cut deficit on `C_5^{2,4}` (linear + keyed-flat + asym keyed-flat), `C_7^{2..7}` staged optimal/record codes (`10, 33, 108, 367, 1118, 3686`), and random/greedy subcodes — testing whether a *non-subgroup* `Theorem A.1`-style cut integral gives a non-decaying separation as `d` grows.
2. **`chunk17/beta_mod256_tensor_functor/`** (Beta, `< 50 MB` RAM, single-threaded):
   - Build and Gate-test candidate graph-to-tensor functors $G \mapsto T_G$ over `ℤ/256ℤ` (`uint8`) / `𝔽_2` / `𝔽_3` (ternary bitwise popcount / XOR representations of `E`, `Ē`, `Δ`, and `B_G`) probing `Theorem 1.1` / `Theorem 8.1` modular-congruence rank and `α + β < 1` bounds on `{K̄_2, K̄_3, C_5, C_5^2, C_7, C_7^2, C̄_7, H_8, H_1, H̄_1, G_27}`.
3. **`chunk17/gamma_verifier/verify_chunk17.py`** (Gamma, single-threaded, zero shared code):
   - Independent audit of Chunk 17 hygiene, `--verify-only` SHA-256 invariance, and recomputed spot checks.
