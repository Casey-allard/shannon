# Chunk 18 Synthesis — Fixed-Radius Hamming-Fiber Theorem & `H_8`–`C_7`–`C̄_7` Vrana Seam / Log-Convex Corner Audit (Verified)

- **Date:** 2026-12-23
- **Campaign:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`
- **Independent Audit:** `gamma_verifier/verify_chunk18.py` (`Gamma-Chunk18-Lightweight-SingleThread`) — **`OVERALL: PASS`** (`failed_sections: []`, `elapsed_s: 1.511`, `0` warnings under `-W error`, `0` stray files, `0` isolation violations, zero shared code, both `--verify-only` SHA-256 digests unchanged).
- **Host-Safety Mode:** Strictly sequential, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1`, `CUDA_VISIBLE_DEVICES=""`), zero multiprocessing, zero dense `N > 500` `float64` matrices (`< 50 MB` peak RAM).
- **Corridor (unchanged):** `3.2588407547461085 ≤ Θ(C_7) ≤ 3.3176672073940954` (`d=700` LB vs. `ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7))`).

---

## 1. Verified Team Outcomes & SHA-256 Receipts

| Team Folder | Program | Verdict | Key Verified Findings | `results.json` SHA-256 |
|---|---|---|---|---|
| `alpha_fiber_zero_obstruction/` | Alpha | **Exact Fixed-Radius Theorem:** `lim α(G_d^{(≤r)})^{1/d} == Θ(C_7)` `∀ fixed r ≥ 1` | `9.608 s`, `< 50 MB` RAM. Proved `Δ_r(d) ≤ ∑_{j=1}^r C(d,j)(α(C_7^j)-1) = O_r(d^r)` (`Δ_1(d) ≤ 2d`), so greedy MIS/Turán retains `≥ \|I\| / (Δ_r(d)+1)` vertices with zero `H ≤ r` pairs — **any fiber-zero / minimum-Hamming-distance obstruction must act at linear radius `r(d) = Ω(d)`**. Exact max `H=1`-free cores extracted from all 6 staged `C_7^{2..7}` codes (`10→6`, `33→21`, `108→89`, `367→346` [`94.3%`, `3.2197/dim`], `1118→759`, `3686→2755`), all beating Turán floor `⌈M/(2d+1)⌉`. Exact `α(G_2^{(1)}) = 7`, exact `α(G_3^{(≤2)}) = 7`, exact sandwich `32 ≤ α(G_3^{(1)}) ≤ 33`, verified ILS LBs `G_4^{(1)} ≥ 100` (`3.1623/dim`) and `G_5^{(1)} ≥ 351` (`3.2290/dim`, `95.6%` of `367`). On `C_5^4`: out of `625` linear `[4,2]_5` codes, `88` are valid `25`-ISs, `88/88` are `H=1`-free, and **`0/88` are `[4,2,3]_5` MDS (`d_H ≥ 3`)**. | `c9b513d9e993a045ba99bd33b6f338e47f691f2a1202b03767d78e290513d373` |
| `beta_nonlinear_poly_corner/` | Beta | `any_candidate_passes_all_3_gates = False` | `0.279 s`, `< 50 MB` RAM, max `n = 27`. **Part A (17-graph Gate v8/v9 poset):** `128` verified co-homomorphism edges; **`H̄_8` is locked at exact `3.000000`** (`α = ϑ = χ̄_f = 3`); `ϑ(H_8) = 3.301694`, `ϑ(H_8)·ϑ(H̄_8) = 9.905083` (exact diagonal IS on `H_8 ⊠ H̄_8` = `8`); **unique (mod `D_7`) co-homomorphism `f: H̄_8 → C̄_7`** (`1` orbit!); `F_ϑ(H_8, p*(H_8)) = 1.723207` bits vs `F_ϑ(C_7, f_*(p*(H_8))) = 1.730068` bits (gap to `log_2 ϑ(C_7)`: **`0.000101` bits**). **Part B (non-linear/log-convex corners):** `C_{Mink,p}(STAB(Ḡ), TH(Ḡ))` is strictly `> ϑ(C_7)` for all `p > 0, λ ∈ [0, 1)`; Calderón `C_{geo,θ}(TH, STAB°)` fails Gate 2 on `C_5` and fails `⊗`-closure on `C_5^2` (`I_5` sum `(5/4)^θ > 1`); `C_{geo,θ}(TH, H_{𝔽_2})` provides a clean positive control beating `ϑ(G_27) = 9` (`√63 = 7.937254` at `θ = 0.5`) while giving `> ϑ(C_7)` on `C_7`; **Reverse-Hölder obstruction** proves `TH × B` can beat `ϑ(C_7)` iff `B` already beats `ϑ(C_7)`. | `c6a41f8d11b80918477171d82c4f082625412a5b0dff9a42cf50b1aee0ff299a` |

---

## 2. Independent Gamma-Verifier Receipt (`gamma_verifier/gamma_chunk18_report.json`)

- **Overall:** **`PASS`** (`failed_sections: []`, `elapsed_s: 1.511`, zero shared code).
- **Hygiene:** `3` `.py` files compiled into a `TemporaryDirectory` (zero `__pycache__`), `2` strict RFC 8259 `.json` files, `0` AST violations, `0` stray files, `0` tracked isolation violations.
- **Alpha independent checks:** `G_2^{(1)}=7`, `G_3^{(≤2)}=7`, `G_3^{(1)}≥32`, `G_4^{(1)}≥100`, `G_5^{(1)}≥351` all verified pairwise with `sp=0, h1=0`; independent pairwise `G_2^{(1)}` MILP `=7`; all Turán floors & `d ≤ 5` cores verified; independent `C_5^4` sweep confirmed `valid=88, mds=0`.
- **Beta independent checks:** all `f: H̄_8 → C̄_7` co-homomorphisms preserve `H̄_8` edges; `H_8 ⊠ H̄_8` diagonal IS size `8` verified; `c5sq_geo05_sum = 1.118033988749895 > 1`; `g27_geo05 = 7.937253933193772 < 9`; `mink_none_beat_vt = true`.

---

## 3. Plan Adjustments Caught During Execution

1. The initial un-symmetry-broken `304`-var `HiGHS` MILP for exact `α(G_3^{(1)})` stalled past `50 s` (`Aut` order `16,464`); it was canceled cleanly and replaced by the exact **Fixed-Radius Hamming-Fiber Deletion Theorem** + verified finite sandwich `32 ≤ α(G_3^{(1)}) ≤ 33` (`< 10 s` total).
2. Fixed one JSON lookup path (`["H_8_seam"]["top_cohom_pushforwards"]`) in `verify_chunk18.py`.

---

## 4. Proposed Lightweight Single-Threaded Chunk 19 Next Wave

Both Alpha and Beta now point to **exact, global linear-radius / non-`TH`-base** territory:
1. **`chunk19/alpha_linear_radius_dH/`**: Per Chunk 18's Fixed-Radius Theorem, test **linear-radius** Hamming-distance distributions `d_H / d ∈ (0, 1]` and minimum-relative-distance `δ = d_H / d` across all 6 staged `C_7^{2..7}` codes vs all 5 `C_5` codes (plus random/greedy `G_d^{(≤r)}` packing limits at `r = ⌊δ d⌋`), testing whether optimal `C_7^d` codes are forced into a sharp relative-distance band vs `C_5^d`.
2. **`chunk19/beta_non_th_base_axioms/`**: Per Chunk 18's Reverse-Hölder obstruction & unique `H̄_8 → C̄_7` co-homomorphism (`0.000101`-bit gap!), construct and Gate-test **non-`TH`-derived** base axioms on the `H_8`–`C_7`–`C̄_7` triangle (specifically asking whether a corner separating `F(C_7, f_*(p*(H_8)))` from `log_2 ϑ(C_7)` by `> 0.000101` bits survives `⊗` on `H_8 ⊠ H̄_8`, `H_8 ⊠ C̄_7`, `C_7 ⊠ C̄_7`, `C_5^2`, `C_7^2`!).
3. **`chunk19/gamma_verifier/verify_chunk19.py`**: Independent single-threaded zero-shared-code verifier.
