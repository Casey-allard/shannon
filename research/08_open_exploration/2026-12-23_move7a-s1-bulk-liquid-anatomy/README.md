# Move 7a — `s = 0.60` Bulk-Liquid & Extensive Defect-Gas Anatomy (`S1`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`64/64` checks, `worst_err = 5.00e-16`, `worst_kkt = 2.78e-17`); CONDITIONAL PROMOTE of `S_lt1` defect-gas ansatz to `d=4,5` (`I_108, I_367`) with explicit `n*g_n` extensiveness caveat** |
| Date | 2026-12-23 |
| Seam | **`S1`** (Convocation 3 `#1` Move 7a — exact tensor-power $W_s^{\otimes n}$ matched `s/u_1` sweep) |
| Question | Is $C_7^{\boxtimes 3}$'s `s = 0.60` bulk liquid (`supp = 69`, `Lam_3/Lam_2 = 1.0052`) an extensive multi-defect gas around optimal `I_33` codes (beating `deg1 = 0` `orb 467/928` while failing on matched $C_5^{\boxtimes 2,4}$), or an unstructured fluid unrelated to `I_33`? |
| Closed assumptions tested | Convocation 3's hypothesis that `s = 0.60` might be an unstructured non-`I_33` fluid, and that `deg1 = 0` orbits (`467, 928`) behave like $C_5$ inside `S_lt1`. |
| Scripts & data | [`move7a_bulk_liquid.py`](move7a_bulk_liquid.py) (`55.14 s`, single-threaded, pure Kronecker matvec on `C_5^4`) · [`move7a_results.json`](move7a_results.json) |
| Verifier | [`checks/verify_move7a.py`](checks/verify_move7a.py) — **`OVERALL: PASS | failed=[]`** (`64/64` zero-shared-code checks, `worst_err = 5.00e-16`, `worst_kkt = 2.78e-17`). |

## Headline Verdict

1. **NOT an unstructured fluid — 100% `I_n`-anchored 1-layer `S_lt1` (`deg1 + deg2`) defect gas:**
   - Every single $C_7^{\boxtimes 2}$ and $C_7^{\boxtimes 3}$ minimizer for `r = s/u_1 > 1` (`1.04, 1.0812, 1.12, 1.17`) contains **ALL** vertices of an optimal `I_n` (`capI = 10/10` or `33/33`, `vac = 0`, `opt = True` on `343` maximal `2^3`-cube clique MILP).
   - At `s = 0.60` (`r = 1.081163`), **35/35 (`100.0%`)** of the unconstrained `C_7^3` defects (and `100.0%` of the defect mass `0.2459`) lie inside `S_lt1(I^*; 0.60)` with Hamming distance `1` to `I^*` (`def_deg_I = {1:6, 2:28, 3:1}`).
   - Even stronger: **`orb 503` restricted strictly to `Delta(I_503 U S_lt1)` is an exact full-343 KKT point** (`kkt_full343 = 6.94e-18` at `s = 0.60`, `1.39e-17` at `r = 1.04`) and **strictly beats** both our 18-start unconstrained solver (`0.0285769` vs `0.0286025` at `s = 0.60`; `0.0280537` vs `0.0280540` at `r = 1.04`) and Move 6a (`0.0285775`).
2. **Even jammed `deg1 = 0` orbits (`orb 467, 928`) capture ~94% of the defect-gas rate:**
   - At `s = 0.60`: `orb 467 (deg1=0, deg2=114)` has `|S_lt1| = 132`, `min_h = 0.57600`, `34` active defects (`35.2%` mass off `I`), and **`m_1L = 0.0286751` (`g = 0.018407`, `-5.37%` below `1/33`)**; `orb 928 (deg1=0, deg2=128)` has `|S_lt1| = 144`, `min_h = 0.57600`, `33` active defects (`33.1%` mass off `I`), and **`m_1L = 0.0286843` (`g = 0.018299`, `-5.34%` below `1/33`)** — vs `orb 503 (deg1=9)`: `0.0285769` (`g = 0.019549`, `-5.70%` below `1/33`).
   - **Exact algebraic mechanism:** In `C_7^n`, the window `s in [u_1(C_7), u_1(C_5)] = [0.55496, 0.61803]` satisfies **`s + s^2 < 1`** (so even `(s, s^2)` `deg2` vertices lie in `S_lt1`: at `s = 0.60`, `16/34` active defects on `orb 467` and `11/33` on `orb 928` sit at `h = 0.96 = s + s^2`!).
3. **Exact matched `C_5^2` & `C_5^4` keyed-flat `I_25` show ZERO defect gain:**
   - At ALL `r > 1`, `C_5^2 I_5` and `C_5^4 I_25` (`deg1 = 0, deg2 = 120`, verified via pure Kronecker matvec with `0` conflicts) have **`|S_lt1| = 0`** and identical `min_h = s_5 + s_5^2 = 1.05589 (1.04), 1.11468 (1.0812), 1.17134 (1.12), 1.24597 (1.17) > 1`.
4. **Honest Scaling Caveat (Decisive `d = 4, 5` Test Required):**
   - While `def / |I|` grows (`1.00 -> 1.58` at `r = 1.04`; `1.00 -> 1.06` at `s = 0.60`) and `|S_lt1| / |I|` grows (`2.80 -> 4.00..4.36` at `s = 0.60`), the **total** log-gain `n * g_n = ln(1/(alpha_n m_n))` dips slightly from `n=2` to `n=3` for `r > 1` (`0.0821 -> 0.0771` at `r = 1.04`, `0.0698 -> 0.0587` at `s = 0.60`, `0.0599 -> 0.0438` at `r = 1.12`, `0.0490 -> 0.0302` at `r = 1.17`), and `g_3 / g_2` drops `0.7038 -> 0.6261 -> 0.5601 -> 0.4873 -> 0.4111`.
   - **Per A2's Move 7a rule:** **CONDITIONAL PROMOTE** — test the exact `Delta(I_n U S_lt1)` 1-layer gas directly on `I_108 (d=4)` and `I_367 (d=5)` (and `C_7^4` full KKT on `wick`). If `n * g_n` grows linearly with `n` (`~0.06 -> 0.08 -> 0.10`), we have an explicit `I_n`-anchored defect-gas target theorem; if `n * g_n` stays bounded `O(1)`, the `s = 0.60` `S_lt1` drop is `O(1/n)` in rate.

## 1. Matched `s / u_1` Scaling: $C_7^{\boxtimes 2}$ vs. $C_7^{\boxtimes 3}$ (Unconstrained & Best `1L`)

| `r = s/u_1` | `s_7` | `m_2` | `g_2` | `Lam_2` | `supp_2` | `capI_2` (`p(I)`) | `m_3` (multi-start) | `g_3` | `Lam_3` | `supp_3` | `capI_3` (`p(I)`) | `g_3/g_2` | `Lam_3/Lam_2` | `best 1L m_3` (`2g_2 / 3g_3*`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0000` | `0.55496` | `0.0908520` | `0.047969` | `0.43641` | 28 | `10` (`0.4185`) | `0.0273843` | `0.033759` | `0.25475` | 49 | `9` (`0.1837`)* | `0.7038` | `0.5837` | — (`0.0959 / 0.1013`) |
| `1.0400` | `0.57716` | `0.0921153` | `0.041064` | `0.16647` | 20 | `10` (`0.7463`) | `0.0280540` | `0.025706` | `0.18572` | 85 | `33` (`0.6917`) | `0.6260` | `1.1156` | **`0.0280537`** (`0.0821 / 0.0771`) |
| `1.0812` | `0.60000` | `0.0932571` | `0.034905` | `0.14990` | 20 | `10` (`0.7707`) | `0.0286025` | `0.019252` | `0.14767` | 68 | `33` (`0.7541`) | `0.5515` | `0.9851` | **`0.0285769`** (`0.0698 / 0.0587`) |
| `1.1200` | `0.62155` | `0.0941841` | `0.029959` | `0.13142` | 16 | `10` (`0.7946`) | `0.0290044` | `0.014600` | `0.12039` | 56 | `33` (`0.8223`) | `0.4873` | `0.9161` | `0.0290137` (`0.0599 / 0.0438`) |
| `1.1700` | `0.64930` | `0.0952190` | `0.024495` | `0.11744` | 16 | `10` (`0.8174`) | `0.0294013` | `0.010070` | `0.07424` | 55 | `33` (`0.8964`) | `0.4111` | `0.6322` | — (`0.0490 / 0.0302`) |

*(Note: `*` at `r = 1.0000`, `C_7^3` sits on `n3_base` hyperplane `alpha_sub = 21`, so `eq33` MILP timed out at `opt=False`. Every other alignment MILP hit `opt=True`. All unconstrained KKT residuals `<= 2.78e-17` and `so_ok = True`.)*

## 2. Extreme `I_33` Orbits: `1`-Layer `S_lt1` Gas (`s = 0.60`, `r = 1.081163`)

| Orbit | `deg1 / deg2` | `|S_lt1|` (`deg_hist`) | `min_h` | `m_1L` | `g_1L` | Gain vs `1/33` | `supp_1L` | `mass(I)` | `kkt_full343` | `m_basin` (`supp`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`467`** | `0 / 114` | `132` (`{2:102, 3:30}`) | `0.57600` | `0.0286751` | `0.018407` | **`-5.37%`** | 64 | `0.6478` | `2.31e-4` | `0.0287572` (69) |
| **`928`** | `0 / 128` | `144` (`{2:111, 3:33}`) | `0.57600` | `0.0286843` | `0.018299` | **`-5.34%`** | 65 | `0.6692` | `7.09e-4` | `0.0286555` (66) |
| **`0`** | `5 / 122` | `142` (`{1:5, 2:101, 3:36}`) | `0.36000` | `0.0285984` | `0.019299` | `-5.63%` | 61 | `0.7643` | **`1.04e-17`** | `0.0286130` (63) |
| **`503`** | `9 / 111` | `137` (`{1:9, 2:95, 3:33}`) | `0.21600` | **`0.0285769`** | **`0.019549`** | **`-5.70%`** | 65 | `0.7276` | **`6.94e-18`** | `0.0286333` (70) |

*(At `s = 0.60`, `orb 467` active defects (`34`, mass `0.3522`) split by `h_I`: `{0.72: 6, 0.816: 10, 0.936: 2, 0.96: 16}`. `orb 928` (`33`, mass `0.3308`): `{0.576: 1, 0.72: 5, 0.792: 1, 0.816: 12, 0.936: 3, 0.96: 11}`. Restricted `1L` KKT residuals all `<= 2.78e-17`.)*

## 3. Exact Matched $C_5$ Controls (`C_5^2 I_5` & `C_5^4` Keyed-Flat `I_25`)

| `r = s/u_1` | `s_5` | `C_5^2 m_2` (`g_2, Lam_2`) | `I_5 min_h` | `C_5^4 quad_unif(I_25)` | `I_25 min_h` | `I_25 |S_lt1|` |
|---:|---:|---:|---:|---:|---:|---:|
| `1.0000` | `0.618034` | `0.2000000` (`0, 0`) | `1.00000` | `0.0400000000` | `1.00000` | `0` |
| `1.0400` | `0.642755` | `0.2000000` (`0, 0`) | `1.05589` | `0.0400000000` | `1.05589` | `0` |
| `1.0812` | `0.668195` | `0.2000000` (`0, 0`) | **`1.11468`** | `0.0400000000` | **`1.11468`** | **`0`** |
| `1.1200` | `0.692198` | `0.2000000` (`0, 0`) | `1.17134` | `0.0400000000` | `1.17134` | `0` |
| `1.1700` | `0.723100` | `0.2000000` (`0, 0`) | `1.24597` | `0.0400000000` | `1.24597` | `0` |

## 4. Next Steps

- Remaining Convocation 3 local moves: **Move 7b** (`orb 467/928` vs `0/503` `d=6` `3+3` packing + `I_108/I_367` `deg1` audit) and **Move 7c** (coordinated half-grid twists `{0, 0.5}^2` on `I_10 × I_10`).
- **Move 8 candidate (`S1`, direct follow-up to Move 7a):** Evaluate exact `Delta(I_n U S_lt1)` 1-layer defect-gas drop on `I_108 (d=4)` and `I_367 (d=5)` at `s = 0.60` (testing whether `n * g_n` grows linearly with `n` vs staying `O(1)`).
