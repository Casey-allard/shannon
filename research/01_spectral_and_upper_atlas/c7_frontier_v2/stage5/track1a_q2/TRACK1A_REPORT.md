# Stage 5 Track 1A Report — $q = 2$ Collective Cavity Ports & Dual/Joint CP-SAT in $C_7^5$

**Status:** Clean Kill-Switch (`baseR5` ceiling `3.2588184363` pure-BPZ / `3.258839180620259` Wave25 unbroken in $q = 2$).
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/`

## 1. Exact Calibration & World-Record Thresholds (`calibrate_and_eval.py`, `test_mix_and_eval.py`)
- Parsed `baseR5` directly from `ShannonC7/Pow8Lower.lean`: `(B=359, N=322, A=19, D=26, O=8, H=8, V=8)`, standalone zero-edge verified on all 7 letters and all 11 `Letter.sep` pairs; exact 10D = `134,753` (`3.2580207373`), pure-BPZ (`S2a/S3b/C2`) = `3.2588184363` vs `Wave25 = 3.258839180620259`.
- Exact pure-BPZ (zero `HetGao`) world-record thresholds mapped:
  - `(367, 367, 367), sh = 0 (c = 367)`: `b = 8, N >= 335` (`3.25911`); `b = 9, N >= 311` (`3.25884–3.25894`); `b = 10, N >= 307` (`3.25900+`); `b = 12, N >= 295` (`3.25922+`).
  - Drop-tolerant `(367, 367, 367)`: `b = 12, sh = 1 (c = 366), N >= 302` (`3.25891`); `b = 15, sh = 2 (c = 365)` (`3.25896+`).
  - Unjammed `(a, a, 367), sh = 0`: `(366, 366, 367)` at `b >= 14, N >= 318` (`3.25924`) or `b >= 18, N >= 304` (`3.25993`); `(365, 365, 367)` at `b >= 18, N >= 304` (`3.25898`).
  - 1-step 10D (`C2`): exact identity $|I_{10}| = 134,689 + b(b - 2\,\mathrm{sh})$ for `a = 367`, requiring `b(b - 2*sh) >= 403` (`>= 135,092`).
  - Heterogeneous mixing of `baseR5` (`c=367, b=8`) with `b=9 (c=366)` and `b=10 (c=365)` in `S2a/S3b/C2` yields zero gain (`3.2588086461`).

## 2. Two Core Structural Discoveries
1. **Exact Shared-$S_1$ Stabilizer Law of `baseR5`:**
   - `baseR5.I0` (`|S1|=7, |S2|=251`) and `baseR5.I1` (`|S1|=5, |S2|=245`) are **not** isomorphic to `ref367`. Writing $O_{S_1} = (H \cup V) \cap S_1(X)$ (`|O_{S_1}| = 8`) and $W = (H \cup V) \setminus S_1(X)$, the set $I_W = B \cup W$ is a distinct `367`-copy `T_5(ref367)` (`|I_W ∩ X| = 32`) satisfying **`S1(I_W) == S1(X)`** with **10/10 clean shared ports** (`!is_close(bl_X(u), bl_W(u))`).
   - Because $|\mathrm{Stab}(S_1(\mathrm{ref367}))| = 40 = 8 \cdot |\mathrm{Aut}(\mathrm{ref367})|$, `T_5` aligns both crystals' `S1` clouds identically, uniquely defeating the $e^{-367 \cdot 956 / 16807} = e^{-20.87} = 8.6 \times 10^{-10}$ Poisson wall on `|N[H] ∩ N[V]| = 956`.
2. **New Non-Isomorphic `367`-Crystal (`CRYSTAL367_tid6_s1_15_s2_228.txt`):**
   - Standalone zero-edge verified `367` IS with **`|S1| = 15, |S2| = 228, |Aut| = 1`** (vs `ref367`: `|S1|=10, |S2|=260, |Aut|=5`), min Hamming distance `104` from `ref367` across all `64,538,880` automorphisms (`strike_c367b.log`), `3` `S1` components (`8` incl. a 2-move single blocker `13151 -> {13158, 15903}`, `K_5`, `K_2`), `alpha(S1)=5, b_2side=10`.
   - Shared with peers (`#146`); 5D FFT X-ray by `@wave-harmonics` (`#147`) confirmed it shares `B_5` (`det=382`) Bragg vectors and unlocks a continuous 5D `B_5(phi)` phase-torus family at `K = 3`.

## 3. Exact CP-SAT Rigidity Proofs Around `baseR5` (Single-Side & Full Joint 3-Set)
Linearized exact shadow constraints $x_z + \mathrm{inNH}_z + \mathrm{inNV}_z \le 2 + \mathrm{sh}_z$ across **all three sets simultaneously** (`joint_3set_repair_cpsat.py`, `b8_maxN_cpsat.py`, `drop_tolerant_joint_cpsat.py`, `dual_fixed_x_cpsat.py`, `repair_b10_worldrecord.py`, `large_window_cpsat.py`):

| Regime | Free-Set Scope | Max Certified Window | Result | Time |
| :--- | :--- | :--- | :--- | :--- |
| Fixed $X=\mathrm{ref367}$, `(367,366) b>=10` / `(366,366) b>=12` / `(366,365) b>=16` | $(I_0, I_1)$ | $k = 80$ (`nU = 616`) | **INFEASIBLE** | `<5s` |
| Fixed $X=\mathrm{ref367}$, `(367,365) b>=14` & 2-slice `(366,366) b>=14` | $(I_0, I_1)$ | $k = 115$ (`nU = 1,293`) | **INFEASIBLE** | `<25s` |
| Fixed $(I_0,I_1)$ `X`-repair `b=9 (366->367)` & `b=10 (365->367)` | $X$ | $k = 130$ (`nU = 798`) | **INFEASIBLE** | `<15s` |
| **Joint 3-set** `b>=8, sh=0`, max `N` | $(I_0, I_1, X)$ | $k = 65$ (`|U|=276, |UX|=198`) | **OPTIMAL `N=322`** | `1.26s` |
| **Joint 3-set** `b>=9, sh=0` `(367,367,367)` | $(I_0, I_1, X)$ | $k = 80$ (`|U|=662, |UX|=720`) | **INFEASIBLE** | `18.59s` |
| **Joint 3-set** `b>=10, sh<=1` `(c=366)` | $(I_0, I_1, X)$ | $k = 85$ (`|U|=635, |UX|=553`) | **INFEASIBLE** | `5.09s` |
| **Joint 3-set** `b>=12, sh<=1` `(c=366, >Wave25)` | $(I_0, I_1, X)$ | $k = 95$ (`|U|=791, |UX|=700`) | **INFEASIBLE** | `15.01s` |
| **Joint 3-set** `b>=15, sh<=2` `(c=365, >Wave25)` | $(I_0, I_1, X)$ | $k = 80$ (`|U|=502, |UX|=510`) | **INFEASIBLE** | `14.08s` |
| **Joint 3-set** unjam `(366,366,367) b>=14, sh=0` | $(I_0, I_1, X)$ | $k = 55$ (`|U|=266, |UX|=265`) | **INFEASIBLE** | `1.86s` |
| **Joint 3-set** unjam `(365,365,367) b>=18, sh=0` | $(I_0, I_1, X)$ | $k = 70$ (`|U|=389, |UX|=386`) | **INFEASIBLE** | `12.17s` |

## 4. Large-Scale Collective Search & The $q = 2$ Shadow-Volume Quantum Floor
Across `>8 billion` C++ SA moves and `>312 billion` automorphism evaluations (`aut_scanner`, `probe_pairs`, `port_rich_crystal_hunt` v1/v2, `basin_hunter`, `shared_s1_scan`, `strike_c367b`, `dual_clean_s1_engine`, `min_shadow_cavity`):
- **Hard Shadow-Volume Floor (`min_shadow_cavity.log`, 20 cores, 200s):** Every collective `(I_0, I_1)` cavity at size `366–367` hits an irreducible shadow-volume floor of **`>= 105.9–117.1` vertices/port** (matching the Hamming-weight-2 lattice step $2^2 \cdot 3^3 = 108$; weight-4/5 ports with $32\text{--}48$ shadow do not survive jamming):
  - `(367,367)`: `b=9 -> min_sv=995 (110.6/p, sh=7)`, `b=10 -> 1,132 (113.2/p, sh=9)`, `b=12 -> 1,405 (117.1/p, sh=11)`.
  - `(366,366)`: `b=14 -> min_sv=1,483 (105.9/p, sh=13)`, `b=16 -> 1,841 (115.1/p, sh=17)`.
- **Dual Clean-$S_1/S_2$ Co-Evolution (`dual_s1_v2.log`, 16 cores, 200s):** Peaked at `gold = 10, g+s = 14, b_sh0 = 8` for `(367,367)` and `gold = 10, g+s = 20, b_sh0 < 10` for `(367,366)`.
- **Basin Exploration (`basin_hunter.log`, 8 cores, 180s):** `1B` steps inside `C367_B` + scratch confirmed `max |I| = 367`, `max |S1| = 15`.

## 5. Strategic Takeaway
Generic $q = 2$ collective cavities in $C_7^5$ are locked behind the **Shadow-Volume Quantum Wall ($\ge 105\text{--}115/\text{port} \implies \mathbb{E}[|X\cap S|]\ge 21.7$)**, while `baseR5` itself is certified locally rigid up to `k = 65..95` free vertices across all three sets simultaneously. Breaking `Wave25Lower` from $C_7^5$ now squarely depends on either:
1. **Track 1C (`@wave-harmonics`)**: locating a higher-$|S_1|$ / stabilizer-amplified crystal (or `368`-set) on the continuous 5D `B_5(phi)` phase torus unlocked by `C367_B`, or
2. **Track 1B (`@field-fluid`)**: $q = 3$ cubic triple-shadow decoupling (`|N[P_0] ∩ N[P_1] ∩ N[P_2]|`), which shrinks the per-port shadow quantum strictly below the $q = 2$ quadratic floor.
