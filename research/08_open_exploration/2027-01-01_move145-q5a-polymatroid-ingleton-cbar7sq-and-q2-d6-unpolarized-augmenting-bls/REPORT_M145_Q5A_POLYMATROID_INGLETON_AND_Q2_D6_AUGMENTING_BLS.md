# Move 145 Report — Proof-Level `Q5a` (All-Field Pair-Polymatroid + Ingleton LP & Block-Schur Parity on $\overline{C_7}^{*2}[\overline{K_4}]$) · `Q2` (Upgraded `1-2`/`2-3` Augmenting Unpolarized 6D C99 BLS + Interleaved Cavity-MILP)

_Verified 2027-01-01 UTC. All checks ran single-threaded on local macOS under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with `0` warnings, `0` `__pycache__`, empty `scratch/`, `0` pairwise conflicts across all witnesses, and `0%` `wick` CPU (`r4` protected)._

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`5.67s PASS`, `0` warnings, `max_viol <= 3.1e-15`): [`check_track1_q5a_polymatroid_ingleton_and_schur_parity.py`](checks/check_track1_q5a_polymatroid_ingleton_and_schur_parity.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`130.35s PASS`, `0` warnings, `0` conflicts): [`d6_augmenting_bls.c`](checks/d6_augmenting_bls.c) · [`check_track2_q2_d6_unpolarized_augmenting_bls.py`](checks/check_track2_q2_d6_unpolarized_augmenting_bls.py) · [`track2_results.json`](data/track2_results.json)

---

## 1. Track 1 — Proof-Level `Q5a`: All-Field Pair-Polymatroid + Ingleton LP & Block-Schur Parity

### 1.1 Part 1A — Exact All-Field Pair-Polymatroid + `t=2,3` Subspace-Intersection + 4-Atom Ingleton LP on $\mathcal{H}_f^D(\overline{C_7}^{*2})$

Every single LP row (monotonicity, submodularity, Galois orthogonality, `t = 2, 3` subspace intersections, and 4-atom Ingleton inequalities) was verified against the exact $\mathrm{Aut}$-averaged subspace rank of an explicit exact matrix realization (`max_viol <= 3.1e-15`, catching and fixing an un-averaged `D_4` bug during calibration).

| Graph | Scope | Orbits / Vars | Rows (`t2`, `t3`, `Ing`) | `max_viol` | LP $\mathcal{H}_f^D$ LB | Status / Target |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `C_5` (`5`v) | exact $2^N$ | — | — | `0.0` | **`2.500000`** | exact calib (`kOptimal`) |
| `C_7` (`7`v) | exact $2^N$ | — | — | `0.0` | **`3.500000`** | exact calib (`kOptimal`) |
| `Cbar_7` (`7`v) | exact $2^N$ | — | — | `0.0` | **`2.333333`** (`7/3`) | exact calib (`kOptimal`) |
| `C_5^{*2}` (`25`v) | `Aut(C_5^2)`-orbit | `144` / `289` | `23,200` (`3,554`, `1,674`, `10,000`) | `0.0` | **`5.000000`** | exact calib (`kOptimal`) |
| `tube_14v` (`{0,1}×Z_7`) | direct (`t=2`, no `2×S`) | `14`v | `2,198` | `0.0` | `4.000000` | subgraph ctrl |
| `strip_21v` (`{0,1,2}×Z_7`) | direct (`t=2`, no `2×S`) | `21`v | `7,511` | `0.0` | `4.000000` | subgraph ctrl |
| `cross_24v` | direct (`t=2`, no `2×S`) | `24`v | `5,970` | `0.0` | `4.000000` | subgraph ctrl |
| **`Cbar_7^{*2}` (`49`v, asym)** | `Aut(C_7^2)`-orbit | `246` / `493` | **`32,426`** (`3,450`, `809`, `10,000`) | `3.1e-15` | **`4.666667`** (`14/3`) | **`0.0833` below `4.75`** |
| **`Cbar_7^{*2}` (`49`v, sym)** | `Aut(C_7^2)`-orbit | `246` / `247` | **`18,673`** (`3,450`, `809`, `10,000`) | `3.1e-15` | **`4.666667`** (`14/3`) | **`0.0833` below `4.75`** |

**Honest conclusion:** Across `246` $\mathrm{Aut}(C_7^{\boxtimes 2})$ orbits and `32,426` zero-violation linear/subspace/Ingleton rows, the all-field bound locks tightly at **`14/3 = 4.666667`** — matching the 1D vertical tube $\overline{C_7}[\overline{K_2}]$ bound from Move 144 `Thm 144.1`, and falling **`1/12` (`0.083333`) short of `4.750000 = 19/4`** (the threshold required to prove $\mathrm{minrk}_D(\overline{C_7}^{*4}) \ge 20 > 19.81805$). Thus closing `r = 19` over all fields requires going beyond 4-atom Ingleton / `t = 2, 3` subspace intersections (e.g., 5-atom non-Shannon rank inequalities, global multi-tube coupling, or characteristic-specific parity).

### 1.2 Part 1B — Finite-Field Block-Schur Parity & Cross-Strip Extension (`F_2` vs. `F_3` vs. `R`)

- **Calibration 1 (`G_min`, `15`v, Step 16 `Thm 16-3A.2`, `d = 0` Schur):** Exact backtracking reproduced **`F_2: SAT (1)` vs. `F_3: UNSAT (0)`**.
- **Calibration 2 ($\overline{C_7}^{*2}$ `b = 1, r = 4, d = 0` Schur on `14`v tube):** Alternating 2D span around `y = 2..6` yields a 3-line all-field contradiction (`F_2 = F_3 = C = UNSAT`).
- **Live cross-strip extension (`H_cross = ({0,1}×Z_7) ∪ (Z_7×{0,1})`, explicit Bukh–Cox `0/1` vertical-tube realizations):**
  - `b=3, r=14` (`7 + 7`, two copies of $\overline{C_7}[\overline{K_3}]$): boundary nullspace at `(2,0), (2,1)` has `dim_k20 = dim_k21 = joint_null = 7 >= 6 = 2b` identically over `F_2, F_3, R` (because the two `7`-dim orthogonal subspaces alternate cleanly across `x = 0,1,2,3,4,5` and collide at `x = 6`).
  - `b=4, r=19` (`7 + 7 + 5`, two $\overline{C_7}[\overline{K_3}]$ + one $\overline{C_7}[\overline{K_2}]$): `dim_k20 = 10, dim_k21 = 9, dim_sum = 10, joint_null = 9 >= 8 = 2b` identically over `F_2, F_3, R`.
  - No `F_2` vs. `F_3` split appears at the `0/1` Bukh–Cox vertical-tube boundary; any parity obstruction on `196`v must arise from non-orthogonal (non-`0/1`) Schur-coupled assignments.

---

## 2. Track 2 — `Q2`: Upgraded `1-2`/`2-3` Augmenting Unpolarized 6D C99 BLS + Interleaved Cavity-MILP

### 2.1 `d = 4` Calibration (`C_7^{\boxtimes 4}`, `2,401`v, `alpha = 108`, `2.0s` cold-start each)

| Seed | `init_M` | `best_M` | `steps` | `imp_12` | `imp_23` | `kicks` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `7` | `82` | `105` | `607,558` | `367` | `0` | `503` |
| `42` | `82` | **`106`** | `618,926` | `376` | **`1`** | `512` |
| `133` | `82` | **`108` (exact!)** | `1,241,056` | `702` | **`1`** | `1,030` |

**Mean = `106.33`** (strictly beating Move 133's `105.00` neutral cold-start mean by **`+1.33`** and hitting exact **`108`** cold-start in `2.0s` single-threaded!).

### 2.2 `d = 6` Multi-Basin Unpolarized Runs (`3` rounds × `8s` C99 BLS + `12` `HiGHS` cavity-MILPs `k_rem ∈ [28, 36]`)

| Basin | Rounds `after_cav` | `imp_23` | `cav_gain` | `best_M` | Rate | `V_6` | `R2_mult_Ic` | `wt/d` | `max_span` |
| :--- | :---: | :---: | :---: | ---: | :---: | :---: | :---: | :---: | ---: |
| **`2D_13x103_cont`** | `[1060, 1065, 1068]` | `[1, 0, 0]` | `[0, 0, 0]` | **`1,068`** | `3.1971` | **`0.24861`** | **`0.0623`** | `0.7440` | **`36`** |
| `Cold_Random_A` | `[990, 997, 1000]` | `[2, 0, 0]` | `[0, 0, 0]` | `1,000` | `3.1623` | `0.33351` | `0.0732` | `0.7551` | `51` |
| `Cold_Random_B` | `[988, 995, 1001]` | `[4, 0, 0]` | `[0, 0, 0]` | `1,001` | `3.1628` | `0.33218` | `0.0728` | `0.7587` | `50` |
| `2D_35x37_cont` | `[997, 999, 1001]` | `[3, 0, 0]` | `[0, 0, 0]` | `1,001` | `3.1628` | `0.33218` | `0.0728` | `0.7564` | `106` |
| **Final Push (`2D_13x103_cont`, `25s` + `20` cav)** | `1068 -> 1071` | `0` | `+0` | **`1,071`** | `3.1986` | **`0.24511`** | **`0.0598`** | **`0.7477`** | **`18`** |

*(Every witness passed independent pairwise conflict checks with `0` conflicts. No witness exceeded `1,120`, so no witness JSON was saved.)*

### 2.3 Key Diagnostic Lessons from Track 2

1. **Huge basin separation (`1,068–1,076` vs. `1,000–1,001`):** All three generic/random/`2D_35x37` seeds plateaued around **`1,000–1,001`**, whereas **`2D_13x103`** (`13 × 103 = 1,339`, coprime!) climbed monotonically (`1060 -> 1065 -> 1068 -> 1071`, with `max_span` shrinking **`36 -> 18`** and `wt/d = 0.7477`, still unpolarized and higher than `d6_M1120`'s `0.740`!).
2. **Step-rate vs. lookahead tradeoff:** `2-3` augmenting moves fired **`10` times** in Round 1 (`M < 1,000`) and **`0` times** in Rounds 2–3 (`M >= 1,000`), while `1-2` lookahead reduced C99 throughput `~10×` (`893k` steps in `25s` vs. Move 144 `full_bls`'s `4.41M` steps in `12s`, which reached **`1,076`** from the exact same `2D_13x103` seed!).
3. **Local cavity saturation:** `0 / 164` `HiGHS` `2^6`-clique cavity-MILPs (`k_rem ∈ [28, 36]`, `<= 500` free verts) improved any basin once BLS stabilized.

---

## 3. What Changes Next

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`.
- **On `Q5a` (`Crack 2A`):** The all-field `4`-atom Ingleton + `t = 2, 3` subspace-intersection LP locks tightly at **`14/3 = 4.666667`** (short of `4.750000 = 19/4`), and `0/1` Bukh–Cox vertical tubes show zero `F_2` vs. `F_3` split at the cross-strip boundary. Closing `minrk_C(Cbar_7^{*2}[K_4]) >= 20` requires either **5-atom non-Shannon rank inequalities** or **non-`0/1` exact Schur/Nullstellensatz certificates** (char 0 vs. char 2).
- **On `Q2` (`d = 6` beyond `1,120`):** Keep **fast `1-1` C99 BLS throughput** (`~370k` steps/s, running `2-3` augmenting only during early transient `M < 1,020`!) and launch **long multi-seed trajectories strictly from the `2D_13x103` basin (and neighboring coprime `N_1 × N_2 ∈ [1250, 1400]` 2D Beatty seeds)**, where `max_span = 18–21` and `wt/d = 0.748` remain unpolarized and **`+70` above cold random starts**!
