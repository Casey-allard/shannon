# Move 119 Track 2 — `M100 RESET.md` Selective Erasure `(2)`: 1–2 Word-Dependent Erasures

**Status:** `checked` / `open` (exact MILP + `Fraction` verification on all small benchmarks, `RECYCLE`, `I_108`, mixed-length reductions, and `I_367` perturbation neighborhood; full `|S| >= 5` optimality on `I_367` remains `open`).
**Verifier:** [`checks/check_track2.py`](../checks/check_track2.py) (single-threaded, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, zero warnings, exit `0` in `100.41s`).
**Corridor:** `3.258858884021 < Θ(C_7) <= 3.3176672073940954` (rational enclosure `T_LO = 7*0.9009688679/1.9009688679 = 3.317667207389...`, `T_HI = 7*0.9009688680/1.9009688680 = 3.317667207583...`).

---

## 0. Prior-Art Check & Broken Assumption

Queried `scripts/archive_search.py` for `"selective erasure"` and `"word-dependent erasure"` (8 hits each):
- Primary `M100` sources: `RESET.md` (§S1), `RECORD.md` (`#selective-erasure-gives-a-local-constraint`), `REASSEMBLY.md`, `RECYCLE.md`, `G40.md`, and `STARS.md` (`B163`).
- `G40.md` explicitly excluded multiple erasures per word.
- `RECYCLE.md` gave a 29-word partial counterexample (all `d=7`) for `G40` with a 4-word `1`-site union of size `12` (`12 = 4r` at `r = 3`).
- `STARS.md` (`B163`) checked `I_367` (`367` words, `d=5`) up to selection size `|S| <= 4` only (`min |N_1| = 6`, `min |N_2| = 23`; pairs `12, 28, 42`; no quartet hits `<= 13` or `<= 44`).
- **Zero follow-up** after `M100` ran an exact word-dependent `1–2`-site solver across `I_3, I_10, I_33, PTS30_VFREE_H1, PTS32_GLOBAL_LIFT, I_108, I_367`, `RECYCLE`, and mixed-length incidence-minimal reductions.

**Exact implication to `Θ(C_7)`:** Fix `r in (3.258859, vartheta_7)`. If every incidence-minimal separated partial family of weight `> 1` admits a nonempty compatible selection `S` with word-dependent erasures `D_x ⊆ fix(x)`, `|D_x| in {1, 2}`, satisfying
$$w(\partial S) \le \sum_{x \in S} (r^{|D_x|} - 1)\, w_x \iff w(S \sqcup \partial S) \le \sum_{x \in S} r^{|D_x|}\, w_x, \qquad w_x = r^{-d(x)},$$
charging the union `S ⊔ ∂S = ⋃_{x∈S} N_{(x,D_x)}^{closed}` once, then minimality is contradicted and **`Θ(C_7) <= r < vartheta(C_7)`**.

**Exact triviality note (`D_x = fix(x)`):** In any separated partial family with `w(F) <= 1` and some word `x` of length `d(x) <= 2`, taking `S = {x}` and `D_x = fix(x)` yields `∂S = F \ {x}` and `w(S ⊔ ∂S) = w(F) <= 1 = r^{d(x)} w_x`. Hence below weight `1`, unrestricted `1–2`-site erasure is only nontrivial when every word satisfies `d(x) >= 3` (or when we restrict to **proper** erasures `D_x ⊊ fix(x)`).

---

## 1. Exact Calibration (`checked` / `certified`)

All checks pass in [`checks/check_track2.py`](../checks/check_track2.py) via HiGHS MILP (`mip_rel_gap=0.0`, `status=0`) plus exact `fractions.Fraction` verification of `RECORD.md` inequality `(2)`:

| Family | `d` | `M` | `1`-site `r_min^(1)` | `1–2`-site `r_min^(1,2)` | Exact Witness & Verification |
|---|---:|---:|---|---|---|
| `I_5` (`C_5` diag) | `2` | `5` | `5/2 = 2.500000` (`\|S\|=2, \|N\|=5`) | **`sqrt(5) = 2.236068`** (`\|S\|=1, \|N\|=5`) | **Proved** (`status=0`, `> 2.235`): exact eq `5 = r^2` at `sqrt(5)`; fails at `r = 2.2360679`. |
| `I_10` (`C_7^2`) | `2` | `10` | **`10/3 = 3.333333 > T_HI`** (`\|S\|=3, \|N\|=10`) | **`sqrt(10) = 3.162278 < T_LO`** (`\|S\|=1, \|N\|=10`) | **Proved** (`status=0`): proper `k=2` equals `10/3 > T_HI` (`obj < -0.004` at `T_HI`); unrestricted `k=2` erases all sites (`sqrt(10) < T_LO`), fails at `r = 3.16`. |
| `RECYCLE` (`F_29`) | `7` | `29` | `4w` eq at `r=3`; word-dep **`<= 29/14 = 2.0714`** (`\|S\|=14`) | `1w` 2-site eq at `r=3`; word-dep **`<= sqrt(29/10) = 1.7029`** (`\|S\|=10`) | **Exact `Fraction` verified**: every pair separates in **1** site; all `29` single-site `H_i` pass (`\|N\|=5, 7`); `4w` `{1:0,7:0,2:1,8:1}` gives `\|N\|=12`, exact eq `4/729 = 4/729` at `r=3`; `1w` 2-site gives `\|N\|=9`, exact eq `1/243 = 1/243` at `r=3`. (Exploratory SA reached `\|S\|=24`, `r <= 1.2083` for `k=1` and `\|S\|=21`, `r <= 1.1751` for `k=2`.) |

---

## 2. Exact Benchmarks & Incidence-Minimal Partial Families (`checked`)

All uniform `d <= 3` witnesses below have **`0` redundant sites** (already incidence-minimal) and `r_min` bracketed rigorously by `status=0` MILP (`obj < 0` strictly below `r*`) plus exact `Fraction` witness verification at `r*`:

| Family | `d` | `M` | `w @ T_LO` | Red. sites | `fix1` (`M/fix1`) | `fix2` (`sqrt(M/fix2)`) | Exact `r_min^(1)` | Exact `r_min^(1,2)` | Status |
|---|---:|---:|---:|---:|---|---|---|---|---|
| `I_3` | `1` | `3` | `0.90425` | `0` | `1` (`3.0000`) | — | **`3.000000`** (`> 2.999`) | **`3.000000`** (`\|S\|=1, \|N\|=3`) | `checked` (trivial all-blank) |
| `PTS30_VFREE_H1` | `3` | `30` | `0.82153` | `0` | `10` (`3.0000`) | `3` (`sqrt(10)=3.1623`) | **`3.000000`** (`> 2.999`) | **`3.000000`** (`\|S\|=10, \|N\|=30`) | `checked` (exact MILP) |
| `PTS32_GLOBAL_LIFT` | `3` | `32` | `0.87630` | `0` | `10` (`3.2000`) | `3` (`sqrt(32/3)=3.2660`) | **`3.000000`** (`> 2.999`) | **`3.000000`** (`\|S\|=1, \|N\|=3`) | `checked` (single word, 2 excl. nbrs!) |
| `I_33` | `3` | `33` | `0.90368` | `0` | `10` (`3.3000`) | `3` (`sqrt(11)=3.3166`) | **`3.300000`** (`> 3.299`) | **`3.300000`** (`\|S\|=10, \|N\|=33`) | `checked` (exact MILP) |
| **`I_108`** | **`4`** | **`108`** | **`0.89144`** | **`0`** | **`32` (`3.3750 > T_HI`)** | **`10` (`sqrt(10.8)=3.2863 < T_LO`)** | `H_0, H_1`: **proved `> T_LO`** | **`<= sqrt(10.8) = 3.286335`** (`\|S\|=10, k=(0,10), \|N\|=108`) | `checked` (exact `fix1`, `H_0`, `H_1`, `fix2`) |
| **`I_367`** | **`5`** | **`367`** | **`0.91307`** | **`0`** | `<= 108` (`3.3981` if `α_4=108`; Lean `α_4 <= 114`) | **`33` (`sqrt(367/33)=3.3348 > T_HI`)** | `SA`: `4.6456` | `SA`: `3.6204` (`k=2`), `4.4217` (`mixed`) | **`open` (`|S| >= 5`)** |

**Mixed-length incidence-minimal partial families** (obtained by dropping random words from `I_33` or `I_108`, then greedily deleting redundant sites until `0` redundant sites remain):

| Family | `M` | Deleted sites | Length hist `d` | `w @ T_LO` | `k=1` margin `(rhs-lhs)` at `T_LO` | `k=2` margin `(rhs-lhs)` at `T_LO` |
|---|---:|---:|---|---:|---|---|
| `I_33-drop9` | `24` | `1` | `{2: 1, 3: 23}` | `0.7207` | **`+0.1878`** (`status=0`, `\|S\|=9`) | **`+0.2793`** (`status=0`, `\|S\|=1`) |
| `I_33-drop12` | `21` | `3` | `{2: 3, 3: 18}` | `0.7655` | **`+0.1430`** (`status=0`, `\|S\|=7`) | **`+0.2345`** (`status=0`, `\|S\|=1`) |
| `I_108-drop40` | `68` | `3` | `{3: 3, 4: 65}` | `0.6187` | (constructed, `red=0`) | (constructed, `red=0`) |
| `I_108-drop70` | `38` | `7` | `{3: 7, 4: 31}` | `0.4476` | **`+0.2992`** (`status=0`, `\|S\|=18`) | (not proven optimal in 15s) |

All small mixed-length reductions immediately clear `r = vartheta_7` with huge positive exact margins. (In exploratory `d=3, n=4..6` random packing capped at `M <= 30`, `n=4` gave `M=30`, `n=5` gave `M=28`, `n=6` gave `M=27`, all clearing `T_LO` with `status=0` exact MILP.)

---

## 3. Structural Finding: Why `1`-Site Fails (`I_108`) and Where `1–2`-Site Hits Its First Real Wall (`I_367`)

1. **`I_108` sharply separates `1`-site from `1–2`-site erasure (`checked` / `proved (written)`):**
   - `I_108` (`d=4, M=108, w = 0.89144 < 1, red=0`) has exact best fixed `1`-site puncture `32` (`108/32 = 3.3750 > T_HI`), and exact single-site MILP proves both `H_0` and `H_1` pass every `1`-site independent-set test at `T_LO` (`status=0`, `obj = dual = -1.68233 < 0`, `|S|=1, |N|=5`).
   - Upgrading to `2`-site erasures **immediately collapses `I_108`**: erasing `{2, 3}` on its embedded `10`-word `I_10` gives `10 * T_LO^2 - 108 = +2.0692` (exact weighted margin `+1.70790e-02`, `r_min <= sqrt(10.8) = 3.286335 < T_LO`).

2. **`I_367` is the unique small power (`d <= 5`) that provably defeats fixed `2`-site punctures (`proved (written)` + `checked`):**
   - For any full code `B ⊆ Z_7^d`, defeating every fixed `2`-site puncture at `r = vartheta_7` holds iff `|B| > vartheta_7^2 * max_{|J|=d-2} |π_J(B)|`, which is **provably forced** whenever `|B| > vartheta_7^2 * α(C_7^{d-2})`.
   - Using Lean-certified `α(C_7) = 3`, `α(C_7^2) = 10`, `α(C_7^3) = 33`:
     - `d=2`: `10 < 11.0069` (collapses).
     - `d=3`: `33 < 33.0207` (collapses).
     - `d=4`: `108 < 110.0692` (collapses).
     - **`d=5` (`I_367`): `367 > 33 * T_HI^2 = 363.2282` (exact `Fraction` proof: `sqrt(367/33) = 3.334848 > T_HI`!).**
     - (Note: for fixed `1`-site puncture, `α(C_7^4)` is only known to lie in `[108, 113]` (Lean `<= 114`), whereas `367 / vartheta_7 = 110.62`, so fixed `1`-site resistance on `I_367` is only proven modulo `α(C_7^4) <= 110`.)
   - **Word-dependent tests on `I_367` (`checked`, not globally optimal):**
     - `0` redundant sites; `w(I_367) = 0.91307 < 1`; `min |N_1| = 6`, `min |N_2| = 23` (matching `STARS.md`, which excluded all `|S| <= 4`).
     - Around the `33`-word fixed-mask `{3, 4}` subcode `s33`:
       - `0` direct `k=1` or `k=2` compatible additions (`add0 = 0`).
       - `0` `drop-1 -> add-2 (k=2)` replacements.
       - `0` `drop-2 -> add-3 (k=2)` replacements.
       - All `9` `drop-1 -> add-2 (k=1)` replacements keep `|N[S]| = 367` vs `32*T_LO^2 + 2*T_LO = 358.857` (exact scaled margin `-8.143`, all strictly negative).
       - Shrinking any single word of `s33` from `{3,4}` to `1` site uncovers at most `1` word.
     - Multi-start bitwise SA (exploratory `attack_i367.py`, `24` restarts × `20k` steps per mode) found **no** hitting selection: `best_r = 4.6456` (`k=1`), `3.6204` (`k=2`), `4.4217` (`mixed`).

3. **Pure `k=2` bound for `d=3` partial families of arbitrary length `n` (`proved (written)`):**
   - In any separated partial family with `d(x) = 3` for all `x`, a compatible `k=2` selection leaves `1` fixed site per word, so every pair must share that single site with cyclic distance `>= 2`. Thus `|S| <= 3`, and for `|S| = 3` (letters `{a, a+2, a+4}` on the common site) every word in `F` is within distance `1` or blank at that site, forcing `S ⊔ ∂S = F`.
   - Hence any `d=3` partial family of size `M >= 34` (still weight `< 1` at `T_LO` for `M in {34, 35, 36}`) blocks all pure `k=2` descents.

---

## 4. Honest Verdict & Next Step

- **Verdict:** **NO exact counterexample** to the **unrestricted** `1–2`-site `RESET.md` induction (`D_x ⊆ fix(x)`, all `d(x) >= 3`) was **proved**, and **NO** `1–2`-site descent was found on **`I_367`** (`d=5, M=367, w = 0.91307 < 1, red=0`).
  - Under **proper** erasures (`D_x ⊊ fix(x)`), **`I_10`** is already a **proved counterexample** (`r_min = 10/3 > T_HI`).
  - Under **1-site only**, **`I_108`** provably resists `H_0, H_1` and all fixed `1`-site punctures (`32`, `3.3750 > T_HI`), and **`RECYCLE`** breaks the single-site local heuristic by collapsing to `r <= 1.2083` once global word-dependent erasures are allowed.
  - Under **unrestricted `1–2`-site erasures**, **`I_367`** is the **sharpest concrete candidate counterexample** (`sqrt(367/33) = 3.334848 > T_HI` proved, `|S| <= 4` excluded by `STARS.md`, `s33` perturbation neighborhood empty, SA negative).
- **What this changes for `S1` / `Θ(C_7)`:**
  - The stronger `RESET.md` `1–2`-site universal induction (without `w > 1`) is **not a safe target to assume true without first resolving `I_367` (`|S| >= 5`)** — because `I_367` already sits in the exact regime (`M > vartheta_7^2 * α_3`) where fixed `2`-site punctures fail!
  - Either: **(a)** run a dedicated exact `wick` / branch-and-bound / SAT check on `I_367` to hunt a word-dependent `|S| >= 5` descent (`k=1,2`, e.g., `34` mixed-mask `k=2` words or `33` words covering `<= 363`), **or (b)** prove that a **higher-order / block** erasure (`|D_x| = k` growing or exploiting `w(F) > 1` on `S ⊔ ∂S`) is strictly necessary once `M / A_{d-2} > vartheta_7^2`.
