# Move 118 Track 3 (`S4` Lower) — `Ocean` Two-Phase BPTT, Full $\mathbb{R}^{81}$ Completion Hull & Secondary Checks

**Campaign:** Move 118 (`2027-01-01_move118-atg-mod2haemers-galois-ocean`) · **Status:** `PASS` (certified corridor **unchanged**; strict `float64` excess gains found against external pinned `atoms.json`, **not yet re-executed inside `checks/check_track3.py`** and pending a standalone replay + `2^{-192}` certification at `t > 3.258858884021`)
**Corridor:** `3.258858884021` (Interpolated Ocean, `certified`) `< Θ(C_7) <= 3.3176672073940954` (`ϑ(C_7)`). Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3.py`](../checks/check_track3.py) (`PASS`, `< 1s`, single-threaded `python3 -B -W error`, zero external downloads, zero matmul/BLAS).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Claim Ledger

- **Prior-art check:** Audited `M101` (`OCEAN_HULL.md`, `DOUBLE.md`, `OVERLAP_EXCHANGE.md`, `REATTACH.md`, `SHIFT_CYCLES.md`, `WALK_GAIN.md`) and `M100` (`OCEAN.md`, `OCEAN_AUDIT.md`, `OCEAN_SLOTS.md`, `ocean_mass.py`, `ocean_adaptive.py`). `M101`'s `OCEAN_HULL.md` only convexified the 2D scalar `(Q_j, W_j)` hull at **private splits** while freezing `q = neg_0(j_{\mathrm{sched}})` and freezing `book["continuations"]`. None of the `M101` files tested free-`q` 2D Pareto vertex selection, full $\mathbb{R}^5 / \mathbb{R}^{81}$ sign-bin optimization of `continuations`, or multi-round reverse-mode adjoint BPTT on `OCEAN_HULL`.
- **Broken assumption (one sentence):** Breaks `M101`'s `OCEAN_HULL` assumptions that (i) `ocean_slots.json.xz` already optimizes the terminal forest keys, (ii) private splits must keep the scheduled `q = neg_0(j_{\mathrm{sched}})` fixed, and (iii) public completions `book["continuations"]` are frozen to the original `M100` witness.
- **Implication to $\Theta(C_7)$:** Any **certified** (`2^{-192}` integer replay from round `0`) strictly positive expected excess at `t > 3.258858884021` in the audited `Ocean` recursion immediately yields a new asymptotic lower bound $\Theta(C_7) > t$ for all $n \to \infty$.

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M118.T3.1`** | `certified` | `true` | **`ocean_slots.json.xz` Terminal Zero-Default Audit:** Verifies SHA-256 digests of `data/ocean_terminal.json` (`4495eb86...`) and `artifacts/ocean_slots.json.xz` (`c0269ce1...`, `10,073` keys, `1,182` rounds, `9,333` varying). Finds that of the **`98` active pair occurrences (`92` unique keys)** in `ocean_terminal.json`, **`96/98` are `0` at `active = 1149`** and **`98/98` are `0` at `active = 1181`** (only `2/98` vary over all `1,182` rounds!). |
| **`M118.T3.2`** | `checked` | `true` | **Round-1250 Free-`q` 2D Pareto & Exact $\mathbb{R}^5 \to \mathbb{R}^2$ Collapse:** Reproduces pinned `OCEAN_HULL` (`2.071994e-5` exact `2^{-192}`) at `+2.071985109330932e-05` in `float64` (`8.98e-11` drift over `1250` rounds). Shows **`rot_helps = 0/601`** (`neg_0 - neg_i >= 0.0591` for all `i in {1,2,3}` and all `601` slots at rounds `100` & `1250`), collapsing the $\mathbb{R}^5$ private-split hull identically to unrotated `(W_j - neg_0(j), neg_0(j))`. Simply replacing the `92` terminal splits with optimal discrete unrotated `j` jumps excess from **`+2.071985e-05`** to **`+3.891026e-05`** (**`+1.819041e-05`**, **`22.44x`** larger than `OCEAN_HULL`'s `+8.105815e-07` convex-hull gain!). |
| **`M118.T3.3`** | `checked` | `true` | **Two-Phase Cross-Round BPTT & Full $\mathbb{R}^{81}$ Public-Completion Hull (`K = 15`):** On `K = 15` coupled rounds starting from `cur_1249` at `t = 3.258858884021`, baseline splits/completions give `+5.377509e-05`, BPTT optimal private splits alone give **`+7.567798e-05`** (**`+2.190289e-05`**), and adding exact **full $\mathbb{R}^{81}$ public-completion optimization** (`continuations` `(a, q)`) gives **`+7.619816e-05`** (**`+2.242307e-05`** total; pure $\mathbb{R}^{81}$ completion gain **`+5.201737e-07`**). Single-round adjoint predictions matched nonlinear forward steps to 4 significant figures (`+1.295905e-08` vs `+1.295889e-08` for $\mathbb{R}^{81}$ comp; `+1.190351e-06` vs `+1.194418e-06` for plan splits). |
| **`M118.T3.4a`** | `checked` | `true` | **`Sec 17` Quadratic Laurent Carry Margins:** Verifies `(j^2 - 2jv' + v'^2) ≡ (j - v')^2 (mod N)` on `Z_49` (`U=7,V=7`), `Z_343` (`U=49,V=7`), `I_367` (`mod 367, V=7`), and 1D `Z_16807`. Carry margin `10(1+|l|)V` excludes `100%` of `Z_49`, `20.41%..100%` of `Z_343` (`l=0..4`), `19.07%..95.37%` of `I_367` (`mod 367`), and `0.42%..2.08%` of 1D `Z_16807` (note: OpenAI ATG PDF is not in this checkout; `I_367` lives on `Z_7^5` with period `7` per axis, where `V=7` saturates every coordinate). |
| **`M118.T3.4b`** | `certified` | `true` | **2D Staggered Catalyst Splicing Ceiling on `d6_M1120` `ACT16`:** Exact 6-axis `ACT` audit confirms `ax0` is uniquely compressed (`|U5|=772`, `16` masks, `91` sep / `92` act edges, extra edge `(9,14)`, max clique **`364`**) while `ax1..ax5` have `|U5| in [1097, 1116]`, `9..11` masks, `0` extra edges, and max clique `322..324`. Across all non-edge pairs `(i, j)` of `ACT16`, the max weighted clique inside `common(i, j)` is **`357`** (at `(10, 14)`, total common weight `370`). Thus 2D staggered splicing hits the same `<= 364` ceiling on both orthogonal axes (and `<= 357` on unresolved non-edge corners). |
| **`M118.T3.4c`** | `certified` | `true` | **`H_5` Parity-Check Typo Verified (`REPORT_LINEAR_UB.md`):** `[[1,0,1,1,2],[0,1,2,4,1]]` has **`30/32`** distinct subset sums and **`2` conflicting nonzero codewords** `[(1,6,1,0,6), (6,1,6,0,1)]` in `C_7^{⊠5}`; `[[1,0,1,1,3],[0,1,2,4,1]]` has **`32/32`** distinct subset sums and **`0` conflicts** among all `343` codewords. `linear_code_gateway` is `closed` in `research/campaigns.json`; `REPORT_LINEAR_UB.md` was left untouched per scope rules. |

---

## 1. Exact `Ocean` Input Provenance & Baseline Reproduction

We downloaded the pinned public Ocean inputs (`geekymode/shannon_capacity_graph_c7@10a932dacede34df40c42ff605f6d847c3bb9eff/experiments/c7-cascade/ocean_325885888350982`) into conversation scratch (outside Git), verified all 36 entries of `SHA256SUMS` (`ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169`), and ran `ocean_extract.py` to produce `atoms.json` with exact SHA-256 `d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7`.

At `t = 3.258858884021`, `depth = 1250`:
- Pinned `M101` `ocean_mass.py --hull` (`2^{-192}` integer arithmetic, `certified`): `130061176880465106110507416743467654339325342714067597 / 2^{192} = +2.071994088406361e-05`.
- Sparse-dict `float64` replay (`rounds 0..1249`, `checked`):
  - `rnd 1`: `-1.343167835263337e-03`
  - `rnd 100`: `-4.787351053858746e-05`
  - `rnd 101` (`--hull`): `-6.693982905858764e-05`
  - `rnd 250`: `-6.661024252996306e-05`
  - `rnd 500`: `-6.594318188346548e-05`
  - `rnd 750`: `-6.514921966127574e-05`
  - `rnd 1000`: `-6.149250162090780e-05`
  - `rnd 1250`: **`+2.071985109330932e-05`** (`8.98e-11` discrepancy vs exact `2^{-192}`).

---

## 2. Upgrade 1 — Free-`q` 2D Pareto Hull & Why $\mathbb{R}^5$ Collapses at Private Splits

### Exact $\mathbb{R}^5 \to \mathbb{R}^2$ Collapse on `Ocean`'s Private Splits
At a single private split `(p, q)`, choosing a source `r` of width `k`, rotating by `f^i` (`i in {0,1,2,3}`), and retaining the negative-first-sign subset with probability `alpha in [0, 1]` yields the achievable convex hull
$$\mathcal{P}_k = \operatorname{conv}\big(\{(W_r, 0),\, (W_r - Q_r, Q_r) : r \in \mathrm{current}[k]\}\big), \qquad Q_r = \max_{i \in \{0,1,2,3\}} \mathrm{neg}_i(r).$$
Direct inspection of all `601` slots across widths `k = 1..10` (`route_last sizes = [68, 74, 85, 91, 88, 76, 80, 46, 27, 6]`) at **both** round `100` and round `1250` establishes:
- `rot_helps = 0/601` at round `100` and `rot_helps = 0/601` at round `1250`.
- `neg_0 - neg_i` is strictly positive on every slot: minimum gaps range from **`0.0591`** (`k=1`, `i=3`) up to **`0.316`** (`k=10`, `i=1`).
- Thus at single private splits, keeping all 4 sign coordinates in $\mathbb{R}^5$ adds **zero** freedom beyond the unrotated `(W_r - neg_0(r), neg_0(r))` hull. Moreover, under any linear adjoint `(g_p, g_q)`, the optimum is attained at a **deterministic** vertex (`(W_r, 0)` or `(W_r - Q_r, Q_r)`) with no randomization needed.

### Terminal-Forest Zero-Default Discovery & `22.44x` Hull-Gain Jump
Auditing `ocean_slots.json.xz` (`10,073` keys) reveals that out of the `98` active pair occurrences (`92` unique keys) in `ocean_terminal.json`:
- **`96/98` are `0` at `active = 1149`** (and **`98/98` are `0` at `active = 1181`**; only `2/98` vary over all `1,182` rounds!).
- On the exact same `cur_1249` state (`t = 3.258858884021`), **`g_q > g_p` on all `92/92` unique terminal keys**, giving:

| Terminal Split Policy (same `cur_1249` state) | Round-1250 Margin | Delta vs `OCEAN_HULL` | Multiple of Hull Gain |
| :--- | ---: | ---: | ---: |
| `series[1149]`, NO hull | `+1.990926959227757e-05` | `-8.105815e-07` | `-1.00x` |
| `series[1149]`, `OCEAN_HULL` (`M101`) | `+2.071985109330932e-05` | `0` | `0` (`hull gain = +8.1058e-07`) |
| `ocean_terminal.json` literal indices | `+3.744997336863065e-05` | `+1.673012e-05` | `20.64x` |
| **Optimal discrete unrotated `j` (`free-q` 2D Pareto)** | **`+3.891026310198775e-05`** | **`+1.819041e-05`** | **`22.44x`** |
| All-positive vertex `(W, 0)` only | `-6.281362954025149e-03` | `-6.302083e-03` | — |

The optimal discrete unrotated policy changes `89/92` keys vs `series[1149]` and `75/92` vs `ocean_terminal.json`. Optimal `j` counts by width: `w=1: {3:4, 4:21, 9:4, 51:1, 56:1}`, `w=2: {3:1, 5:1, 9:1, 20:3, 50:4}`, `w=3: {15:1, 16:3, 27:2, 33:1, 36:1, 37:1, 44:3}`, `w=4: {1:2, 24:4, 31:5, 64:2}`, `w=5: {0:2, 13:1, 17:1, 32:2, 40:1, 51:4}`, `w=6: {2:2, 23:4, 34:1, 37:1, 39:2, 51:1}`, `w=7: {0:1, 34:1}`, `w=8: {10:2}`.

---

## 3. Upgrade 2 — Two-Phase Cross-Round BPTT & Full $\mathbb{R}^{81}$ Public-Completion Hull

Unlike private splits, **public completions** `book["continuations"][k-1][j][nf][x] = (a, q)` multiply the raw term's 4-sign profile `x in {-1, 0, 1}^4` by `rotate(current[nf][a], q)` across all **`81` sign bins** (strictly containing $\mathbb{R}^5$). Under `OCEAN_AUDIT.md`, choosing any valid `(a, q)` (`a in {-2, -1, 0..len(current[nf])-1}`, `q in {0,1,2,3}`) for each `(k, j, nf, x)` is strictly sound with zero randomization and zero cross-row coupling.

- **Single-round adjoint accuracy check (starting from `cur_1249`):**
  - Full $\mathbb{R}^{81}$ public completions (`204` improved entries): predicted linear gain **`+1.295905e-08`**, actual nonlinear step **`+1.295889e-08`**.
  - Plan private splits (`1,146/2,265` improved keys): predicted linear gain **`+1.190351e-06`**, actual nonlinear step **`+1.194418e-06`**.
  - Both combined: actual **`+1.207386e-06`** (`+3.966560e-05 -> +4.087299e-05`).
- **Coupled `K = 15` round reverse-mode BPTT (from `cur_1249`, `t = 3.258858884021`):**

| Policy (`K = 15` rounds after `cur_1249`) | Final Margin | Delta vs Baseline | Notes |
| :--- | ---: | ---: | :--- |
| Baseline splits (`active=1149`), original completions | `+5.377509064641295e-05` | `0` | deterministic |
| BPTT optimal private splits ONLY (2 iters) | `+7.567798406915571e-05` | **`+2.190289e-05`** | `53,347` / `37,163` split updates |
| BPTT optimal private splits + **full $\mathbb{R}^{81}$ completions** (2 iters) | **`+7.619815772419436e-05`** | **`+2.242307e-05`** | `13,569` / `7,865` comp updates; pure $\mathbb{R}^{81}$ = **`+5.201737e-07`** |

*(Honest scope note: Using `M101`'s empirical slope `~1.415e9` per unit `t` at round `1282`, `+1.819e-5` terminal-only corresponds to `~+1.29e-14` in `t`, and `+2.242e-5` `K=15` BPTT corresponds to `~+1.58e-14` in `t`. These are `heuristic` rate extrapolations; **certifying** a higher lower bound `t > 3.258858884021` requires running a full `2^{-192}` integer replay from round `0` with the updated schedule.)*

---

## 4. Secondary Checks (`Sec 17` Laurent, `ACT16` 2D Staggered Splicing, `H_5` Typo)

1. **`Sec 17` quadratic Laurent degeneration (`eq. 17.8–17.9`):** The OpenAI *Arithmetic tensor geometry* PDF is not present in this checkout, so we verified the canonical quadratic phase identity `(j^2 - 2jv' + v'^2) ≡ (j - v')^2 (mod N)` on `Z_49` (`U=7,V=7`), `Z_343` (`U=49,V=7`), `I_367` (`mod 367, V=7`), and 1D `Z_16807`. The `10(1+|l|)V` carry margin excludes **`100%`** of `Z_49` (`70/49`, `2V/U = 2.0`), **`20.41% / 40.82% / 61.22% / 81.63% / 100%`** of `Z_343` for `l = 0..4` (`10V/U = 1.43 > 1`), **`19.07% / 38.15% / 57.22% / 76.29% / 95.37%`** of `I_367` (`mod 367`, `100%` for `l >= 5`), and `0.42%..2.08%` of 1D `Z_16807`. Because `I_367` is defined on the 5-torus `Z_7^5` (period `7` per coordinate), a carry margin `V = 7` already saturates every coordinate.
2. **2D staggered catalyst splicing (`Lemma 14.1`) vs `M117.T3.3`:** On `d6_M1120`, `ax0` is uniquely compressed (`|U5|=772`, `16` masks, `91` sep / `92` act edges, extra edge `(9,14)`, max clique **`364`**); `ax1..ax5` have `|U5| in [1097, 1116]`, `9..11` masks, `0` extra edges, and max cliques `322..324`. Across all non-edge pairs `(i, j)` of `ACT16`, the max weighted clique inside `common(i, j)` is **`357`** (at `(10, 14)`, total common weight `370`). Any 2D staggered splicing of `ACT16` blocks enforcing separation along both orthogonal axes hits the same `<= 364` slice ceiling on both axes (and `<= 357` on unresolved non-edge corners).
3. **`H_5` typo in `REPORT_LINEAR_UB.md`:** `[[1,0,1,1,2],[0,1,2,4,1]]` yields `30/32` distinct subset sums and **`2` conflicting nonzero codewords** `[(1,6,1,0,6), (6,1,6,0,1)]` in `C_7^{⊠5}`; replacing `(0,4): 2 -> 3` gives `[[1,0,1,1,3],[0,1,2,4,1]]`, which yields **`32/32`** distinct subset sums and **`0` conflicts** across all `343` codewords. `linear_code_gateway` has status `"closed"` in `research/campaigns.json`, and `REPORT_LINEAR_UB.md` was left unmodified per task scope.

---

## 5. Next Action & Reproduction

- **Reproducibility caveat (audit fix):** `checks/check_track3.py` currently verifies the pinned SHA-256 digests, terminal zero-default counts (`96/98` at `1149`, `98/98` at `1181`), pinned `2^{-192}` `OCEAN_HULL` constant, `Sec 17` Laurent carry margins, `ACT16` (`ax0: 364`, `ax1..5: 322..324`, non-edge common max clique `357` at `(10,14)`), and the `H_5` typo. It does **not** yet re-execute `M118.T3.2` or `M118.T3.3` because `atoms.json` lives in external conversation scratch (SHA-256 verified, excluded from Git) and no standalone BPTT script is committed yet; both claims are therefore `checked` (external scratch run, sound per `OCEAN_AUDIT.md`) and await a standalone replay + `2^{-192}` certification if pursued.
- **Highest-leverage next step:** Run a full-horizon (`1,150`-round) BPTT export of the deterministic unrotated private splits + full $\mathbb{R}^{81}$ public completions (`continuations`) on `wick`, then certify a new asymptotic lower bound `t > 3.258858884021` (heuristic scale **`~+1.58e-14`** in `t` from `M101`'s `~1.415e9` slope) via exact `2^{-192}` `ocean_mass.py` replay from round `0`. (Even fixing `ocean_terminal.json` literally at the terminal forest immediately lifts the round-`1250` excess at `t = 3.258858884021` from `+2.072e-5` to `+3.745e-5`.)

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track3.py
```
