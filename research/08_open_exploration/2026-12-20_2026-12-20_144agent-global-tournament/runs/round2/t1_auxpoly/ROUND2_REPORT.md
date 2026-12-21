# Round 2 T-1 — Fresh auxiliary-polynomial / higher-order-slice-rank operation: ROUND2 REPORT

- **Workstream:** T-1 (ORD-2), `runs/round2/t1_auxpoly/`
- **Timeline:** tree `c5f2cc0dd3e255de`; tasks `r2-t1`, `reallocate`; shared task `task-16`
- **Owner/lead:** `pod1-alggeom`; **headcount 4:** `pod1-alggeom`, `p1b-w1`, `p1b-w2`, `p1b-w3`
- **Survivors:** **none** — no candidate; no all-d rate strictly below `vartheta(C7) = 3.3176672073940954`; gate v6 not run for any candidate.

## Verdict

**T-1 target not met; precise kill delivered.** Round-1's scalar `5^d` barrier *was* broken by a genuinely new all-d operation — **matrix-valued auxiliary polynomials give exact all-d optimum `(7/2)^d = 3.5^d`** — but `3.5 > vartheta(C7)` by a factor `1.054958` per copy, and this optimum coincides exactly with the closed fractional-Haemers lane (`H_f^F(C7^d)=(7/2)^d`, Bucket 16). Higher-order Hasse jets/multiplicities remain `>=5^d`. Higher-order k-variable slice-rank is provably `>=3.431078^d` for `k<=5`; for `k>=6` it would need an asymptotically ~3%-exact determination of the minimal fitting degree inside a narrow window above the Alon–Füredi floor `4d`, and exact `d=1` values (`4,10,14,20,24` for `k=2..6`) give rates `6.156205,7,7,7,7`. No candidate passes gate v6.

## Members, statuses, paths

| Agent | Thrust | Status | Candidate | Files |
|---|---|---|---|---|
| `pod1-alggeom` | k-variable slice-rank degree-window obstruction; exact Q(ρ)/Γ₇ constants; d=1 exact feasibility | killed; k≤5 obstruction + k≥6 window proved (written proof), exact d=1 checks | no | `contrib/pod1-alggeom/{script.py,output.json,submission.json,README.md}` |
| `p1b-w1` | higher-order slice-rank / partition-rank / multiplicity certificates; exact `D_min(k,1)` | killed; exact computations + claimed universal floor (proof gap flagged) | no | `contrib/p1b-w1/{script.py,output.json,submission.json,README.md,exact_dmin_snapshot.json,evidence/}` |
| `p1b-w2` | matrix-valued auxiliary polynomials, polynomial systems/ideals, regularity | killed; exact all-d optimum `(7/2)^d` proved + exact small-d minimality | no | `contrib/p1b-w2/{script.py,output.json,submission.json,README.md}` |
| `p1b-w3` | Hasse-jet higher-order vanishing, asymmetric budgets, k-var multidegrees, modules | killed; proved all-d barriers + exact computations | no | `contrib/p1b-w3/{script.py,output.json,submission.json,README.md,prior_art_round2.md,prior_art_round2_raw.txt}` |

All four `script.py` were rerun by the lead and `output.json` matched byte-identically (`pod1-alggeom` ~9.4 s, `p1b-w1` ~1 s, `p1b-w2` ~4.3 s, `p1b-w3` ~4.6 s); pure exact arithmetic, no `__pycache__`, Round-1 frozen untouched. Machine-readable aggregate: [`ROUND2_REPORT.json`](ROUND2_REPORT.json).

## Headline results

### 1. Matrix-valued auxiliary polynomials — genuine new all-d operation `(7/2)^d` (p1b-w2)

`P: F_7^d -> M_r(F_7)` with `P(0)=I_r`, `P(a)=0` for `a ∉ D_d={0,±1}^d`; block-convolution `M_P[b,a]=P(b−a)`. For independent `I`, `M_P|_I` is block-diagonal with `I_r` blocks, so `|I| <= rank(M_P)/r`.

- Explicit `d=1, r=2` example over F_7: `P(1)=U=[[5,5],[2,2]]`, `P(6)=V=[[3,2],[6,4]]`, `P(2..5)=0` gives exact `rank(M_P)=7`, ratio `7/2=3.5 < 5` (scalar). Integer lift has determinant `7^7`; rank drop is characteristic-7.
- Exact minimality for `d=1, r=2`: `rank(M_P)<=6` impossible; min rank `=7` (case split on `A=I+U+V`, all 2401 `A=0` cases enumerated: histogram `{10:49, 11:336, 12:2016}`).
- Tensor powers `P_1^{⊗d}`: `r=2^d`, `rank=7^d` ⇒ `|I| <= (7/2)^d` for all `d`; d=2 direct 196×196 rank 49, ratio `12.25=(7/2)^2`.
- Lower bound: `M_P` is an `r`-block fitting matrix of `C7^⊠d`; fractional Haemers `rank(M_P)/r >= H_f^F(C7^⊠d) = (7/2)^d` (Bucket 16, Bukh–Cox multiplicativity). Hence exact matrix-valued optimum `= (7/2)^d = 3.5^d`.
- **Verdict:** genuine all-d improvement over Round-1 scalar `5^d` (factor `(10/7)^d`), but **killed**: `3.5 > vartheta(C7)`, collapses exactly onto the closed fractional-Haemers lane.

### 2. Higher-order Hasse jets / multiplicity (p1b-w3, p1b-w1)

- **Reduced ring `F_7[x]/(x_j^7−x_j)`:** Hasse vanishing order `s>=2` on all non-edges forces `P=0` for every `d` (line restriction: univariate reduced degree ≤6 with 4 zeros of multiplicity `s`; `4s>6`). Verified ranks d=1,2: 7/7, 49/49, nullity 0. (C5 contrast: `s=2` feasible, `(t^2+1)^2`.)
- **Formal Hasse-jet translate rank** `J_s(P)[(b,δ),a]=D^δ P(b−a)`: `|I| <= rank J_s(P)`; the `δ=0` rows are the value-convolution matrix of the reduced `P`, feasible in the s=1 sense, so `rank J_s(P) >= 5^d` for all `d` (proved). Exact d=1 min jet ranks: `s=1,2,3 → 5,7,7`; product d=2 `s=1→25, s=2→49`.
- Multiplicity-s `k=2,d=1`: `D_min^{s}=4,8,12` over F_7 (`s=1,2,3`; rates `6.156205,7,7`) and `2,4,6` over F_5 (rates `3.834437,5,5`). No sub-θ.
- **Verdict: killed** (`>=5^d` or `>=H_f`).

### 3. k-variable CLP/Tao slice-rank degree window (pod1-alggeom; exact `D_min` by p1b-w1, p1b-w3)

For `P` on `(F_7^d)^k` with `P(x,...,x)≠0` and `P=0` whenever some pair difference `∉D_d`, `|I| <= srank(P) <= k·N(⌊D/k⌋)`, rate `<= Γ_7(D/(kd))`, where `Γ_7(m)=min_{0<u<=1}u^{−m}(1+u+...+u^6)`.

- **T1:** Alon–Füredi/CN gives `D>=4d` for every `k>=2`.
- **T2:** For `k<=5`, rate `>= Γ_7(4/k) >= Γ_7(4/5)=3.431078 > vartheta`. **No k≤5 total-degree slice-rank certificate can beat vartheta.**
- **T3:** A beating certificate requires `k>=6` and `D/d ∈ [k·m(L), k·m(θ))`, with `L=3.258840066218353` (certified Lean lower bound), `m(L)=0.736963866441`, `m(θ)=0.758423352857`. Windows: k=6 `[4.42178,4.55054)`, k=7 `[5.15875,5.30896)`, k=8 `[5.89571,6.06739)`, … (width `0.02146·k`).
- **T4:** Balanced Tao split is rate-optimal (max of increasing `Γ_7(D_j/d)` over allocations `ΣD_j=D`); asymmetric splitting cannot help.
- Exact `D_min(k,1)` over F_7 (p1b-w1; direct elimination k=2,3,4; exact `S_m×sign` invariant rank k=5,6; snapshot): **4, 10, 14, 20, 24** for k=2..6; over F_5: 2,6,8,12 for k=2..5. Tao symmetric rates C7: `6.156205, 7, 7, 7, 7` (all >θ).
- w3 d=1 k=3 scan: D=9 nullity 1 but no diagonal-valid; D=10 rank 221/nullity 5, 2401 diagonal-valid of 2801 projective, min support count 5.
- **Verdict:** k≤5 killed; k≥6 remains only an extremely narrow open window (not a candidate; not quotable as a bound). Exact d=1 values outside it.

### 4. Asymmetric budgets, ideals, regularity, modules (p1b-w3, p1b-w2)

- Per-coordinate boxes/weighted downsets: subsumed by Round-1 downset theorem, min `5^d` all d (exact d=1 boxes feasible iff `e>=4`, min 5; d=2 9 feasible boxes, unique min `(4,4)` size 25; d=3 `(4,4,4)` size 125).
- `I(N_d)` in the function ring is principal, generated by `P*=∏_j q(x_j)`, `dim=3^d`; Hilbert functions d=1 ranks saturate 4; d=2 saturate 40 at D=9; any scalar system collapses to `>=5^d`, any matrix system to `>=(7/2)^d`; determinant/minor/module certificates reduce to feasible scalar polynomial/minor.
- AF degree `4d`; Bezout/grid/Cayley–Bacharach rates 4–7; Fourier/Hasse local ring over F_7 (semisimple over C) gives scalar floor 5, matrix floor 7/2. All killed.

## Lead audit note: w1 Theorem 1 proof gap (NOT certified)

w1's Theorem 1 claims `srank_F(T) >= prank_F(T) >= rank_F(M) >= minrank_F(C7^d) >= (7/2)^d` for closed-clique diagonal-nonzero k-tensors with `M_{x,y}=T(x,y,...,y)`. The step `rank(M) <= prank(T)` is **not valid in general**: partition rank is the *minimum over 2-partitions* of flattening rank, and a contraction/restriction can have larger rank than `prank(T)` (outside the closed-clique class: `T=C(x,z)b(y)`, a single slice, has `srank=prank=1` but `M_{x,y}=C(x,y)b(y)` can have rank 7). The closed-clique support + diagonal-nonzero hypotheses may rescue the inequality, but no valid proof was supplied; **do not cite Theorem 1 as proved without independent (Pod 6) audit**. If true, it would imply `srank >= (7/2)^d`, hence `D/(kd) >= m(3.5) ≈ 0.835` and close the k≥6 window with rate `>=3.5 > θ`. All headline kills above except this floor are independent of it: k≤5 obstruction, the k≥6 window, exact `D_min`, Hasse-jet `>=5^d`, matrix-valued `(7/2)^d`.

## Killed ideas ledger

1. k-variable total-degree CLP/Tao slice-rank for `k<=5` — killed (`>=3.431078^d > θ`).
2. k≥6 optimistic Alon–Füredi `D=4d` rate — unattainable: requires `D/d` in narrow window above `4d`; exact d=1 `D_min` = 4,10,14,20,24 give rates `6.156,7,7,7,7`.
3. Higher-order Hasse-jet/multiplicity vanishings — killed: reduced s≥2 only P=0; formal jets `>=5^d`; k=2 multiplicity D_min 4,8,12 (rates 6.156,7,7).
4. Asymmetric per-coordinate budgets / weighted downsets / async slot splits — killed: subsumed by `5^d`, async no-go.
5. Matrix-valued auxiliary polynomials — exact `(7/2)^d` all-d optimum (new, beats `5^d`) but killed `3.5>θ`, collapses to fractional Haemers.
6. Polynomial systems/ideals/module Hilbert functions/determinant-minor certificates/Bezout/Cayley–Bacharach — killed, collapse to `>=5^d` or `>=(7/2)^d`.
7. w1 Theorem 1 universal partition-rank floor — **proof gap flagged, not certified** (see audit note).

## Round 2 bottom line

No new all-d rate below `vartheta(C7)`; no gate-v6-passing candidate. The only surviving algebraic-geometry direction is a genuinely non-scalar, non-closed-clique, non-Hilbert spectral point or a sharper tensor invariant outside the `(7/2)^d` fractional-Haemers floor; everything in the scalar/matrix auxiliary-polynomial, Hasse-jet, k-variable slice-rank and ideal/regularity families is killed above `vartheta(C7)` (or localized to the narrow k≥6 degree window, which itself needs a new construction not present here).
