# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — Convocation 4 Ranked Blueprint (`Move 10 / Move 11`, `< 60 s` Local)
- **State after Moves 7a–9 + Convocation 4 ([`Convocation 4 README`](research/08_open_exploration/2026-12-23_convocation4-post-move9-first-principles/README.md)):** Step 19 `Thm D2` arrow fixed (`P* <= H_6[w] <= C_7^5` is a lower-bound sandwich, `3.2589102 > C23`); exact MILP chain **`H_8 <= C_7 <= Q_H`** verified (`0.06 s`). Both `R_lin_avg` (`minG_lin=0.0419..0.0608/c`) and `R_phi` (A1's `A_phi` alarm: `0.0304..0.0594/c` on `P_2, P_3, I_33 s=0.560`) lose `1.7×–3.4×` more than the full corridor gap `0.017890` near `u_1`. Move 8a's `I_n`-only `L_n(s)` was strictly local at `r=1.04, 1.0812`, while `I_367` genuinely crosses below `0.4L_2 + 0.6L_3` inside `(0.5772, 0.6000)`.
  1. **Move 10 (CLOSED `PASS 82/82`, `INTERMEDIATE`, `S1`):** [`Move 10 README`](research/08_open_exploration/2026-12-23_move10-s1-multiseed-ln-envelope/README.md) — Global multi-seed `L_n*(r)` (`d=2..6, r=1.005..1.12`, `C_5: 2.2e-16`, `Fekete: 1.9e-16`): `p_2*` bulk (`supp=16..21, Lam_2*(1.005)=0.1885`) protects `d=4` (all `r`), `d=5` (`r<=1.06`), `d=6` (`r<=1.081`). Sharp 1st-order `I_n`-gas crossings: `d=5` `s in (0.5883,0.6000)` (`Lam: 0.164->0.055`), `d=6` `s in (0.6000,0.6216)` (`Lam: 0.150->0.052`, `L_6(1.12)=0.01596`). *(Missed `Lam>=0.20` cutoff narrowly at `0.1885`; optional `wick`: `d=7 I_{3686}` crossing.)*
  2. **Move 11a + Move 11b (CLOSED `PASS 24/24` & `32/32`, `S4 × S6`):** [`Move 11a README`](research/08_open_exploration/2026-12-23_move11a-s4-qh-minrk-decision/README.md) (**proved `minrk_{F_2,F_3}(Q_H) >= 6`** exact on `45v`; `R` cliff `r=5:0.842, r=6:0.749, r=7:1.17e-5`) · [`Move 11b README`](research/08_open_exploration/2026-12-23_move11b-s4s6-weighted-c5-plov-types/README.md) (`C_5[q]^2` `vartheta_3^{S_3}` matches exact `alpha_w = 5, 25, 65, 134753, 112289` across all 5 weights; `n=5..7` `C_5^n[T_P]` atlas: `U5: a=25<vt=30, P6: 45, P7a: 63, P7b>=71, P7c>=82`). **All Convocation 4 moves (`10, 11a, 11b`) are closed — ready for Convocation 5 or `wick` escalation (`d=7 I_{3686}`, `Q_H 45v F_5`, `C_5[q]^3`).**
  3. **Closed Convocation 3 moves (`7a, 8a, 7b, 7c`):** [`Move 7a`](research/08_open_exploration/2026-12-23_move7a-s1-bulk-liquid-anatomy/README.md) · [`Move 8a`](research/08_open_exploration/2026-12-23_move8a-s1-d456-defect-gas-extensiveness/README.md) · [`Move 7b`](research/08_open_exploration/2026-12-23_move7b-s4-jammed-core-d6-packing/README.md) · [`Move 7c`](research/08_open_exploration/2026-12-23_move7c-s4-twisted-doubling-halfgrid/README.md) (all verified and pushed).
- **Logical falsifier:** For `S1`, any zero-loss bound on `H(p) - n ln vartheta >= cn` (or `L_n*(s)` uniform positive slope as `s -> u_1+` via Fekete envelope) proves `Theta(C_7) < vartheta(C_7)`; do NOT retry `R_lin_avg`, naive polymatroidal `TC`, `q/|q|`, or `H_f(C_5[q])`.

### Priority 2 — `S2` (Deprioritized After Move 2 `S2_COLLAPSE`): `exp206`/`exp211` Resolution
- **2026-12-23 Move 2 result ([`REPORT_MOVE2.md`](research/08_open_exploration/2026-12-23_move1-move2-falsifiers/REPORT_MOVE2.md)):** At **both** `d=2` and `d=3`, `core == 6blk` identically (`C_7^2: 10.302820`, `def=6.3968%`; `C_7^3: 35.549779`, `def=2.6494%`; `cl: 10.261135 -> 35.426476`). Full `d=3 k=36` dual dump proves **`Z_b, Y_2, Y_3, Y_4` are all zero (`<= 4.0e-9`)**. Continuous deficit ratio **`r_{2->3} = 0.414179 < 3/7 = 0.428571`**. `Q_H` single-power `4.000214`, `G_27` `7.000155`.
- **Action:** Stop chasing `exp206`/`exp211` lifts for all-$d$ $\Theta(C_7) < \vartheta(C_7)$; revisit only on `wick` if an explicit `d=4` ratio `r_{3->4}` or degree-4 NPA / unrestricted $\alpha^*(C_7^2)$ check is needed.

### Priority 3 — `S4`: $\vartheta$-Tightness of the 49-Vertex Quotient $Q_H$ (Equality / Lower Side)
- **Why third:** $\Theta(Q_H) = \vartheta(Q_H) \approx 5.216755$ implies $\Theta(C_7) = \vartheta(C_7)$ one-way, and `alpha(Q_H^2) = 21` is exact.
- **First experiment (`CLOSED PASS 8/8`, Move 9):** [`Move 9 README`](research/08_open_exploration/2026-12-23_move9-s2s4-qh-sq-tracial-npa2/README.md) — `Q_H^2` (`17` irrep blocks of `(C_6×C_6)wrZ_2`, max dim `106`, `SCS v3.4.0`): `core in [22.8, 24.0]` (`dual_ub(24) = -4.20e-5`, `SCS 23.5: -2.0e-5`) and `cl in [22.0, 24.0]` (**rigorous `RIG_UB(24) = -4.96e-5 < 0`** via `sum(t) <= 1/12`!). `r_{1->2}`: `core ~0.601`, `cl ~0.664` (vs `C_7` `0.414/0.441`). Next for `Q_H`: check `H_8 -> Q_H` homomorphism (`sum_v x_{u,v} == 1`) or `Q_H^3` on `wick`.
- **Logical falsifier:** Any multiplicative bound below $\vartheta(Q_H)$ refutes $\Theta(Q_H) = \vartheta(Q_H)$ **only** — it does **not** prove $\Theta(C_7) < \vartheta(C_7)$ (the implication is strictly one-way: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$).

### Priority 4 — `S3` & `S6` (High-Upside Structural Swings)
- **`S3` (Global Vrana point):** Do **not** launch numeric sweeps unless a written definition explicitly breaks **all three** of Bucket 16 (submodular rank), Bucket 38 (sub/super-PSD sandwich), and Bucket 39 (finite positive-map factorization), then immediately passes `scripts/calibration_suite.py` + `P_6 = 3` + `H_8 = 3.301694`.
- **`S6` (Track W × Bucket 49):** Test whether weighted/type-restricted synchronous 3-color tracial NPA-2 drops below Marton's $\lambda(C_5, P)$ on any non-uniform rational $P$ on $C_5$. *(Erratum fixed 2026-12-23: Step 19 Thm D2 proves $P^* \le H_6[w] \le C_7^{\boxtimes 5}$, so equality gives the lower bound $\Theta(C_7)\ge 3.2589102 > \mathrm{C23}$, while strict inequality seals $H_6$ and gives a non-$\vartheta$ Vrana spectral point on $C_5[q]$ — not directly $\Theta(C_7) < \vartheta(C_7)$; $T_{P_6}$ already has $\vartheta=\alpha=45$.)*

### Priority 5 — `S5` (Boundary Closures)
- Resolve Bucket 44's coupled $\vartheta_3^{S_3}$ proof gap (`d=4: 119.5367`), and keep unrestricted $\alpha^*(C_7^{\boxtimes 2}) \in \{10, 11\}$ scoped cleanly as a degree-4 NPA / $m=11$ POVM boundary problem.

## 2. How Every New Campaign Must Start

1. Query `python3 -B scripts/atlas_query.py --search "<primitives>"` and `python3 -B scripts/archive_search.py "<concepts AND primitives>"`.
2. Create the folder via `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`.
3. Name in the README **which closed Bucket(s) and assumption(s) it breaks**.
4. Verify locally single-threaded (light compute, `< 40 MB` RAM; send heavy SDP/SAT jobs to remote `wick` if authorized) and verify independently with zero shared code (`python3 -B -W error`).
5. Update [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) (one concise state change, never a diary), [`docs/OBSTRUCTION_MATRIX.json`](docs/OBSTRUCTION_MATRIX.json) (if a bucket/seam changes), commit, and push to `origin/main`.
