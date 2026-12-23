# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — `S1`: $S_n$-Averaged `R_lin^{(2 ln 2)}` & Exact $w_{\mathrm{eff}}(p)$ Persistence Bound via `k_3(\xi)=1`
- **Why first:** **2026-12-23 Move 3b (`OVERALL: PASS`, [`2026-12-23_move3b-rlin-anneal-and-fk-curve/`](research/08_open_exploration/2026-12-23_move3b-rlin-anneal-and-fk-curve/README.md))** showed that **all `R_2<0` counterexamples at `n=12` are pure ordering artifacts**: under exact $S_n$-averaging, `R_2_avg = +0.472..0.488`, `R_lin_avg = +0.476..0.493`, **`rho_avg = 0.508..0.539` (`+0.083` above `0.424775`)**, and the monotone normalized curve `f_p(k)/f_p(0)` collapses onto one shape with **`w_eff = 0.333..0.352`**. The exact **`k_3(\xi)=1` Fourier identity** (`<= 7.77e-16`) proves $\mathbb{E}_q[\alpha_i] \le \frac{2u_1}{1+2u_1} = 0.526048$ on all of $\mathcal{P}_n$, reducing $\Theta(C_7) < \vartheta(C_7)$ (for symmetric $p$) to proving $w_{\mathrm{eff}}(p) > 0.3508$ (or $> 0.285$ at $\bar\alpha \approx 0.34$).
- **Next experiment:** Stress-test **`w_eff(p)` and `rho_avg`** on higher-rank hitting crystals closer to the zero-gap threshold $r/n \to \frac{\ln(7/\vartheta)}{\ln 7} = 0.383705$ (e.g. `n=13..15, r=5`, `n=16..18, r=6, 7`) and test a Fourier/hypergraph lower bound on $w_{\mathrm{eff}}(p)$!
- **Logical falsifier:** Any exact $p \in \mathcal{P}_n$ with $\overline{\rho}(p) \le 0.424775$ (kills $\overline{R}_{\mathrm{lin}}$ only, not $\overline{R}_{\mathrm{conv}}$ or $\overline{R}_\varphi$).

### Priority 2 — `S2` (Deprioritized After Move 2 `S2_COLLAPSE`): `exp206`/`exp211` Resolution
- **2026-12-23 Move 2 result ([`REPORT_MOVE2.md`](research/08_open_exploration/2026-12-23_move1-move2-falsifiers/REPORT_MOVE2.md)):** At **both** `d=2` and `d=3`, `core == 6blk` identically (`C_7^2: 10.302820`, `def=6.3968%`; `C_7^3: 35.549779`, `def=2.6494%`; `cl: 10.261135 -> 35.426476`). Full `d=3 k=36` dual dump proves **`Z_b, Y_2, Y_3, Y_4` are all zero (`<= 4.0e-9`)**. Continuous deficit ratio **`r_{2->3} = 0.414179 < 3/7 = 0.428571`**. `Q_H` single-power `4.000214`, `G_27` `7.000155`.
- **Action:** Stop chasing `exp206`/`exp211` lifts for all-$d$ $\Theta(C_7) < \vartheta(C_7)$; revisit only on `wick` if an explicit `d=4` ratio `r_{3->4}` or degree-4 NPA / unrestricted $\alpha^*(C_7^2)$ check is needed.

### Priority 3 — `S4`: $\vartheta$-Tightness of the 49-Vertex Quotient $Q_H$ (Equality / Lower Side)
- **Why third:** $\Theta(Q_H) = \vartheta(Q_H) \approx 5.216755$ implies $\Theta(C_7) = \vartheta(C_7)$ one-way, and `alpha(Q_H^2) = 21` is exact.
- **First experiment:** Apply the exact-$\mathbb{Q}$ 3-color tracial toolset (Bucket 49) to $Q_H$ and $Q_H^2$ (`alpha_q(Q_H^2)` vs `21` vs `27.21`), while checking whether $H_8 \le C_7$ constrains $Q_H$.
- **Logical falsifier:** Any multiplicative bound below $\vartheta(Q_H)$ refutes $\Theta(Q_H) = \vartheta(Q_H)$ **only** — it does **not** prove $\Theta(C_7) < \vartheta(C_7)$ (the implication is strictly one-way: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$).

### Priority 4 — `S3` & `S6` (High-Upside Structural Swings)
- **`S3` (Global Vrana point):** Do **not** launch numeric sweeps unless a written definition explicitly breaks **all three** of Bucket 16 (submodular rank), Bucket 38 (sub/super-PSD sandwich), and Bucket 39 (finite positive-map factorization), then immediately passes `scripts/calibration_suite.py` + `P_6 = 3` + `H_8 = 3.301694`.
- **`S6` (Track W × Bucket 49):** Test whether weighted/type-restricted synchronous 3-color tracial NPA-2 drops below Marton's $\lambda(C_5, P)$ on any non-uniform rational $P$ on $C_5$.

### Priority 5 — `S5` (Boundary Closures)
- Resolve Bucket 44's coupled $\vartheta_3^{S_3}$ proof gap (`d=4: 119.5367`), and keep unrestricted $\alpha^*(C_7^{\boxtimes 2}) \in \{10, 11\}$ scoped cleanly as a degree-4 NPA / $m=11$ POVM boundary problem.

## 2. How Every New Campaign Must Start

1. Query `python3 -B scripts/atlas_query.py --search "<primitives>"` and `python3 -B scripts/archive_search.py "<concepts AND primitives>"`.
2. Create the folder via `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`.
3. Name in the README **which closed Bucket(s) and assumption(s) it breaks**.
4. Verify locally single-threaded (light compute, `< 40 MB` RAM; send heavy SDP/SAT jobs to remote `wick` if authorized) and verify independently with zero shared code (`python3 -B -W error`).
5. Update [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) (one concise state change, never a diary), [`docs/OBSTRUCTION_MATRIX.json`](docs/OBSTRUCTION_MATRIX.json) (if a bucket/seam changes), commit, and push to `origin/main`.
