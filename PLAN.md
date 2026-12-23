# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — Convocation 3 Ranked Blueprint (`Move 7a / 7b / 7c`, `< 60 s` Local)
- **State after 6 Moves + 3 Convocations ([`Convocation 3 README`](research/08_open_exploration/2026-12-23_convocation3-radical-mechanism-invention/README.md)):** Zero cheap upper bounds survived (`S2`, `SD-KKT [0.65,0.95]`, `Class #1..all-s pr`, local-clique/`sum(M)` LP, `P_6/P_7` Track W, `Z[u_1]` non-saturation, and Voronoi `I_V`/`E_p` are all closed/parked). Three narrow empirical pockets remain:
  1. **Move 7a + Move 8a (`S1`, CLOSED `PASS 64/64` & `114/114`):** [`Move 7a`](research/08_open_exploration/2026-12-23_move7a-s1-bulk-liquid-anatomy/README.md) · [`Move 8a`](research/08_open_exploration/2026-12-23_move8a-s1-d456-defect-gas-extensiveness/README.md) — `s=0.60` liquid is 100% `I_n`-anchored 1L `S_lt1` gas, **but** on `I_367` (`d=5`, 126-pool `deg1=8/11/15`) `5*g_5=0.0272 < 3*g_3=0.0567` and `Lam_5` drops `2.8×` to `0.0543` (`PROMOTE` failed); `L_n(0.60)` is flat `0.0124..0.0149` across `d=2..6` (`0.0069..0.0096` at `r=1.04`).
  2. **Move 7b (`S4`, CLOSED `PASS 15/15`):** [`Move 7b`](research/08_open_exploration/2026-12-23_move7b-s4-jammed-core-d6-packing/README.md) — `orb 467` (unique `stab=6`) & `orb 928` are `2`-swap rigid (`1-swap=0, strict 2->2=0`); product `deg1=0` verified; LNS keeps `467/928` frozen at `1,089` while `503×503` gains `1,091 (+2)` (record `1,120`). `deg1=0` archived (`0/126` in `I_367`).
  3. **Move 7c (`S4`, CLOSED `PASS 7/7`, PERMANENT `KILL`):** [`Move 7c`](research/08_open_exploration/2026-12-23_move7c-s4-twisted-doubling-halfgrid/README.md) — exhaustive `68.72B` `{0,1}^2` (`222` valid) + `601.6M` `2`-valued `Z_7^2` (`800` valid) + `{-1,0,1}^2` SA all cap at **`101 <= 102`** (`C_5^4` control `25`, `0` cav). **All Convocation 3 moves (`7a, 8a, 7b, 7c`) are now closed.**
- **Logical falsifier:** Any exact $p \in \mathcal{P}_n$ with $\overline{\rho}(p) \le 0.424775$ (kills $\overline{R}_{\mathrm{lin}}$ only, not $\overline{R}_{\mathrm{conv}}$ or $\overline{R}_\varphi$).

### Priority 2 — `S2` (Deprioritized After Move 2 `S2_COLLAPSE`): `exp206`/`exp211` Resolution
- **2026-12-23 Move 2 result ([`REPORT_MOVE2.md`](research/08_open_exploration/2026-12-23_move1-move2-falsifiers/REPORT_MOVE2.md)):** At **both** `d=2` and `d=3`, `core == 6blk` identically (`C_7^2: 10.302820`, `def=6.3968%`; `C_7^3: 35.549779`, `def=2.6494%`; `cl: 10.261135 -> 35.426476`). Full `d=3 k=36` dual dump proves **`Z_b, Y_2, Y_3, Y_4` are all zero (`<= 4.0e-9`)**. Continuous deficit ratio **`r_{2->3} = 0.414179 < 3/7 = 0.428571`**. `Q_H` single-power `4.000214`, `G_27` `7.000155`.
- **Action:** Stop chasing `exp206`/`exp211` lifts for all-$d$ $\Theta(C_7) < \vartheta(C_7)$; revisit only on `wick` if an explicit `d=4` ratio `r_{3->4}` or degree-4 NPA / unrestricted $\alpha^*(C_7^2)$ check is needed.

### Priority 3 — `S4`: $\vartheta$-Tightness of the 49-Vertex Quotient $Q_H$ (Equality / Lower Side)
- **Why third:** $\Theta(Q_H) = \vartheta(Q_H) \approx 5.216755$ implies $\Theta(C_7) = \vartheta(C_7)$ one-way, and `alpha(Q_H^2) = 21` is exact.
- **First experiment (`CLOSED PASS 8/8`, Move 9):** [`Move 9 README`](research/08_open_exploration/2026-12-23_move9-s2s4-qh-sq-tracial-npa2/README.md) — `Q_H^2` (`17` irrep blocks of `(C_6×C_6)wrZ_2`, max dim `106`, `SCS v3.4.0`): `core in [22.8, 24.0]` (`dual_ub(24) = -4.20e-5`, `SCS 23.5: -2.0e-5`) and `cl in [22.0, 24.0]` (**rigorous `RIG_UB(24) = -4.96e-5 < 0`** via `sum(t) <= 1/12`!). `r_{1->2}`: `core ~0.601`, `cl ~0.664` (vs `C_7` `0.414/0.441`). Next for `Q_H`: check `H_8 -> Q_H` homomorphism (`sum_v x_{u,v} == 1`) or `Q_H^3` on `wick`.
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
