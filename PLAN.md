# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — `S1` (Non-2-Point `B_1` / S-Curve Inflection) vs. `S4` (`G_{C5}` JSR Push) vs. `S3` New Functional
- **Why here:**
  - **Move 3a–3c + Move 4 (`OVERALL: PASS`):** `R_lin_avg^{(2 ln 2)} > 0` survives all tested crystals (`n<=24`), coset mixtures, `I_10`/`I_33` projections, and off-face `s in [u1, 0.90]` (`C_7^3`: `rho/crit: 1.270 -> 9.475`); 2-pt `Lambda_min = 0` and pairwise `k=0->1` tangent fails on `n>=6` S-curves (`15.6–25.7%` overshoot); crystal `E1/nonDC` & `B1/E1` collapse to `0.059/0.022` (`n=12`).
  - **Move 5 (`S4` JSR, `OVERALL: PASS`, `25/25`):** `th_w(H_7; R170)^{1/170} = 3.25884409` (`4.02e-6` above `C_2`) caps the $(\Sigma_7, \sep)$ orbit and `Cycle24A` `hetGao` is asymptotically capped at $\lambda_J$, **but** `G_{C5} = C_5 ⊠ C_5bar ⊠ C_7` (`k=1`) **refuted `stage22`'s `JSR=3.0` claim** via explicit 0-conflict `L=2` switching (`3.073471` saved / `3.162278 = sqrt(10)` `Aut`-closed, `lyap_ub = 3.268738`).
- **Next experiments (pick one):** (a) **`S1`:** attack `B_1/(2u_1 n) < 1 - c` or the `k/n = 0.17..0.25` inflection of `f_p(k)` using non-2-point constraints; (b) **`S4` (`G_{C5}` JSR lower-bound engine):** run deeper `G_{C5}` harvesting + `L <= 8` / invariant-polytope JSR (and `k=2` `C_5 ⊠ C_5bar ⊠ C_7^2` on `wick`) to test whether `JSR(M(C_5))` beats `3.258841`; (c) **`S3`:** invent a brand-new global Vrana functional breaking Buckets 16 + 38 + 39 simultaneously.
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
