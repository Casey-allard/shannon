# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — Convocation 2 Ranked Blueprint (`Move 6a / 6b / 6c`, `< 60 s` Local)
- **Why here (2026-12-23 Convocation 2, [`README.md`](research/08_open_exploration/2026-12-23_convocation2-first-principles-invention/README.md)):**
  - **Moves 1–5** closed `S2` (`r_{2->3}=0.4142<3/7`, `Z_b,Y_2,Y_3,Y_4 <= 4e-9`) and capped `(\Sigma_7, \sep)` at `3.25884409`.
  - **Deepest blind spot:** upper attacks stay `C_5`-blind (constant-order / generic `B_0=0`, missing `u_1+u_1^2=0.862937<1` & `(7)=(1+2u_1)^3`); lower attacks stay stuck on fixed finite boundary alphabets.
  - **Red-team kills:** `T1-C2-U` (`2+2` `pr`) **KILLED** by `Stage 41 Thm CS41-Class1-2x`; `T1-C2-L`'s `sum<=11` LP **fails `C_5`** (`sqrt(8)>sqrt(5)`); `T2-C2-2`'s `W^*_{ii}=x_i^{-1}` **false** (repaired to exact dual `W^*_{ii}=x_i/P_i`); `eta_n^{KKT}(s) >= c` alone does NOT block `g_n(s) = e^{-\beta n} -> 0`.
- **Ranked executable moves (`< 60 s` each, single-threaded, `N <= 343`, `< 40 MB` RAM):**
  1. **Move 6a (`S1`, `SD-KKT`) — CLOSED (`OVERALL: PASS`, `13/13`):** **KILLED / REFRAMED on `[0.65, 0.95]`** (`g_3(0.70)=0.006984<0.015`, `g_3/g_2=0.371..0.410<=0.55`; global mins are `O(1)`-cluster surgery: `C_7^2: 9+K_4`, `m_2=1/(9+4/(1+s)^2)`; `C_7^3: 31+5v`; `G_27: g_1=0` for `s>=0.70`). Transition pinned to `[u_1, 0.65]` (`Lam_3/Lam_2=1.014->1.005->0.628`).
  2. **Move 6b (`S4`, repaired `T1-C2-L`) — CLOSED (`OVERALL: PASS`, `19/19`):** `G_{C5}` (405 valid `D_5+tw` mats, zero LP) climbs `L1=3.0000->L2=3.163509->L4=3.168483` (beats `sqrt(10)`, 0-conflict in `C_7^4`), `< 3.2075/3.2237` promote bars (`lyap=4.808` loose); `C_5;Q_H` (425 LS mats) `L1=4.0000->L2=4.015320` (`< 4.50`). Not promoted to Move 7 yet.
  3. **Move 6c (`S6×S1`, repaired `T2-C2-2`) — CLOSED (`OVERALL: PASS`, `11/11`, `err=0`):** **PARK** (pure finite-size excess: `s=1` `Unif Del_adj=+0.144..+0.244` even on `U_5, P_5_deg`; for `s>=1.25` `Del_adj<0` everywhere; `P_6` hits exact zero-defect `I_45` with `Del=R_lin=0` for `s>=1.40`; `P_7` `-0.0668..-0.0829`).
- **Narrowed frontier after Move 6a–6c:** (1) `S1` phase-transition window **`s in [u_1, 0.65]`** (where Move 6a pinned `Lam_3/Lam_2 = 1.014 -> 1.005 -> 0.628 -> 0.398`); (2) higher-memory catalytic switching (`k=2` `C_5 ⊠ C_5bar ⊠ C_7^2` or growing alphabet) beyond `G_{C5} L4 = 3.168483`; (3) a fresh `S3` mechanism breaking `C_5`-blindness without `pr`/`CS41` collapse.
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
