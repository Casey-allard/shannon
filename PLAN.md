# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **50 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — Cross-Angle `S2 × S1`: Extract the Exact-$\mathbb{Q}$ 3-Color Tracial Dual Structure (`exp206`/`exp211`)
- **Why first:** Bucket 49 ([`2026-12-21_quantum-alphaq-c7-exact-certs/`](research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/README.md)) proved in exact $\mathbb{Q}$ that $\alpha_{qc}(C_7^{\boxtimes 2}) = 10$ and $\alpha_{qc}(C_7^{\boxtimes 3}) \le 35 < \vartheta(C_7^{\boxtimes 3})$. **2026-12-23 convocation update:** `exp206` (`d=2`) collapses strictly to the 2-block signed-$T$ core `(M_a, G_1, lam_sum, lam_row)` of classical $\vartheta_3^{S_3}$ (`Z_b, Y_2, Y_3, Y_4` drop out; deficits `9.15% -> 4.16%`, ratio `0.454` vs `3/7 = 0.429`), while `Alpha-Audit`'s lift violates `lam_row` and `G_2`.
- **First experiment (`Move 2`, `< 30 s`):** Run `T2-2` (both 2-block core and full 6-block `exp206`) on `Circ(45;{1,13})`, `Circ(47;{1,13})`, and $Q_H$; dump full `d=3` dual blocks to check whether `Z_b, Y_2, Y_3, Y_4` also drop out at `d=3`; test Variant A (`lam_row + G_2 + B_0 = 0`) at `d=3, k = vartheta^3`. See [`memos/04_A2_adversarial_synthesis_blueprint.md`](research/08_open_exploration/2026-12-23_adversarial-theoretical-synthesis/memos/04_A2_adversarial_synthesis_blueprint.md).
- **Logical falsifier:** A proof that synchronous 3-color tracial NPA-2 obeys an asymptotic conditioning sandwich tending to $\vartheta(C_7)$.

### Priority 2 — `S1`: Analytic All-$n$ Proof Attack on $H(p) - n\ln\vartheta$ / Surviving $R_\varphi$
- **Why second:** Proving $H(p) - n\ln\vartheta \ge cn$ or $R_\varphi(p) \ge cn$ on $\mathcal{P}_n = \Delta \cap \ker(A_n)$ **unconditionally implies $\Theta(C_7) < \vartheta(C_7)$**. Phases 14–102 exhausted finite crystal searches (`R_full, R_J, R_2` refuted; **`R_\varphi` has zero counterexamples**).
- **First experiment (`Move 1`, `< 5 s` + all-$n$ analytic track):** First run `T2-1` (`R_{conv-J}` and stay/move–chiral profile) on the exact `n=6 K, K*` and `n=12 A, B` witnesses (`PHASE27_SYNTHESIS.md`, `PHASE46_SYNTHESIS.md`). Then pursue an all-$n$ analytic proof of `R_\varphi` exploiting $\varphi_3'(1^-)=-\infty$ and the V-cusp at $1/2$ (and stress-test non-crystal `{+1}`/`{-1,+1}` blind spots). Note: Phase-97 `p* = 2u_1/(1+2u_1) = 0.5260475418008435`.
- **Logical falsifier:** An exact $p \in \mathcal{P}_n$ with $R_\varphi(p) \le 0$ (kills $R_\varphi$ only, not $H - L_n$).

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
