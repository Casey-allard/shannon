# PLAN — $\Theta(C_7)$ Research Strategy (2026-12-23 Reset)

_Previous strategy archived verbatim at [`docs/archive/PLAN_2026-12-18.md`](docs/archive/PLAN_2026-12-18.md). Live corridor and verified benchmarks live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Detailed seam equations, cross-angle combinations, and invention rules live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)._

## 0. Why This Reset Matters

Across 100+ campaigns and **51 documented obstruction buckets** ([`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)), repeating finite-level relaxations, `F_p` Haemers `minrk`, PSD/positive-map cones, Galois-norm AM–GM checks, and linear $P_\lambda$ curve-fitting yields zero corridor movement. Recent campaigns (Chunks 21–27, late `u1`-face scans) confirmed that **without querying the concept atlas and stating which closed assumption is broken first, agents rediscover closed results**.

This plan focuses strictly on the **6 genuinely unresolved seams (`S1`–`S6`)** and cross-pollinating the strongest untouched artifacts already inside the repo.

## 1. Priority Portfolio (Ordered by Proof Leverage & Novelty)

### Priority 1 — Convocation 5 Ranked Blueprint (`Move 12 / Move 13`)
- **State after Moves 10–11b + Convocation 5 ([`Convocation 5 README`](research/08_open_exploration/2026-12-23_convocation5-all-n-proof-architectures/README.md)):** `0` clean `SURVIVES` for unrestricted `Theta(C_7)`, `1` `WOUNDED`, `3` `KILLED` (`a1_conv5_probes.py`, `0.19 s`). Verified T1 `rho* = 0.606193906098` / `eta_max = 0.0828528628` fix (Stage 39 `T4` erratum), T2 Stage 41 `th_219`/`Thm M4-3` catch, and Move 10 crossing bound `ln(s_cross/u_1) <= eps_n / lambda_0`. Killed `T1 Arch 2` (`W_41`: `25,723` bicliques), `T2-C5-1` (`mean_gamma > u_1` on `I_10..I_367`), and `T2-C5-2` (Markov vacuous unless `eps_n = O(1/n)`).
  1. **Move 12 (`CLOSED PASS 78/78` — pivoted to `F14-C1/C2`):** [`Move 12 README`](research/08_open_exploration/2026-12-23_move12-f14-tracial-sos-word-anatomy/README.md) *(erratum caught pre-run: Conv 5's `r=6, m_3=4` has rate `3.3746 > vt(C_7)`, impossible by Lovász; `r=4,6` Edmonds minimax was already done in Step 12 Track B `exp5`).* Verified `9/9` dual tracial SOS certs, `C_5^2=5.000`, `G_24` (`alpha=5 < Las2=5.0000 < alpha_tr=6`). Found `T_2^tr(Q_H)=4.00002=alpha`, `Cbar_7^2` splits `4.0556 = 4 + 0.0222(Las2) + 0.0333(NC)`, `C_7^2` splits `10.0635 = 10 + 0.0142 + 0.0493`, and single-orbit len-3 (`pal`/`3IS`/`loop`) stay silent (`0.00%–0.59%`, except `Cbar_7^2 3IS_top2`: `2.17%`).
  2. **Move 13 (`CLOSED PASS 8/8, 5/5, 7/7` — All-3-Doors, `wick` 32c AVX-512):** [`Move 13 README`](research/08_open_exploration/2026-12-23_move13-all3-doors-wick-bitwise-and-thetalin/README.md). **Door 1 (`IDel`):** `C_5^3 C=11` hits exact `4*(5√5−11)=0.721360`; `C_7^3 C=34` `viol=3.830` (`C_7^4`: `1623..2456`). **Door 2 (bit-sliced `u64`/`Z256`):** `U_lowe_K6..K8` (`62.6M` kicks) & full `C_7^5` (`7.9M` kicks) hold at `367`. **Door 3 (`Theta_lin`):** verified `A1, A2(1–2), A3, B2, G1`, refuted `A2(3)`, flagged `A-stab` & `B-antiflat`.
  3. **Move 14 (`CLOSED PASS 18/18` — Two Unconditional Theorems):** [`Move 14 README`](research/08_open_exploration/2026-12-23_move14-idel-collapse-thm-and-phi2-exact-proof/README.md). **Thm 14-1 (Bucket 51, `IDel` sealed):** $D_{\mathrm{int}}(7,n)^{1/n}\to\vartheta(C_7)$ (`n>=8`; `n=11`: `M=451,573`, rate `3.266376 > C23`) & `C_5` `n>=13`; `wick` witnesses `n=6 M=1,100` & **`n=7 M=3,910` (rate `3.259629 > C23`)**. **Thm 14-2 (`OPEN LEMMA A-stab` proved):** 60-digit `Decimal` replay (`9,036` leaves, `9` orbits) proves $\sup_{U\text{ 2D}}\Phi_2(U,j)\le 0.544988 < 0.545 < \beta_0=0.554958$ (`dup_H5`: `0.539283`; `Cor 14-2`: `1-pi_0(j)<0.011053 => dim>=3`; 3D search `0.541981 < beta_0`).
  4. **Next high-leverage moves:** (a) Determine whether $\sup_{U\text{ 3D}}\Phi_3(U,j) < \beta_0$ (or find the dimension threshold) and attack Route A's Cases 1–2 for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$; (b) attack **`OPEN LEMMA B-antiflat`** (two-pole `K=2` Core-$L^1$, `M_H5` vs `Y6_neg`); (c) `wick` multi-orbit `T_3^tr` on `Cbar_7^2`/`C_7^2` (`F14-C1/C2`).
  5. **Closed Convocation 4 moves (`10, 11a, 11b`):** [`Move 10`](research/08_open_exploration/2026-12-23_move10-s1-multiseed-ln-envelope/README.md) (`PASS 82/82`) · [`Move 11a`](research/08_open_exploration/2026-12-23_move11a-s4-qh-minrk-decision/README.md) (`PASS 24/24`, proved `minrk_{F_2,F_3}(Q_H)>=6`) · [`Move 11b`](research/08_open_exploration/2026-12-23_move11b-s4s6-weighted-c5-plov-types/README.md) (`PASS 32/32`, `C_5[q]^2` `t3_S3=alpha_w`).
- **Logical falsifier:** Do NOT retry `IDel` (Bucket 51, unconditionally collapsed), `T1 Arch 2` (`W_41` bicliques), 2-block `T4-DenseV`/`th_219`, `T2-C5-1` literal `gamma_k`, `T2-C5-2` Markov core, `R_lin_avg`, `R_phi`, naive polymatroidal `TC`, `q/|q|`, or `H_f(C_5[q])`.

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
