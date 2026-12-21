# c7-v-w3 — Phase-5 independent adversarial audit of Pod L (exact α(Q²), θ-tightness, θ′/fractional Haemers) and Pod S (H3 constant for ρ₂)

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-77`
**Write scope:** `runs/phase5/pod_v_verify/c7-v-w3/` only; phase0–4 read-only.
**Env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
**Ledger:** [`submission.json`](submission.json) — 8 candidate verdicts, 8 errata/scope notes.

> ## FINAL ANSWER (at lead close)
> **No complete proof exists in Phase 5; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **Pod L:** rigorous finite bounds remain **`21 <= alpha(Q^2) <= 22`; exact value OPEN in `{21,22}`.** No 22-set was found. The exhaustive size-22 integer row-pattern enumeration was **NOT completed** at close (w3 snapshot 66 Aut-orbits, all lift=False, `completed=None`; w1 44 orbits running) ⇒ **do NOT claim exact α(Q²)=21**. No upper-21 proof exists. The Phase-4 upper-22 chain is independently re-audited **VALID**.
>
> **Pod S:** H3 constant (`rho2(G⊠H) <= C rho2(G) rho2(H)`) remains **OPEN**. Valid size-dependent theorem `rho2(G⊠H) <= min(|G|/rho2(G),|H|/rho2(H)) rho2(G)rho2(H)` (proof checked). Small-C theta-separation route (`C<theta(Q)/4=1.304188688`) is dead **CONDITIONALLY on the numerical** `rho2(Q)<=4.0065661058`: forced `C>=1.3082015799`; exact disjunction `[rho2(Q)>=4.0987803] OR [H3 C<=5/4 fails]`. Paley13 `C>=1.4444` is w2-reported, **not independently certified**; H3 constant open; no unbounded-ratio family; no `F2(Q)<theta` proof.

## 1. Pod L — per-candidate verdicts

| id | claim | verdict |
|---|---|---|
| P5-L1 | Phase-4 chain `alpha(Q^2)<=22`: row-fibre ILP optimum23; size23 solutions 0/1; 147-support orbit exhaustive; no hom lift | **VALID / EXACT COMPUTER-ASSISTED (re-audited)**. My independent audit (`scripts/audit_phase4_upper22.py` → `outputs/audit_phase4_upper22.json/.out`): 1379 maximal cliques; ILP max sum=23; `m0≥2→22`, `m0≥3→19`, `m0≥4→16` ⇒ all size23 integer solutions 0/1 by Aut transitivity. Aut=49 translations×6 linear=294; representative S0 orbit size147, all size23/clique-feasible; binary MILP sum=23 + all cliques + all147 no-good cuts **INFEASIBLE** (status2). Hom `Q[S0]→Q̄`: domain edges128, degrees `(12^8,11^10,10^5)`, target nonedge differences22; own AC-3/MRV backtracking WLOG root→0 **UNSAT in 23 nodes**. Combined with independently verified Phase-3 21-set ⇒ `21<=alpha(Q^2)<=22`. |
| P5-L2 | Phase-5 search for 22-set / exact alpha | **OPEN / INCOMPLETE ENUMERATION**. No 22-set found. w5: 12+22 binary orbit reps and 11 integer patterns all no lift, explicitly not exhaustive; lead nonextendable size22 support clique-feasible, hom UNSAT; w4 samples/22 reps all UNSAT; w1 ILS seeds12–14 300s each no improvement. w3 `enumerate_m22.py` (sound formulation per w4; all integer m≥0 sum22 clique-feasible Aut-orbits, complete lift test) at close `num_orbits_seen=66`, all lift=False, `completed=None`; w1 `enum_orbits_m012.py` 44 orbits at snapshot, old empty `size22_orbits_m012.json` placeholder not evidence. **Bounds unchanged `[21,22]`; exact21 only if enumeration completes true + no sat (not achieved).** |
| P5-L3 | θ-tightness, θ′, fractional Haemers Q_H | **VALID NEGATIVE / OPEN**. w2 consolidation: no strict multiplicative bound below θ(Q)=5.216754752740535; θ=θ′=Delsarte LP=θ(Q) on Q (and Q²) from phase3/4 independently verified; θ(G′) SDP unsolved (bounds 20..27.21453); fractional Haemers only `[sqrt21, 6.125]`; no (n,d) presentation below θ found; G_p best6.398402>θ; no `F2(Q)<theta` proof. One-way `Theta(Q)=theta(Q) => Theta(C7)=theta` only. |

## 2. Pod S — H3 constant per-candidate verdicts

| id | claim | verdict |
|---|---|---|
| P5-S1 | Forced `C>=21/rho2(Q)^2>=1.3082015799109814 > theta(Q)/4=1.3041886881851337`; `C=5/4` dead; H3 open | **CONDITIONAL / NUMERICAL**. Exact arithmetic independently reproduced (`scripts/audit_h3_incompatibility.py` → `outputs/audit_h3_incompatibility.json/.out`): `r_upper=801313221161967/200000000000000`; `C_lower=21/r_upper^2=280000000000000000000000000000/214034292802989145985882436363=1.3082015799109814` matches w5; gap0.0040128917; `5/4` dead. Logic: 21-set exact ⇒ ρ₂(Q²)≥21; H3 n=2 ⇒ C≥21/ρ₂(Q)²; separation F₂(Q)≤Cρ₂(Q)<θ(Q) needs C<θ(Q)/ρ₂(Q)≤θ(Q)/4. **Rigor nuance (root correctly flags):** ρ₂(Q)≤4.0065661058 is a numerical rounded-dual residual bound (dual obj4.00001, residual sum0.006556, PSD min eig8.243e-6), not exact rational PSD certificate; exact statement is disjunction `[ρ₂(Q)>=sqrt(21/(5/4))=4.0987803] OR [H3 C≤5/4 fails]`. H3 constant remains OPEN. |
| P5-S2 | Size-dependent H3: `rho2(G⊠H)<=min(|G|/rho2(G),|H|/rho2(H)) rho2(G)rho2(H)<=min(|G|,|H|) rho2(G)rho2(H)` | **VALID / PROVED (size-dependent only)**. Proof checked: fix v∈H, slice ν_v(S)=μ(S×{v}) is feasible on G with objective a_v≤ρ₂(G) (principal submatrix of moment matrix; independent sets stay independent; edge-containing unions stay edge-containing); symmetric b_u≤ρ₂(H); O=Σa_v=Σb_u≤min(|H|ρ₂(G),|G|ρ₂(H)). Not universal constant (K_n gives n); no Fekete/Theta bound. |
| P5-S3 | Paley13: α(P13²)=13 exact MILP, ρ₂(P13)≈3.00000000006 SCS, θ(P13)=√13 ⇒ ρ₂(P13²)=13, `R=13/9≈1.44444`, conservative C≥1.43486 | **CONDITIONAL / REPORTED**. w2-reported; Pod S root explicitly says not independently re-certified this round (w4 MILP timed out, w5 audit predates); I did not re-run MILP/SDP. If accepted, best reported C lower ~1.4444 numeric; not exact; H3 constant still open; no unbounded family found. |
| P5-S4 | w1 census 207 graphs n≤6 & 1326 pairs n≤5 α-ratios max1.25; w4 45 structured pairs max1.25; w5 calibration anchors | **VALID FINITE CALIBRATION / NEGATIVE**. α-ratio only (ρ₂≥α), not H3 proof; no counterexample >1.3125; anchors C5,C5²,C7²,G27 correct. |
| P5-S5 | Overall H3 constant open; no unbounded ratio; no F2(Q)<θ; corridor unchanged | **OPEN / CORRECT NEGATIVE STATUS** (root careful about numerical vs exact and Paley13 unaudited). |

## 3. Independent receipts in `outputs/`
- `audit_phase4_upper22.{json,out}` — re-audited Phase-4 upper22 chain: cliques1379, ILP/m0 constraints, orbit147, no-good MILP infeasible, hom UNSAT23 nodes.
- `audit_h3_incompatibility.{json,out}` — exact C_lower recomputation, comparison θ(Q)/4, `5/4` dead, conditional note on numerical ρ₂(Q) upper.
- Phase-3/4 reusable receipts: `audit_alpha_q2` (ILP23, 21-set, lift1029), `audit_fiber_bound`, `qh_core_check.out`, `qh_fourier_indep.json`, `qh_delsarte_q2.json`, `exact_theta_certificates_verified.{json,out}` (θ(Q) exact Q(y) for all8 H).
- `phase5_pods_poll.log`.

## 4. Errata / scope notes
1. **Do NOT claim α(Q²)=21**: w3 m22 orbit enumeration incomplete at close (`num_orbits_seen=66`, `completed=None`); w1 enumeration 44 orbits incomplete; old empty `size22_orbits_m012.json` placeholder not evidence. Bounds remain `21≤α(Q²)≤22`; exact open.
2. **Pod S small-C H3 refutation is conditional on numerical ρ₂(Q)≤4.0065661**; exact disjunction in root PHASE5_RESULTS; root correctly states this. Arithmetic C_lower exact given r_upper.
3. **Paley13 C≥1.444 unverified locally/reported**; root labels unaudited; do not promote to exact theorem.
4. **Size-dependent H3 theorem is not constant H3**; K_n gives C=n; no Θ bound.
5. w1/w4 small α-ratio census is calibration only; no proof H3.
6. Phase-4 upper22 chain is independently verified valid; it is the current rigorous upper bound (not a Phase-5 improvement).
7. θ=θ′=Delsarte equality on Q/Q² from phase3/4 independently reproduced; θ exact in Q(y) verified for all8 H; no strict multiplicative bound below θ(Q); fractional Haemers only bracket.
8. No finite-only α(Q²) value is a Theta bound; corridor unchanged.

## 5. Bottom line
**No complete proof.** Pod L exact `α(Q²)∈{21,22}` open; no 22-set; exhaustive enumeration incomplete; θ-tightness open; no θ′/fractional Haemers improvement. Pod S H3 constant open; valid size-dependent upper bound only; numerical conditional exclusion of C≤5/4 and C<1.3041887; Paley13 reported ~1.444; no unbounded-ratio family; no `F2(Q)<θ` proof. `Theta(C7)` corridor unchanged.
