# POD_REPORT — Pod V: adversarial proof audit and synthesis (phase 0)

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; pod `pod_v_verify`; lead `c7-pod-v`; workers `c7-v-w1..w5` (headcount 6); tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T18:08:28+00:00. Machine-readable companion: `POD_REPORT.json`; claim ledger: `CLAIM_LEDGER.md/json`; method/receipts: `VERIFICATION.md`.

## 0. Verdict in one paragraph

**No complete solution of Theta(C7) was produced in phase 0 and none is accepted by Pod V.** The certified corridor is unchanged (`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`). The central ledger has **100 entries**: `CONDITIONAL`=20, `MIXED`=2, `OVERCLAIM`=8, `PRIOR_ART`=15, `PROVED_FRAGMENT`=18, `REFUTED`=14, `VALID_FRAGMENT`=23. **Zero solution claims; zero new strict sub-theta all-n upper bounds; zero new verified lower records above prior checkpoint; zero corridor movement.** The program produced reproducible exact calibration certificates, several genuine conditional fragments, and a sharply reduced map of why the remaining candidates fail.

## 1. What Pod V built and checked

- **Lead exact harness** `lead/scripts/pod_v_harness.py` (stdlib Fraction/int only): alpha(C5)=2, alpha(C7)=3, alpha(C7bar)=2, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7, C5^2 code 5, C5^4 nonlinear keyed-flat code 25, G27 alpha=6/omega=3/rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta, 200-bit exact brackets for sqrt5 and vartheta(C7), W32.3 window, self-tested candidate screen. Receipt `lead/outputs/calibration_receipt.json`.
- **Independent exact receipts**: `check_pod_l_constants.py` (cubic roots/irreducibility/discriminant/non-Perron/galois conjugate/floor(theta^d) d<=10) and `check_msquad47.py` (exact refutation of phi_{4/7} on strong-product submultiplicativity: `phi(C5[Kbar2])=4`, `phi(G^2)>=20>16`; `phi(C7)=201/61`).
- **Five worker auditors** produced 85 candidate entries plus errata, see `VERIFICATION.md` §5–§6. Every worker dir has README.md, submission.json, submission.md, scripts/, outputs/.

## 2. Ledger and verdict summary

| Class | Count |
| :--- | ---: |
| CONDITIONAL | 20 |
| MIXED | 2 |
| OVERCLAIM | 8 |
| PRIOR_ART | 15 |
| PROVED_FRAGMENT | 18 |
| REFUTED | 14 |
| VALID_FRAGMENT | 23 |

Entries by audit origin: lead 10, w2 32 (Pod S), w3 13 (Pod T), w4 21 (Pod L + E), w5 19 (Pod A). Full text: `CLAIM_LEDGER.md`.

## 3. Live candidates and exact missing obligations

| Candidate | Pod | Status | Missing obligation |
| :--- | :--- | :--- | :--- |
| G_p | A | CONDITIONAL / LIVE; no strict beat; novelty plausible (no archive duplicate) | certified d>=2 block matrix with ||M||_p^p/d<theta or dual lower bound >=theta |
| Theta_box | A | CONDITIONAL | power law r_+(C7^{2k})<=11^k-1 along a subsequence |
| F_2_Lasserre2_closure | S | CONDITIONAL | prove/refute H2+H3 or all-n level-2 bound below theta |
| Qtilde_sound_tensors | T | OPEN; definition-scope extension requires root ratification | Q~(T)<theta certificate on sparse escape tensor or proof H(T)>=7/2 for all sound T |
| VBP_Lstar | L | OPEN; existence with varying m equivalent to equality branch; fixed-m strictly stronger | exhibit theta-tight block system or uniform Fourier-defect Booleanity gap |
| Weighted_C5_S0 | S/E | NOT A PROOF ROUTE for Theta(C7)<theta without a new upper-bound reduction (PV-CORR-WC5-01); weighted-pentagon gap remains an independent open question (possible lower-bound/C23 route via D2(a)); Pod E weighted-C5 corner track relabelled not-a-proof-route; TRMI/EOH C1 candidates unaffected | prove a NEW upper-bound reduction linking weighted C5 to C7 (primary lines only give Theta(C7)^5>=Theta_w(H6) and Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q)); or solve the independent weighted-pentagon gap |
| EOH_TRMI_entropy | E | CONDITIONAL; all-n global-minimizer version open | prove all-n global-minimizer floor on an interval plus non-crystallinity (or C1 at all global minimizers all n) |

Details, laws, exact checks and root obstructions are in `CLAIM_LEDGER.md` (entries PV-SYN-*, A-W4-02, A-LEAD-02, S11A-*, T-*, L-*, E-*) and `VERIFICATION.md` §8.

## 3b. Program-level diagnosis correction (recorded per root request)

- **PV-CORR-WC5-01 — inherited weighted-C5 -> Theta(C7) implication is reversed / not established.**
  Primary Step-19 lines: `STEP19_BLACKBOARD_SYNTHESIS.md:56` `Theta(C7)^5 >= Theta_w(H6)` (LOWER bound on Theta(C7)); `:132-133` (and `r3_dual_prover.md:53-54`) `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)` (upper bound on weighted-pentagon objects only).
  Wrong lines still/formerly in record: `STEP21_SYNTHESIS.md:77,91` and Bridge A `:89-93`; `spectral_synth/README.md:120`; `2026-12-18_weighted-c5-type-adaptive/README.md:103`; campaign DIAGNOSIS original lines 68-70 (root corrected 13:06:11).
  Consequence: a strict full-support `C(C5,P)<lambda(C5,P)` yields only `Theta_w(C5[q])<theta_w(C5[q])` / a spectral point separating the weighted blow-up, NOT `Theta(C7)<theta(C7)` without a NEW upper-bound reduction. Weighted-pentagon gap is an independent open question (possible lower-bound/C23 route via D2(a)).
  Relabel status 13:08: Pod S LEDGER/OBJECT/BLOCKER/POD_REPORT and Pod E OBJECT/POD_REPORT corrected (weighted-C5 = **not-a-proof-route for the strict C7 upper bound**); Pod S CALIBRATION.md:52-54 and campaign PLAN.md:33-35,49-52 still stale and should be fixed. Pod E TRMI(1/8), EOH(9/20,1/2) and C1/SP/G2 calibrations are **unaffected**.
  Full exact-line audit receipt: `lead/outputs/weighted_c5_reduction_audit.md` / `.json`.

## 4. Root-cause failure taxonomy

- R1 calibration over-kill / normalization failure
- R2 wrong law / non-multiplicative or reversed monotonicity
- R3 finite-level-only / non-submultiplicative
- R4 collapse to closed families
- R5 false analytic step / missing hypothesis / quantifier overreach
- R6 integer/floor obstruction
- R7 absent all-n lift / non-attainment
- R8 programme-level diagnosis error: inherited weighted-C5 -> Theta(C7) strict-branch implication reversed/not established; S0 and Pod E weighted-C5 track relabelled not-a-proof-route (PV-CORR-WC5-01)

See `VERIFICATION.md` §7 for exact instances per cause.

## 5. Pod completeness at final snapshot

- `pod_s_spectral` missing at final snapshot: _none_
- `pod_t_tensor` missing at final snapshot: _none_
- `pod_l_lower` missing at final snapshot: _none_
- `pod_e_entropy` missing at final snapshot: _none_
- `pod_a_algebraic` missing at final snapshot: _none_

Missing root docs are reported as incompleteness; worker audits covered all files that existed (snapshots/hashes retained).

## 6. Deliverables

- `CLAIM_LEDGER.md`, `CLAIM_LEDGER.json`, `VERIFICATION.md`, `ROSTER.json`, `POD_REPORT.md/json`
- six member dirs: `lead/`, `c7-v-w1/` … `c7-v-w5/` each with README, submission, scripts, outputs

