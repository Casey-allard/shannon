# c7-v-w4 — Phase-2 independent adversarial audit of Pod L (Q_H) and Pod E (TRMI)

**Auditor:** `c7-pod-v/c7-v-w4` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-63`
**Window:** 2026-12-21 13:51–14:14 EST. Write scope: `runs/phase2/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 28 candidates (`L2-01..L2-13`, `E2-01..E2-15`).

## 0. FINAL ANSWER: is there any complete proof?

**NO.** Neither Pod L nor Pod E produced a complete proof of `Theta(C7)=theta` or
`Theta(C7)<theta`. Corridor unchanged: `3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.
The phase-1 equality target `Q_H` is now fully identified but its theta-tightness
is **OPEN**. Pod E's TRMI(1/8) is **OPEN**: no all-n proof and no global
counterexample inside the stated window.

- **Pod L (priority Q_H):** all eight `Q_H` are one 49-vertex graph
  `Q=Cay(Z7^2,S_H)` (`H=<(1,2,3)>` representative, GL(2,7)-equivalent), 26-regular,
  `alpha=4`, 735 maximum 4-sets, `theta(Q)=theta(C7)^3/7=5.216754752740532`.
  `alpha(Q^2) in [20,27]` and `alpha(Q^3) in [80,141]`; `Theta(Q) in
  [sqrt20=4.472135955, 5.2167547527]`. Every tested standard multiplicative
  bound is `>=theta(Q)` or equal: Lovasz theta, Schrijver theta' (all powers),
  Delsarte/Fourier LP, complement theta, fractional clique cover, Hoffman;
  Haemers probes found no rank<=5 fitting matrix (general minrank untested).
  **No proof `Theta(Q)=theta(Q)`; no strict upper obstruction `Theta(Q)<theta(Q)`;
  no all-n construction.** Conditional `Theta(Q)=theta(Q) => Theta(C7)=theta(C7)`
  remains valid and unproved.
- **Pod E (TRMI/EOH):** no all-n proof of `TRMI(1/8)`; no certified-GLOBAL
  counterexample inside `[u1,3/5]` at n=3 or n=4. Exact rational certificates
  confirm all computed n=1,2,3 window KKT points pass (S62/S65 hold narrowly,
  ratios `.12729784/.13718986`); outside-window certified-global n=2 crystals
  `s>=.70` fail (`~.0607-.0616 << 1/8`), and s=1 crystals fail. New all-n
  spectral/Schur–Horn identities are valid but numerically weak; S8 and
  RENYI(3/2) are unproved sufficient candidates; spectral-gap/LSI/HGR/Rényi-2/
  waterfill/cap-collision routes are blocked or insufficient. Parrilo K1 n=2
  exact rational PSD certificate gives `m_K1 >= 92765173/1e9 = .092765173`
  (gap `.000491897`, 0.527% to candidate `143104/1534511`), not a global cert;
  K1 n=3 SDP incomplete; KKT-MILP n=2 case A infeasible, B incomplete.
  `EOH` was NOT revived (out of scope; prior local refutation stands).
  **Weighted-C5 remains NOT A PROOF ROUTE (PV-CORR-WC5-01); TRMI/EOH unaffected.
  Mixed-LM affineness unchanged conditional reformulation.**

## 1. Independent receipts (my code; exact Fractions unless noted)

| check | result | artifact |
|---|---|---|
| Rebuild all 8 `Q_H` from `S_H=pi({-1,0,1}^3\{0})` | PASS: `|S_H|=26`, symmetric, `0 notin S`, degree 26, 49 vertices, connected, `alpha=4` (HiGHS) for all 8 | `outputs/audit_qh.out` |
| `theta(Q_H)` | PASS: my CLARABEL SDP `5.2167547527837` (diff `4.3e-11`); my abelian-Cayley LP `5.216754752740533` = `theta^3/7=5.216754752740532` (diff `<=2e-15`); Hoffman 9.686066 | `outputs/audit_qh.out` |
| All 8 isomorphic via GL(2,7) | PASS: 2016 GL matrices; exactly 6 maps S0 to each of the 8; one class; 735 independent 4-sets | `outputs/audit_qh_iso.out` |
| Independent-set counts in Q | PASS: k=0..6 = `1,49,539,1372,735,0,0` (total 2696), alpha=4 | `outputs/audit_q_counts.out` |
| w1 ILS 20-set in Q^2 + 980-word lift in C7^6 | PASS: 20 points independent; lift 980 distinct words, **0 conflicts** (60,074 split tests), rate `3.1516478045` | `outputs/audit_lift980.out` |
| w2 K1 n=2 rational PSD certificate replay | PASS: exact Fraction LDL^T PSD with `alpha=1/1e9`; `m_K1 >= 92765173/1000000000=.092765173`; gap `.000491897` (0.52746%) | `outputs/replay_k1_n2_rational_cert.out`, `outputs/04_k1_n2_rational_cert.json` |
| Phase-1/2 exact TRMI ratios & conditional bounds | PASS: n1 `.310747/.689267`; n2 `.163601/.468871`; n3 p* `.145288/.452159`; conditional `3.3093664483`/`3.3165633946` | `outputs/verify_entropy_points.out`, `verify_conditional_improved.out` |
| True n=2 S13 crystal ratios at s=.7/.75/.8 | PASS fail both: TRMI `.0614716/.0616311/.0616055`; EOH `.301900/.304315/.306220` | `outputs/verify_crystal_s13.out` |

## 2. Verdict table

VF = valid/proved fragment; C = conditional; R = refuted; O = overclaim; P = prior-art; OPEN.

| id | pod | object | verdict |
|---|---|---|---|
| L2-01 | L | Q_H construction/adjacency; all 8 GL-isomorphic; 735 4-sets | VF (independently verified) |
| L2-02 | L | structure: 11 eigenvalues/cubics, 3038 triangles, Aut 294, rank-11 AS, omega=8, cube frames | VF computer-assisted (some reported) |
| L2-03 | L | `theta(Q)=theta^3/7`; `theta(Q^2)=theta^2`; Delsarte=theta; Schrijver theta' all powers; rational dual upper `437986921/83956736`; complement/clique-cover | VF (no gap from tested bounds) |
| L2-04 | L | alpha(Q)=4 exact, counts 1,49,539,1372,735,0,0; 735 max 4-sets | VF exact |
| L2-05 | L | `alpha(Q^2) in [20,27]`; verified 20-set; 980-word lift; corrected MILP timeout | VF finite bounds (exact value open) |
| L2-06 | L | `alpha(Q^3) in [80,141]`; product 80; 27,440 lift; rate sqrt20 | VF finite bounds |
| L2-07 | L | `Theta(Q) in [4.472135955,5.216754753]`; threshold 4.9438; conditional equality | OPEN / conditional |
| L2-08 | L | upper-bound screens all equal theta/weaker; Haemers probes no rank<=5; fractional Haemers untested | VF negative / conditional |
| L2-09 | L | generalized defect/umbrella identity; flat rep rank17; finite defects far from tight | VF identities; gap OPEN |
| L2-10 | L | homomorphism/quotient: C7³↠Q, C7²↠Q (168 maps); Θ(Q)<=Θ(C7)^3/7, <=Θ(C7)^2; no smaller quotient | VF / conditional |
| L2-11 | L | w1 early invalid drafts (MILP, Delsarte) discarded; corrected | VALID correction / compliance |
| L2-12 | L | w4 exact engine; rational PSD upper; alpha counts; cross-worker audit | VF exact computer-assisted |
| L2-13 | L | overall Pod L: theta-tightness OPEN; no proof/refutation | OPEN / honest negative |
| E2-01 | E | TRMI(1/8) status: no all-n proof; no global counterexample in window; exact rational certs; outside-window failures | C / OPEN |
| E2-02 | E | EOH out of scope, not revived; prior local refutation stands | COMPLIANCE confirmed |
| E2-03 | E | all-n kernel spectral identities + Schur–Horn bound (S1,S2) | VF proved (weak) |
| E2-04 | E | S8 spectral sufficient; tensorizes; fails S62 (.124248) and crystals | C / unproved sublemma |
| E2-05 | E | RENYI(3/2) new sufficient candidate; survives S62/S65; fails crystals; unproved | C / unproved candidate |
| E2-06 | E | negative routes: spectral gap/LSI degenerate; MTP2/HGR none (0/5040); Renyi-2/waterfill insufficient; averaging invalid | VF negative diagnostics |
| E2-07 | E | claimed new universal cap+collision entropy bound via extremal enumeration | C / unsupported as universal (numeric) |
| E2-08 | E | K1 n=2 exact rational lower bound `.092765173` (gap .527%); K1 n=3 incomplete; KKT-MILP A infeasible, B incomplete | VF exact finite cert; no global cert |
| E2-09 | E | exact thresholds/boundaries: n1 no crossing; n2 root .6594985658 bracket; n3 root .6154724588 bracket; crystals s>=.70 fail | VF finite/exact data |
| E2-10 | E | local KKT/SOSC scans: no violation; S62 smallest .12729784; all-KKT strengthening plausible | VALID finite lab / open |
| E2-11 | E | w5 phase2 harness 21/21 PASS; exact rational certs; audits; thresholds | VF verification |
| E2-12 | E | w3 "n=2 crystal s=.7/.8/.9" row is uniform max-code distribution (m=.1), not true S13 crystal (m=.0963) | REFUTED data-label / minor overclaim (verdict unaffected) |
| E2-13 | E | global certification gap: DNN exact floor; K1 improved; KKT-MILP incomplete; p* open | VF negative status |
| E2-14 | E | weighted-C5 NOT A PROOF ROUTE compliance; mixed-LM unchanged prior conditional | COMPLIANCE / PRIOR |
| E2-15 | E | overall Pod E: TRMI open; no proof or in-window global counterexample | OPEN / honest negative |

## 3. Key findings and corrections

1. **Pod L Q_H is a single explicit graph.** All 8 GL-equivalent (my brute-force
   2016 matrices: 6 maps S0→each); |S|=26, alpha=4, 735 max 4-sets, counts
   1,49,539,1372,735,0,0 all independently verified. `theta(Q)=theta^3/7`;
   my SDP and abelian LP confirm to 1e-11/1e-15.
2. **No strict upper bound found.** Schrijver theta' equals theta(Q) on Q and Q²
   and (supermultiplicativity + theta≤) on all powers, so theta' can never
   separate. Delsarte/Fourier LP equals theta. Fractional clique cover 49/8=6.125,
   Hoffman 9.686, complement theta 9.3928 all weaker. Haemers minrank: only
   probes; best ranks >=30; exact F2 CSP rules out only symmetric rank-5 ansatz
   (4816 nodes); general/fractional Haemers untested. No `Theta(Q)<theta(Q)`.
3. **No equality proof.** `alpha(Q^2) in [20,27]`, `alpha(Q^3) in [80,141]`;
   rate lower sqrt20=4.4721 vs threshold 4.9438 (to beat certified C7 lower)
   and target theta(Q)=5.21675. Finite sets far from tight; all-n family absent.
   Improved 784→980-word C7^6 lift independently verified zero-conflict.
4. **Pod L process corrections adopted.** My interim flags on w1's early
   `q2_milp.py` (one nonzero per edge) and `q2_delsarte_lp.py` (Fourier sign)
   were fixed/discarded; final README/RESULTS explicitly label them invalid;
   corrected Delsarte n=1 = theta; corrected MILP timed out and is not cited
   as a bound. No invalid pod claim remains.
5. **Pod E TRMI(1/8) remains open.** No all-n proof; no global counterexample
   inside window n=3/4. Exact rational certificates (w5) confirm all rational
   KKT points pass; S62/S65 ratio `.12729784/.13718986` >1/8 (TRMI(1/7) fails
   at both); certified-global n=2 crystals s>=.70 fail both TRMI/EOH; true
   S13 ratios independently recomputed.
6. **Pod E new all-n lemmas valid but weak.** Trace identities
   `TrK=1/m`, `TrM²=1+chi²`, `q_x=mΣd_x²`, and Schur–Horn
   `nΔ=mΣφ(d_x)≥H(π)−L_n≥0` are correct all-n/all-SOSC; numeric bounds far
   below needed. S8 `nΔ≥(1/8)ln(1+χ²)` implies TRMI and tensorizes but fails
   S62 (.124248) and crystals — unproved. RENYI(3/2) `8nΔ≥D_{3/2}` survives
   S62/S65, formula valid, unproved; α=7/4 fails S62, threshold α*=1.693415.
7. **Obstructions to standard proof routes.** K reducible at every computed
   non-crystal candidate (λ=1 multiplicity 2/3/2/3/6), spectral gap 0, gaps
   shrink with n; no MTP2 order (0/5040); Rényi-2/collision, linear, H≥(9/8)(−ln m),
   waterfill, Rényi-conditional, cap+collision all insufficient at p*/S62;
   symmetry averaging invalid; product induction cannot start.
8. **K1 exact lower bound.** Parrilo K1 n=2 at s=.6: exact rational PSD
   certificate `m_K1>=92765173/1e9=.092765173`; I replayed in my dir — exact
   LDL^T PSD `alpha=1/1000000000`, gap to `m2=143104/1534511` `.000491897` (0.52746%).
   Closes 79.5% of DNN gap but not global; K1 n=3 no bound; KKT-MILP case A
   infeasible, B incomplete; n=4 none.
9. **Data-label correction (E2-12).** w3 README table row "n=2 crystal
   s=.7/.8/.9" uses uniform max-code distribution (support 10, m=.1, Δ=0,
   Iq=ln10) — NOT the true Stage-30 crystal S13 (support 13, m=.09630123,
   Δ=.070727, TRMI ratio .061472). w5 caught this; Pod E PHASE2_RESULTS records
   the correction; conclusion "crystals fail" remains true via true S13. Stale
   w3 row should be relabelled; do not cite it as crystal data.
10. **Compliance.** Weighted-C5 remains NOT A PROOF ROUTE (PV-CORR-WC5-01),
    TRMI/EOH unaffected, no revival. Mixed-LM unchanged prior conditional
    affineness; d=6 alpha>=1121 prediction prior conditional only. EOH out of
    scope/not revived.

## 4. Coverage
Phase-2 Pod L root `PHASE2_RESULTS.md/BLOCKER/LEDGER/POD_REPORT/ROSTER` appeared
14:05–14:06; Pod E root `PHASE2_RESULTS.md/json` 14:09–14:10, `BLOCKER.md`
14:10; all worker READMEs/submissions present by ~14:10. Content read through
14:14 EST; anything later not audited. Independent checks captured in `outputs/`.
