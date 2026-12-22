# Lead audit receipt — weighted-C5 -> Theta(C7) strict-branch implication (program-level correction)

**Audited:** 2026-12-21 13:07 EST by `c7-pod-v` (lead), independently against primary repo lines.
**Trigger:** Pod S w1 reduction audit (`pod_s_spectral/w1_weighted_c5/submission.md` §2.3, `README.md`, `outputs/summary.json`), plus root lead message.
**Verdict:** The inherited Step-19/Step-21 "weighted-C5 strict gap implies Theta(C7)<theta" implication is **reversed / not established**.
Only the following are proved in the primary record:
- `Theta(C7)^5 >= Theta_w(H6)` (a **lower** bound on `Theta(C7)`),
- `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)` (an upper bound on the weighted-pentagon objects; `P*=C5[359,19,8,8,348]`, `Q=C5[37,19,8,8,26]`, H6 = pentagon B-A-V-H-D with pendant N of weight 322 attached to B).
No inequality in the record bounds `Theta(C7)` above by `Theta_w(P*)` or `Theta_w(H6)`. A strict weighted-C5 fixed-type gap `C(C5,P*)<lambda(C5,P*)` yields only `Theta_w(C5[q])<theta_w(C5[q])` (a spectral point separating a 742-vertex weighted blow-up from theta), **not** `Theta(C7)<theta(C7)` without a new upper-bound reduction. The weighted-pentagon gap remains an independent open question (and a possible lower-bound/C23 route via D2 consequence (a)), not a proof route for the strict C7 upper bound. `C(C5,P)` for non-uniform full-support P is open (Tuncel–Nayak–Koulgi–Rose 2009; Charpenay–Le Treust–Roumy 2023/2025, as reported by the record).

## Exact primary source lines (read-only repo)

1. **`research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md:56`**
   > - **Letter inequality** [PROVED; red-team confirmed from raw C7^5 words]: Theta(C7)^5 >= Theta_w(H6).
   (Lower bound on Theta(C7).)
2. **`.../STEP19_BLACKBOARD_SYNTHESIS.md:132-133`**
   > **Theorem D2 (pentagon sandwich)** [PROVED + VERIFIED]:
   > - Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q), where P* = C5[359,19,8,8,348] is obtained by merging N into D.
   (Upper bound on the weighted-pentagon objects; no Theta(C7) term.)
3. **`research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_dual_prover.md:53-54`**
   > 2. **[PROVED + VERIFIED] Theorem D2 (pentagon sandwich).** Let P* = C5[359,19,8,8,348] ... Then
   > **Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)**, and theta_w(P*) in [367.5885373, 367.5893002] ...
4. **`.../r3_dual_prover.md:167`** (correct consequence direction)
   > - **(a) Sealing => a weighted pentagon beats Lovasz.** Theta_w(H6) <= 367.549380 implies Theta_w(P*) <= 367.549380 < theta_w(P*).
5. **`research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:91`** — WRONG DIRECTION:
   > - Step 19 Thm D2: `Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q)` via the P*=C5[359,19,8,8,348] sandwich;
   Also `:77`: "S1 weighted-pentagon fixed-type gap — ...; Thm D2 then gives Theta(C7)<theta directly" — WRONG; and `:89-93` Bridge A says "direct logical path to Theta(C7)<theta".
6. **`research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:120`** — WRONG:
   > "... and the Step-19 pentagon sandwich (Thm D2: Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)) gives Theta(C7)<theta. Zuiddam then produces a point f in Delta(G) in the window ..."
7. **`research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md:103`** — WRONG:
   > sandwich `Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q)` (Thm D2) gives `Theta(C7) < theta(C7)`.
8. **Campaign `DIAGNOSIS.md` (original lines 68-70; file updated by root at 13:06:11):**
   original text asserted "a strict inequality C(C5,P)<lambda(C5,P) for one full-support type is a recorded theorem implying Theta(C7)<theta"; corrected paragraph now says not established as written and quotes the primary Step-19 inequalities. Campaign `PLAN.md:33-35,49-52` still describes Pod S weighted-C5 as an upper-bound track and Pod E to revisit weighted-C5 — should be relabelled not-a-proof-route.
9. **Pod S stale lines still to fix at 13:06:**
   - `pod_s_spectral/LEDGER.md:12` (S0): states "If there is full-support P with C(C5,P)<lambda(C5,P) then Theta(C7)<theta(C7)" and chain `... => Step-19 sandwich Theta(C7)<=Theta_w(H6)<=... => Theta(C7)<theta(C7)`.
   - `pod_s_spectral/CALIBRATION.md:52-54`: "The Step-19 sandwich: Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q) and C(C5,P)<lambda(C5,P) ... hence Theta(C7)<theta(C7)".
10. **Pod E OBJECT.md lines 224-231** were already corrected at 13:06:29: "CORRECTION (2026-12-21, Pod S w1 audit verified against primary Step-19 synthesis): this strict weighted-C5 gap does NOT by itself imply Theta(C7)<vartheta as written." Pod E's TRMI/EOH C1-SP-G2 candidates are independent of this reduction and remain conditional candidates (not affected).

## Structural obstruction making the corrected reading sharp

For any spectral point `f` with `f(G) <= theta(G)` pointwise for every finite graph G:
`f(C7bar) <= theta(C7bar) = 7/theta(C7)`, and since `C7 boxtimes C7bar` contains a `K7` independent set, `f(C7)f(C7bar) = f(C7 boxtimes C7bar) >= 7`; hence `f(C7) >= theta(C7)`. Combined with `f<=theta`, `f(C7)=theta(C7)`.
So no theta-strengthening pointwise bounded by theta can strictly beat theta on C7; any strict point must exceed theta on C7bar (W32.3 complement-sacrifice window `f(C7bar) in (7/f(C7), min(f(C5),7/3)]`), and no recorded weighted-pentagon construction controls f(C7).
(Independently checked by Pod V v2-w2/w1; consistent with our exact `alpha(C7 boxtimes C7bar)=7` receipt.)

## Required programme relabelling

- **Pod S S0 / weighted-C5 strict-branch reduction:** RELABELLED "NOT A PROOF ROUTE for Theta(C7)<theta without a new upper-bound reduction; independent open weighted-pentagon question (possible lower-bound/C23 route via D2(a))."
- **Pod E Parallel B / weighted-C5 corner entropy:** RELABELLED "not-a-proof-route for the strict C7 upper bound"; TRMI(1/8) and EOH(9/20,1/2) C1/SP/G2 candidates unaffected (still conditional, finite/global-minimizer caveats).
- **PLAN.md / DIAGNOSIS.md:** DIAGNOSIS already corrected by root; PLAN should follow.
- **Verdict:** inherited implication REFUTED (direction reversal + dropped fifth power); the primary weighted-pentagon inequalities themselves are valid fragments.

## Relabel status at final snapshot (13:08 EST)

- **Pod S:** LEDGER.md updated 13:06:56 (S0 marked AUDIT: NOT ESTABLISHED / direction reversed); OBJECT.md updated 13:06:38; BLOCKER.md updated 13:06:36; POD_REPORT.md 13:07:18 calls it the program-level audit's most important finding. **Pod S CALIBRATION.md (mtime 13:01:49) still contains the stale wrong chain at lines 52–54** ("Theta(C7) <= Theta_w(H6) <= ... hence Theta(C7)<theta(C7)") and should be corrected.
- **Pod E:** OBJECT.md 13:06:29 and POD_REPORT.md carry the correction; weighted-C5 corner track (e2) is an obstruction / not a proof route; TRMI(1/8), EOH(9/20,1/2) C1 candidates unaffected.
- **Campaign DIAGNOSIS.md** corrected by root 13:06:11; **campaign PLAN.md** (mtime 12:35:06) still lists weighted-C5 as an upper-bound track (lines 33–35, 49–52) and should be relabelled.
- **Verdict unchanged:** inherited implication REFUTED (reversed + dropped fifth power); primary Step-19 letter inequality and Thm D2 are valid fragments; weighted-pentagon gap independent open question, not a proof route for Theta(C7)<theta without a new upper-bound reduction.
