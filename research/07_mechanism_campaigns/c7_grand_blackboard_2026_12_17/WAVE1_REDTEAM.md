# WAVE 1 RED-TEAM AUDIT — C7 GRAND BLACKBOARD v2

**Seat:** W1-REDTEAM · **shared task:** task-20 · **tree:** tree-bba8c42c2ad1a828 · **wave:** 1 · **date:** 2026-12-17.
**Inputs read:** all 14 `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_*.md` in full, plus `AMENDMENT_1.md` in full; gates and admission rules from `CHARTER.md`, `CROSSREF_PROTOCOL.md`, `WAVE1_SEAT_BRIEFS.md`, `HISTORICAL_BASELINE_V2.md` and the seed ledger as needed.
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_REDTEAM.md`). No commit. No other file modified.

## 0. Bottom line

1. 14/14 memos read; 42 mechanism cards. No card moves the corridor. The truth anchor is unchanged: `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both branches stay open.
2. **F3 count dispute resolved — the W1-REP-01 flag is wrong.** Brute-force Burnside over the three sign-parity blocks of the degree-5 monomial module reproduces F3's six numbers exactly: orbit counts **181 / 2397 / 5061** and ordered pair-orbit counts **9,199,810 / 2,079,209,134 / 9,276,400,710** for |O| = 1, 3, 5 (60,025 / 902,776 / 1,906,884 monomials). See §2. W1-REP's Wedderburn block table itself reproduces exactly and remains valid; only its provenance-audit comparison and the 'not reproducible' conclusion must be retracted. AMENDMENT_1's attribution of these counts to `three_point_block_sdp.py` is still wrong (that file is the 3-point block SDP and contains none of these numbers).
3. **Five further corrections found.** W1-STAT-01 has a factor-n error in its displayed equivalence (correct: `g'' = E_q[a] - Phi_n <= 0` iff `Phi_n >= E_q[a]`, not `Phi_n >= E_q[a]/n`); W1-SPEC-02 falsely equates its `Phi_n>=0` inertia condition with the stronger L1 (`Theta_n>=0`); W1-COMB-03's inlined W=delta script sums over all 125 frequencies including k=0 and prints `W=1`, not delta; W1-STAT-02's 'equivalently kappa_3<=0' is only sufficient (`D''=(Var/mu)^2-kappa_3/mu`); W1-TCS-01 proves only the Polya cone `(sum x)^r f`, not a general Handelman cone. Details in §4.
4. **No card is admissible yet.** Everything is draft. Independent duplicate reviewers/graders are pending for almost all cards; cross-seat links are message-level only (no crossref graph record exists in the directory); and per CROSSREF_PROTOCOL §5 a `PROVED` status requires independent verification, so the self-labelled PROVED claims are author-PROVED pending grading.
5. Re-ran every cheap pure-Python/numpy/stdlib check embedded in the cards. All match to the printed precision except the W1-COMB-03 W-script indexing bug (a code bug, not a theorem failure; corrected computation confirms W=delta). scipy/cvxpy-dependent LP checks could not be re-run on this host (scipy absent); those are marked 'not re-run' below.

## 1. Independent checks executed in this audit

| check | source | result |
|---|---|---|
| F3 parity-block orbit + ordered-pair orbit Burnside over G=D7 wr S2 (new here) | §2, 392 group elements | 181/2397/5061; 9,199,810/2,079,209,134/9,276,400,710 — **matches F3; corrects W1-REP-01** |
| W1-REP section 5 block multiplicity script | W1_REP.md:205-264 | both 20-integer multiplicity vectors and all sums (`2869685`, `21008955902`, `10504763496`, `1906884`, `9276400710`, `4638390105`) reproduce exactly |
| W1-GEOM section 5 Burnside + Z7 scan | W1_GEOM.md:331-364 | 41/8/119, 317/17/1261, 2321/31/9514; non-coset min 7/6; 28 violations — exact |
| W1-COMB CP-COMB-01 1016-orbit defect scan | W1_COMB.md:203-220 | D mean/min/max, argmin 268, argmax 974, delta=0.09631831709 reproduce; **W as printed = 1.0, not delta** (R4); with k=0 removed W=delta to 5.6e-16 |
| W1-TCS section 7 exact rational script | W1_TCS.md:347-405 | m=143104/1534511; slack 51358/7672555; LDL pivot 1651237276/5361238125; q=-55189734/7672555; coefficient -445050014976/1534511; triangles 100->25/3, 196->49/3 — all exact |
| W1-IT section 5 W1-IT-C1 | W1_IT.md:287-324 | both audit rows (n=2 s=.60; n=3 33-code .60) and C_0..C_5 reproduce to printed digits |
| W1-IT-02 entropy-slope numbers (recomputed here) | W1_IT.md:168 | Lambda, Delta, F_s(Lambda), slack, ratio match for n=2 and n=3 |
| W1-OPALG section 4.4 free-cumulant table | W1_OPALG.md:327-370 | six rows reproduce; p3/p4=97/1133; kappa4(C5)=-25/16 — exact |
| W1-TENSOR Appendix A SWAP rank–Crofton | W1_TENSOR.md:488-562 | W=2 and all ranks/closed forms for Q=2..6 reproduce |
| W1-WILD section 6.1 28-code MMI witness | W1_WILD.md:320-373 | 28 indep=True; MMI=-0.14926048144110515; N<D; log(N/D)/28=-3.481464991616309 — exact |

**Not re-run (scipy/cvxpy absent on this host):** W1-NUM-C1 LP, W1-COMB-01 Q-Psi LPs, W1-COMB-02 triangle LP, W1-GAME LP parts, W1-CONIC-01 numeric probe, W1-GEOM-03 `linprog` LP and 33-code design-defect. W1-GEOM-03 additionally has no inline code (R7).

## 2. F3 orbit-count dispute — resolved (record correction)

**What F3's six numbers are.** Let G = Aut(C7^2) = D7 wr S2, |G| = 392, acting on the 49 variables x_v, v in Z7^2. Degree-5 monomials partition by sign parity O = {v : exponent_v is odd}. G preserves |O|, and the three G-invariant parity classes have sizes

- |O|=1: `49 * C(50,2) = 60,025`
- |O|=3: `C(49,3) * 49 = 902,776`
- |O|=5: `C(49,5) = 1,906,884`

and sum to `C(53,5) = 2,869,685`. A direct Burnside count over all 392 elements (cycle types, DP counting fixed monomials with exactly k odd exponents) gives:

| parity class | monomials | G-orbits | ordered pair-orbits | unordered pair-orbits |
|---|---:|---:|---:|---:|
| |O|=1 | 60,025 | **181** | **9,199,810** | 10,024,667 |
| |O|=3 | 902,776 | **2,397** | **2,079,209,134** | 2,121,581,603 |
| |O|=5 | 1,906,884 | **5,061** | **9,276,400,710** | 9,460,710,405 |

**Why W1-REP-01 got it wrong.** W1-REP computed orbits on the *whole* degree-5 space (`m_trivial=7639`) and on the *squarefree* subspace (`5061`) only, then compared those to F3's three block counts and declared 181/2397/9.2M/2.08B 'not reproduced' (W1_REP.md:46,71,80,286,360). In fact 181+2397+5061 = 7639 = exactly W1-REP's all-monomial `m_trivial`, and 5061 / 9,276,400,710 are exactly its squarefree `m_trivial` / `sum m_lambda^2`. These are the same module viewed in the sign-parity basis of W1-CONIC-02: `2,869,685 = 60,025 + 902,776 + 1,906,884` (49 blocks of 1225, 18,424 blocks of 49, 1,906,884 scalars). F3's six numbers are all correct as parity-block counts.

**Required corrections.** (i) W1-REP-01 §1, statement Provenance audit (l.71), broken assumption B1 (l.80), kill-test outcome (l.286) and 'honest status' (l.360) must state that the F3 counts reproduce on the three parity blocks; the 20-block table is unaffected. (ii) W1-TCS.md:431 ('provenance warning stands') and W1-CONIC.md:582 ('not verified by this seat') should be updated to verified-by-red-team. (iii) AMENDMENT_1.md:8 names `three_point_block_sdp.py`; that file is `research/07_mechanism_campaigns/c7_discovery_lab/checks/three_point_block_sdp.py`, an n=k 3-point block SDP, and contains none of the F3 numbers (they appear in no repo `.py`). The six numbers need a named/reproducible derivation in a correction note; no numeric dispute remains.

## 3. Per-seat audit (all 14 files)

| seat | cards (reported status) | audit result and main issues |
|---|---|---|
| W1-COMB | 01 NUMERICAL; 02 NUMERICAL negative; 03 PROVED core+NUMERICAL | Q-Psi d=13 and triangle LP not re-run (scipy absent); internal ratios consistent. Defect scan numbers reproduce exactly, but W=delta script is indexed over all 125 k (R4). C5 PASS cites the archived d<=11 C5 Q-Psi grid (not re-run here). |
| W1-CONIC | 01 CONDITIONAL; 02 CONJECTURE; 03 CONJECTURE | 01 face–Schur proof sketch is sound under H1/H2; L-CONIC-1 open; probe not re-run. 02 parity counts verified (§2) and agree with F3. 03 restates FTC-1/AG-1; no SDP run. No new all-n bound. |
| W1-GAME | 01 PROVED lemma+NUM; 02 REFUTED candidate; 03 identity PROVED+CONJECTURE | 01 CE/CCE collapse lemma proof checked (valid); LP values not re-run. 02 E4 kill is valid. 03 repeats C1/LC object; merge (see §5). |
| W1-GEOM | 01 CONJECTURE; 02 PROVED+REFUTED subclaim; 03 NUMERICAL | Burnside and Z7 numbers reproduced exactly. 03 LP-unboundedness and 33-code design defect have no inline code (R7); n=4 SDP not run. CITE-GEOM-STAT-01 state disagrees with W1-STAT (R8). |
| W1-IT | 01 CONJECTURE; 02 CONJECTURE; 03 CONJECTURE (FS-theta REFUTED) | IT-01 is the cleanest live object; both audit rows reproduced (n=2 conditional on G2, n=3 33-code). IT-02 numbers recomputed exactly. IT-03 relies on archived solver runs; no new computation. |
| W1-LOGIC | 01 CONDITIONAL; 02 CONDITIONAL; 03 PROVED (restatement) | LOGIC-01 restriction + moment-functional proof read and is correct; NS computational pre-registration not re-run. LOGIC-02 is packaging of known conditional; LOGIC-03 restates known facts. |
| W1-NUM | 01 CONDITIONAL+CONJECTURE; 02 CONJECTURE; 03 CONDITIONAL+CONJECTURE | NUM-C1 LP not re-run (scipy absent); NUM-02 construction unbuilt; NUM-03 n=3 leaf unrun. No mathematical error caught; honest about open leaves. |
| W1-OPALG | 01 CONJECTURE; 02 CONJECTURE; 03 REFUTED positivity + NUMERICAL | OPALG-03 exact table reproduced (kappa4(C5)=-25/16). OPALG-01 theta-body lemma L1 unproved; OPALG-02 all-G rigidity remains a strong conjecture; no solver re-run. |
| W1-REP | 01 NUMERICAL; 02 CONJECTURE; 03 CONJECTURE | Wedderburn table reproduced exactly. F3 flag wrong (R1). REP-03 type counts n=3,4 not re-run; C5 = NOT RUN, so calibration quartet incomplete. REP-02 Loewy values not re-run. |
| W1-SPEC | 01 CONJECTURE; 02 CONJECTURE; 03 REFUTED candidate + Theorem A PROVED | Theorem A is correct (power mean + Tr M=|V|) and trivial for p>=1. SPEC-02 conflates Phi_n>=0 with L1/Theta_n>=0 (R3). SPEC-01 no solver run. C5 window arithmetic correct. |
| W1-STAT | 01 CONJECTURE (all-s REFUTED); 02 CONJECTURE; 03 NUMERICAL | STAT-01 factor-n equiv error (R2); STAT-02 kappa3 'equivalence' too strong (R5); STAT-03 no-go finite check not re-run; all-s scan not re-run. |
| W1-TCS | 01 PROVED; 02 CONJECTURE; 03 PROVED LP value | All exact rational numbers reproduced; TCS-02 only local leaf; TCS-03 CG identification conditional on external theorem. 'Handelman' label overbroad (R6); F3 note now stale. |
| W1-TENSOR | 01 L1 PROVED+CONJECTURE; 02 CONDITIONAL; 03 CONJECTURE | Appendix A ranks/closed forms reproduce. F1 adjudication is a conditional synthesis of Stage-34-dependent closures; CEL and g_lambda open; T3 unbuilt. |
| W1-WILD | 01 REFUTED universal+CONJECTURE+CONDITIONAL; 02 PROVED; 03 PROVED ceiling | 28-code MMI reproduced exactly; WILD-02 comparability proof is correct (0/128 transitive orientations, not re-run); WILD-03 is a closure for its stated class; no all-n bound. |

## 4. Corrections and defects (ranked by severity)

**R1 — F3 dispute (see §2).** W1-REP-01's 'not reproducible' flag is wrong; F3's parity-block counts, pair-orbit counts and CONIC-02 block sizes all reproduce. Fix W1-REP-01 and AMENDMENT_1's attribution; do not retract the Wedderburn table.

**R2 — W1-STAT-01 factor-n slip.** `g_n''(beta) = E_q[a] - Phi_n(s)` (line 47) implies `g''<=0 <=> Phi_n >= E_q[a]`, NOT `Phi_n >= E_q[a]/n` as written in the title, (star), assumption S3, T1 and §6.5. Own numbers: n=2,s=.60 has Phi=1.31266454128, E=.299808754171, E/n=.149904377: g''=-1.0128558, while `Phi>=E/n` is trivially satisfied by factor 8.76. The n=2 list 2.675/0.7446/1.0132 is `Phi-E` (= -g''), consistent with the correct formula; the n=3 entry 3.03534 is `Phi-E/n`, whereas the true `Phi-E` is 2.74642 (g''=-2.74642). Correct every 'Phi_n >= E_q[a]/n' to `Phi_n >= E_q[a]` (or use `Phi_n/n >= E_q[a]/n`). The window numerical test (g''<0) still passes the corrected inequality; margins must be relabelled. Note `Phi-E-C1 = 2 sum_j c_j^2 (1-lambda_j)^2/lambda_j >= 0`, so C1>=0 implies the corrected inequality but is not equivalent to it.

**R3 — W1-SPEC-02 false equivalence.** Line 132 says the bordered-pencil inertia condition is 'Equivalently 2 Var_p(h)+E_q[a] >= Var_q(a) (L1, C7-HIST-019)'. The inertia condition `(|T|,1,0)` is equivalent to `Phi_n>=0` (LC); `2Var_p(h)+E>=Var` is L1, i.e. `Theta_n>=0`, which is stronger than LC: `Phi_n = Theta_n + 2 sum_j c_j^2(1/lambda_j-1) >= Theta_n`. The chain is `C1>=0 => Theta_n>=0 => Phi_n>=0`; none is reversible in general. Replace the 'Equivalently' clause by `Phi_n>=0`; the matrix algebra and the n=1 inertia table are unaffected.

**R4 — W1-COMB-03 W=delta script bug.** In the CP-COMB-01 snippet (W1_COMB.md:217) `Ws` sums `F[i]*L(k)` over all 125 k in K_3, including k=(0,0,0). That term is `L(0)p(0)=M/theta^3`, so the script prints `W min 1 max 1` (the recorded output line 225), not delta=0.09631831709. Add `if K[i]!=(0,0,0)`; this audit confirms then W=delta on all 1016 orbits (max deviation 5.55e-16). The D spectrum (mean .0611706, min .0502197 at orbit 268, max .0774424 at orbit 974) reproduces exactly. The theorem and the 'W=delta' claim are true; only the inlined script and transcript need repair.

**R5 — W1-STAT-02 cumulant equivalence overstatement.** With mu=E|I|, `D_n'' = (Var/mu)^2 - kappa_3/mu`. `D_n''>=0` is therefore not equivalent to `kappa_3<=0` (that is only sufficient). Check: n=1,beta=0 gives mu=1.93103, Var=.61593, kappa3=-.14810, D''=.1784334 matching the table; n=2,beta=0 gives D''=.1154285=/2 .057714 matching its table. Replace 'equivalently' by the exact formula / sufficient sign statement.

**R6 — W1-TCS-01 'Polya/Handelman' scope.** The proof (and all verified arithmetic) covers the Polya cone `{(sum_i x_i)^r f(x) : r>=0}`. A general Handelman certificate (products of nonneg linear forms / arbitrary nonnegative-coefficient multiplier) is not defined or excluded here; the headline should say Polya cone unless that reduction is supplied. The rational certificate itself is exact: `q(alpha)=-55189734/7672555`, coefficient `-445050014976/1534511 < 0`, and the all-r argument is sound.

**R7 — W1-GEOM-03 numbers not reproducible from the memo.** The `linprog` status-3 (unbounded) LP results and the 33-code design defect `0.2344709` appear only in prose; line 252 claims '(Embedded code object in §5)' but §5 contains only the Burnside/Z7 script and says Part 3 was run separately in /tmp. No script or transcript is inlined. Supply the LP/defect script or downgrade these numbers to unreproduced.

**R8 — Cross-link state asymmetry.** W1_GEOM.md:189 lists CITE-GEOM-STAT-01 as accepted; W1_STAT.md:127,184 says proposed / mirror pending. Reconcile. Scanning all CITE ids found only this pending-state mismatch plus benign optional/declined ids. All 85 distinct CITE ids are message-level only: no crossref_graph.jsonl exists in the directory, so admission rule 8 is unsatisfied for every card.

**R9 — Calibration accounting.** Many cards enter `C5 = PASS` when they make no C5 claim; this is not a replay and should be `N/A (reason)` (e.g. W1-IT-01, W1-IT-02, W1-IT-03, W1-SPEC-02, W1-STAT-01/02, W1-REP-01 structural). W1-REP-03 has C5 = NOT RUN, so its quartet is incomplete and blocks admission. G27 is genuinely exercised only by W1-GAME-02 (passes with an unsound candidate — a useful separation warning) and W1-SPEC-03 (correctly fails as a candidate); W1-OPALG-01 is consistency-only; the rest are N/A. W32.3 is actually passed only by the killed W1-GAME-02 interpolation and used as a window in TENSOR-02; all others N/A. No unexplained FAIL exists; false candidates fail their intended controls.

**R10 — Admission/status.** Every memo is a draft. Independent dup_check reviewers and independent graders are pending for almost all cards; several self-reported 'EXTENDS' message verdicts exist (e.g. CONIC, TCS-03) but are not graph records. By CROSSREF_PROTOCOL §5, `PROVED` requires independent verification; therefore W1-TCS-01, W1-TCS-03, W1-GEOM-02, W1-GAME-01/02, W1-LOGIC-03 and similar self-labelled PROVED cards cannot be admitted at PROVED yet (treat as author-PROVED pending grader). W1-REP-01/03 have no independent replica. No claim is admissible before CRO admission.

**R11 — Seed-ledger wording.** C7-HIST-019's parenthetical '(equivalently Phi_n >= E_q[a])' is not equivalent to its C1 definition: numerically n=2,.60 has Phi-E=1.012856 but C1=.260627; C1 = Phi-E - 2 sum_j c_j^2(1-lambda_j)^2/lambda_j. The correct implications are C1>=0 => Phi>=E>=0. Correct the ledger wording when R2 is applied.

## 5. Duplicate / circular-citation audit

**Duplicate clusters (merge at ledger level; do not count as independent novelty).**

| cluster | cards | recommendation |
|---|---|---|
| C1 / LC response-Dirichlet budget | W1-IT-01 (T-IT-1), W1-SPEC-02, W1-STAT-01, W1-GAME-03; W1-LOGIC-02 consumes it | One canonical claim C7-HIST-019. IT-01 carries the audit numbers; the other three are reformulations/proof objects. Credit once, not four times. |
| G2 finite gate | W1-CONIC-01, W1-SPEC-01, W1-TCS-02, W1-GAME-01 | Four alternative certificate routes for the same finite gate; one ledger gate; do not double-count. |
| Gamma3 | W1-REP-01 + W1-CONIC-02 | Complementary (Wedderburn vs sign parity); combine; both confirmed by the F3 state. |
| Type-symmetric moment SDP | W1-REP-03, W1-CONIC-03 | Both restate AG-1/Step-23 R2 and FTC-1 respectively; merge/alias as one programme; low novelty admitted by authors. |
| Char-7 local algebra | W1-REP-02, W1-NUM-02 | Distinct outputs (Loewy invariants vs unbuilt apolar 48-dim construction) but overlapping module; CRO must confirm no duplicate. |
| Face-I / spectral point candidates | W1-SPEC-03, W1-GAME-02, W1-GEOM-03, W1-TENSOR-02 | All negative/conditional; GAME-02 and SPEC-03 are kills; no live point produced. |
| Proof-system no-gos | W1-TCS-01, W1-TCS-03, W1-LOGIC-01, W1-LOGIC-03, W1-GAME-01, W1-WILD-02, W1-GEOM-02, W1-WILD-03 | Different proof systems; several are restatements of archived facts (LOGIC-03, WILD-03, GAME-01, parts of GEOM-02) and should be carried as calibration/closure, not novelty. |
| K-flat / design | W1-COMB-03, W1-IT-03 | Same design language, different claims (R0 defect vs FI-4 entropy); acceptable. |
| Tracial | W1-OPALG-01, W1-OPALG-02 | Distinct (SDP ceiling vs projection rigidity). |

**Circular citations.** I found no closed logical support cycle. The only `requires` chains are W1-LOGIC-02 -> W1-IT-01 / W1-TCS-02 and W1-IT-02/03 -> LC/SP, none of which feeds back. However: (i) W1-IT-01, W1-SPEC-02, W1-STAT-01 and W1-GAME-03 all state the same conjecture and several cite each other as 'equivalent'/'extends' — this is shared-object repetition, not independent confirmation; (ii) all cross-seat acceptances are message-level and no graph record exists; (iii) several 'independent reviewer' verdicts are self-reported in the author's memo (e.g. CONIC's and TCS's), not CRO records. Treat all such verdicts as unconfirmed.

## 6. Vacuity / calibration notes

- Definitional or restatement content that must not be sold as new theorem: W1-STAT-02(i) (explicitly a tautological rewrite), W1-SPEC-02 (truth value equals LC), W1-LOGIC-02 (proof DAG packaging), W1-REP-03 (restates AG-1/Step-23 R2), W1-CONIC-03 (restates FTC-1), W1-GAME-01 (elementary LP collapse), W1-WILD-03 (ceiling for the stated class), W1-TCS-03 CG identification (external untrusted theorem; the LP value is exact).
- W1-LOGIC-01 proof is genuine and complete as written (restriction of a Boolean-plus-size refutation to an alpha-variable cardinality instance; moment functional L_d(x_T)=C(k,|T|)/C(N,|T|) is dual-feasible for d<=N). The NS computational pre-registration was not re-run here.
- W1-TCS-01 arithmetic verified (see §1); only its Handelman scope overstates (R6). W1-TENSOR-01 rank–Crofton arithmetic verified; CA remains an unproved existential.
- Most `vac = PASS` entries are assertions ('uniform fails the hypothesis') without a separate run; they are plausible but not independently checked. The strongest genuinely non-vacuous items are the explicit counterexamples/kills: W1-WILD 28-code, W1-STAT all-s branch, W1-SPEC-03 p>=1 collapse, W1-TCS-01 coefficient witness.
- No `.md` card reports a new numerical upper bound on Theta. Every card that touches Theta says no corridor move; this audit agrees.

## 7. Top 5 live cards (ranked)

Ranking: soundness after audit × closeness to a Θ-relevant route × testability. None are admitted yet; all need independent grading.

1. **W1-IT-01 (C1 response–Dirichlet LC budget, T-IT-1).** Cleanest live object and the restored top-priority F6 route: all-n `C1=2Var_p(h)+E-Var_q(r)>=0` at every KKT minimiser; verified n=2 (.60) and n=3 33-code audit numbers; `C1>=0 => Theta_n>=0 => Phi_n>=0`; LC+SP+P3 gives Θ<θ. Missing lemma is precisely stated and still open. Merge the other C1-family cards into it.
2. **W1-CONIC-01 (KKT face–Schur stratification for G2).** Exact finite reduction of the only finite gate in that chain: proper principal blocks PD, all active faces `Q_I>=0 on R_I`; the proof is sound under the recorded H1/H2; missing lemma L-CONIC-1 is explicit. Conditional and finite-gate only, but it has a concrete pre-registered path and a cheap probe.
3. **W1-TCS-01 (exact rational Polya-cone no-go at s=3/5).** The only fully verified new no-go theorem: exact rational zero p*, negative coefficient at degree 8 and the all-r rounding argument; kills the nonnegative-coefficient Polya cone at the G2 threshold. Scope wording to Polya (R6); no Θ move.
4. **W1-REP-01 (Wedderburn block reduction of the Gamma3 degree-5 Gram cone).** Reproduced 20-block multiplicity table (all-monomial and squarefree), exact dimension/pair-orbit sums; after R1, the F3 arithmetic is confirmed. Large blocks (58,565 / 38,916 dense) and no all-n lemma remain; still the strongest exact finite structural reduction.
5. **W1-CONIC-02 (Gamma3 sign-parity block decomposition / sparse subcone).** Verified block decomposition `2,869,685 = 60,025 + 902,776 + 1,906,884`; matches F3's parity blocks; defines the proper sparse subcone Gamma3^[1,5] (parity-5-only killed). No SDP run; pairs with W1-REP-01 as its symmetry reduction.

**Next bench:** W1-TCS-02 (exact local KKT leaf, full rational tree unbuilt), W1-GEOM-01 (b_4 pre-registered test), W1-REP-03 / W1-CONIC-03 (merge; type-limit calibration unrun), W1-NUM-01 (Hasse-norm structural reduction; n=2 leaf open), W1-TENSOR-02 (CEL conditional), W1-COMB-01 (LP boundary).

## 8. Top 5 killed claims (ranked by significance)

1. **W1-REP-01's claim that F3's 181/2397/9.2M/2.08B are not reproducible** — killed by the parity-block Burnside check (§2); all six numbers correct; keep the Wedderburn table, fix the provenance paragraph.
2. **FC-1/CJ-3 inference 'theta-rate => K-flatness D->0'** (corrected in W1-COMB-03) — not implied by R0; lambda_2=0.753<1 lets delta decay subexponentially while D stays nonzero; R0 bound `D<=delta/lambda_2^n` diverges. The K-flatness conjecture itself (KF) remains open, and a proof of KF would need a separate transfer lemma.
3. **Universal holographic MMI on zero-error code entropy vectors (W1-WILD-01a)** — killed by the explicit 28-code in C7^3 with MMI=-0.14926048144110515 nats; exact integer N<D certificate; re-run here.
4. **Schatten-p p>=1 fitting as a new multiplicative spectral point (W1-SPEC-03 candidate)** — killed by Theorem A: for every graph and p>=1, `F_p(G)=|V(G)|` (trace + power mean, M=I attains); on C7 this is 7>theta and G27 blind. The p<1 values were already above theta.
5. **All-s thermodynamic second-law extension W1-STAT-01 (`g_n''<=0` for all s)** — refuted numerically at n=2: support jump 14->12 at s≈.707, g''>0 on [.708,.90]; the window-restricted claim survives (after R2 correction).

**Also killed / refuted (not in the top five):** W1-GAME-02 interpolation Phi_lambda=theta^{1-lambda}theta_bar^lambda (unsound at E4: Phi_0.05(E4)=3.732<4); W1-GEOM-02 small-doubling=>coset subclaim (28 non-cosets, min ratio 7/6); W1-OPALG-03 free-cumulant positivity (kappa4(C5)=-25/16<0); W1-COMB-02 orbit-unsymmetric 4-point/triangle LP lever at n=2 (optimum theta^2, no cut); W1-TCS-01 Polya cone at exact G2 (verified negative; Handelman wording caveat); W1-WILD-03 single-region/geodesic volume ceiling (blind: rate floor >=3.5>theta); W1-REP-02 covariant M2 route (mod-7 local-algebra no-go); W1-GEOM-03 natural Fourier-embedding spherical LP (unbounded; numbers lack inline script); W1-TENSOR-01 coherent-orientation lower bound (negative rank–Crofton excess; CA still open).

## 9. Required actions for CRO / Lead

- Apply R1 corrections to W1-REP-01 (provenance audit, B1, kill-test outcome, §11) and to AMENDMENT_1's attribution; append the parity-block derivation/numbers (this file §2). Update W1-TCS.md:431 and W1-CONIC.md:582 accordingly.
- Apply R2 (W1-STAT-01), R3 (W1-SPEC-02), R4 (W1-COMB-03 script/transcript), R5 (W1-STAT-02 wording), R6 (W1-TCS-01 scope), R7 (W1-GEOM-03 missing script), R8 (link state), R11 (seed ledger C7-HIST-019) before admission.
- Normalize calibration labels: empty `C5=PASS` -> N/A; W1-REP-03 C5 NOT RUN blocks its admission; keep GAME-02/SPEC-03 as correct calibration kills.
- Do not admit any node yet: assign independent graders/dup reviewers, record every message-level CITE edge in the crossref graph, and downgrade self-labelled PROVED to 'author-PROVED pending grader' until §5 is satisfied.
- Wave-2 priority: (1) independent replay of the §1 checks; (2) G2 via W1-CONIC-01 faces or W1-TCS-02 rational tree; (3) attack the all-n C1 inequality plus SP; (4) build the W1-REP-01 + W1-CONIC-02 sparse Gamma3 SDP at n=2; (5) run the cheap W1-REP-03 n=2 type calibration and W1-GEOM-01 b_4 SDP.

*End of WAVE1_REDTEAM.md — W1-REDTEAM, task-20, tree tree-bba8c42c2ad1a828. No commit.*