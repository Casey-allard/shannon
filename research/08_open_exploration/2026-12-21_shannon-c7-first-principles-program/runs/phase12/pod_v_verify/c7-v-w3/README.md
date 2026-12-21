# c7-v-w3 — Phase-12 independent adversarial audit: m=4 independent-line quotients + period-7 quotient diagnostic

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-108`.
**Write scope:** `runs/phase12/pod_v_verify/c7-v-w3/` only (phase0–11 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7); corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Theta-tightness of m=4 quotients open; only one-way Θ(Q_H)=θ(Q_H)⇒Θ(C7)=θ(C7).

### m=4 independent-line quotients — VALID with corrections
- **Lines/orbits:** 400 projective lines; **360 independent** (H∩D4={0}), 40 hit; signed coordinate perms order384; **8 orbits** not5: reps/sizes (0,0,1,2)24,(0,1,1,2)48,(0,1,1,3)48,(0,1,2,3)32,(1,1,1,2)32,(1,1,1,3)32,(1,1,2,2)48,(1,1,2,3)96. Independent `audit_m4_theta.py`.
- **Quotients:** 343 vertices, S=π(D4\{0}) distinct cosets; π not injective on D4 generally; degrees **62,68,72,74,76,78,80,80**; edges10633,11662,12691,13720,12348,13377,13034,13720; simple symmetric connected Cayley.
- **θ:** target θ(C7)^4/7=17.307456172184565. **Six Lovász θ-tight orbits:** (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3). Non-tight θ: (0,0,1,2)=11.006915699, (0,1,1,3)=16.576864043. **Schrijver θ′ tight FIVE** excluding(0,1,1,2) (θ′=17.180196128; θ′(0113)=15.367024989). **Wildcard “five theta-tight” is θ′ set mislabeled; actual 8 orbits/six θ-tight.** Pod S root/Pod L root/Pod V w5 correct; Pod L w5 p12_summary/lead initial mislabel; Pod S w4 02_theta_lp values10688/6797 erroneous. Values numerical LP, not exact algebraic cert.
- **Lifting:** valid even noninjective: preimage independent size7^n; α^H(C7^{4n})=7^nα(Q_H^n); Θ(C7)^4≥7Θ(Q_H). If Θ(Q_H)=θ(Q_H)=target then Θ(C7)=θ(C7); one-way open.
- **α partial:** (0,0,1,2) exact10 independent MILP kOptimal (my rerun). Exact15 for (1,1,2,3) (w3 direct kOptimal15,78.3s) and (1,1,1,3),(1,1,1,2) (verified15 + upper15 via retained α(C7^4)=108 ⇒7m≤108⇒m≤15). 14≤α≤15 for (0,1,2,3),(1,1,2,2),(0,1,1,2),(0,1,1,3) (verified14, no15; upper15 via108). No16/17 witness; θ floor≤17. **Not all five exact.**
- **New finite lifts:** 15-set→105 words C7^4 rate105^{1/4}=3.201085873; 14→98 rate3.146346284; both **below** carried3.2588407547; no corridor improvement.
- **α(Q_H²)≥300 IMPOSSIBLE:** θ(Q_H²)=θ(Q_H)²=17.307456172²=299.5480391520896<300 ⇒α≤299. Product baseline196/225; no construction; open. Wildcard target contradicts θ.

### Period-7 quotient diagnostic — θ claim not reproduced/refuted under natural quotient
- Exact21-set in old Q_H² has unique translation period g=(1,0,5,6) order7. Natural Q'=Q_H²/<g> 343 vertices, degree312, edges53508. Explicit3 independent cosets + independent HiGHS MILP **kOptimal α(Q')=3** witness verified (my run ~12s).
- Lifting bound arithmetic valid: θ(Q_H)²/7=27.214530150240957/7=3.887790021462994.
- **My independent Delsarte θ LP on Q' gives 3.31766720739416, NOT wildcard6.168585526.** θ<lifting bound3.887790, so θ upper is stronger and no negative theta-tightness obstruction follows. Wildcard θ/diagnostic unsupported under natural quotient; different graph definition absent.

## Deliverables
- `submission.json` — 5 candidates, 8 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_m4_theta.py`, `audit_m4_alpha.py`, `audit_period7.py`, `build_submission.py`.
- `outputs/` — `audit_m4_theta.{json,out}`, `audit_m4_alpha.{json,out}`, `audit_period7.{json,out}`, `phase12_pods_poll.log`.

**Bottom line:** m=4: 8 orbits, six Lovász θ-tight/five θ′-tight (wildcard five mislabel); α exact only partial (0012 exact10;1123,1113,1112 exact15 with retained α(C7^4)=108; others14–15); new lift105 rate3.201<carried3.25884 finite only; α(Q_H²)≥300 impossible (ceiling299.548). Period-7: α=3 verified, lifting bound3.887790 valid, but θ=3.317667 not6.168585526 ⇒ wildcard negative theta-tightness diagnostic not reproduced. No complete Θ(C7) proof; corridor unchanged.
