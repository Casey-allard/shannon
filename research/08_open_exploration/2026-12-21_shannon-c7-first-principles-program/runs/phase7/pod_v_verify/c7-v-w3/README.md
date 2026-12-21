# c7-v-w3 — Phase-7 independent adversarial audit: Pod L exact α(Q²) + Pod S weak-TRMI / hit-code claims

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-87`.
**Write scope:** `runs/phase7/pod_v_verify/c7-v-w3/` only (phase0–6 read-only). **Env:** pinned Python.

## Final status at lead close
Audited Pod L phase-7 outputs and Pod S phase-7 weak-TRMI/hit-code outputs (Pod S phase7 appeared after start; no Pod S root PHASE7_RESULTS at close). Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

### Pod L — `21 ≤ α(Q²) ≤ 22`, exact OPEN; no 22-set; NO upper21 proof
- Canonical known union **90 Aut-orbits**, all lifts UNSAT. Resumed MILPs all **`kTimeLimit`**, none infeasible/status2:
  * w3: known90 lifts all false (maxnodes153, 53.1s), MILP `kTimeLimit` elapsed85.8s orbits90 new0 completed false.
  * w4: initial90 total90 cuts10691 completed false `kTimeLimit` elapsed180.9s interval[21,22]; earlier bad all-zero solution; second run no new.
  * w1: `state_p7` completed false known90 new0; second run no new.
  * lead: repeated trials `kTimeLimit` no primal/new; `mcmc_log` steps0/acc0 buggy; `p7_sym` lex-symmetry no result; `sampled_new_orbits.json` new=[].
- **Transient w3 bug**: first `resume_random_highs.py` run on time limit with `col_value=None` treated zero vector as `m`, logged "NEW orbit total91" and saved bogus all-zero `progress_random.json`; fixed to skip None/invalid, old file removed, current log "invalid/zero primal sum0 max0 miss1". Do NOT cite orbit91/all-zero; known remains90.
- w5 exhaustive CSP on **171** known/random feasible size-22 patterns all UNSAT (335601 nodes, 23.7s) but **not** canonical full orbit coverage; not proof α=21.
- Phase-4 upper22 chain independently re-audited valid; bounds `[21,22]`; no θ-tightness/fractional Haemers improvement. Phase6 Pod L PHASE6_RESULTS §2 H3 text stale (numeric ρ₂≤4.0065661); phase6 Pod S exact U1/U2 supersede; phase7 w2 summary correct.

### Pod S — weak-TRMI/hit-code
- **Proved:** hit-property linear code over F7 has rate `k/n ≤ 1/3` (Alon–Füredi polynomial `P=∏((x·g_j)²−9)`, degree2n, `P(0)≠0`; checked). Direct sums `span(1,2,3)` tight at rate1/3 (verified k=1..5 all nonzero messages hit, P0 mod7 nonzero).
- **Proved subcase:** weak-TRMI(β) for β≤1/16 on uniform-code u1 minimizers: `R ≥ [(2/3)ln7−lnθ]/lnθ = 0.0817265570919 > 1/16`. Direct R=0.093411091947. Lead quote 0.08196 was typo; corrected. w5 exact `u1_cert` verifies W_u1 eigen, uniform p, `W^⊗3p=θ^-3 1`, N_a/H; w3 exhaustive n3,k1 count8 rate1/3 R.093411; face samples n2/n3 minR .58/.70 >1/16 (not exhaustive).
- **Open:** general weak-TRMI(β) on `[u1,3/5]` for all global minimizers; non-uniform u1 faces and s>u1 global minimizers only sampled; reductions valid (R≥(H−L)/L; sufficient H≥(17/16)L). Outside window s=.7-.95 n2 crystals .0607-.0616<1/16 so upper end3/5 essential. TRMI(1/8) already refuted at u1 boundary R=0.093411<1/8; weak β≤1/16 survives this class. No closure proof; no Theta bound.

## Deliverables
- `submission.json` — 6 candidates, 7 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_p7_weak_trmi.py`, inherited phase6 H3/phase4 upper22 audit scripts, `build_submission.py`.
- `outputs/` — `audit_p7_weak_trmi.{json,out}`, `audit_phase4_upper22.{json,out}`, inherited H3 receipts, `phase7_pods_poll.log`.

**Bottom line:** no exact α(Q²), no upper21 proof; known90 orbits all UNSAT but MILPs time-limited; theta-tightness/H3 unchanged. Pod S proved hit-code rate≤1/3 and weak-TRMI(1/16) only on uniform-code u1 class; general weak-TRMI/closure open. No complete proof; corridor unchanged.
