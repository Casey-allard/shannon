# c7-v-w3 — Phase-9 independent adversarial audit: Pod L EXACT α(Q²)=21 proven; Pod S collision/entropy target open

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-95`.
**Write scope:** `runs/phase9/pod_v_verify/c7-v-w3/` only (phase0–8 read-only). **Env:** pinned Python.

## FINAL STATUS
**Complete computer-assisted proof of finite EXACT `α(Q_H²)=21` (equiv. α(G′)=20) now exists; all critical MILPs independently reproduced.** **NO complete proof of `Θ(C7)=θ(C7)`/theta-tightness/general weak-TRMI/closure; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**

### Pod L — proof chain audited
1. **Known90 distribution valid:** `a=#{m_x=2}` = `{0:84,1:3,2:1,3:2}`; sum22 entries0..2 clique-feasible; Aut294, Stab0 order6; raw orbit images23912. Size22 row counts m≤2 from phase4 ILP m0≥3 max19 (<22), independently audited.
2. **a=1,2,3 fixed-W infeasible independently reproduced:** independent Stab0 W-orbit enumeration exactly 1,10,198 reps equal all W orbits containing0 (a2 orbit sizes6×7+2×3=48; a3 6×182+3×7+2×6+1×3=1128=C(48,2)). Own highspy 49-binary MILP all209: **a1 1/1 kInfeasible 9.4s; a2 10/10 kInfeasible 19.1s; a3 198/198 kInfeasible 50.5s**.
3. **a≥4 infeasible independently reproduced:** own max-twos MILP (u,w binary,w≤u,m=u+w,sum22,1379 clique rows≤4,max Σw): **`kOptimal` max a=3 time91.06s, valid witness counts {0:30,1:16,2:3}, sum22, clique_ok, w≤u**. w3 kOptimal84.88s, lead91.7s same. ⇒ only a=0 binary remains.
4. **a=0 binary excluded (decisive new result):** normalization u0=1,u1=0 valid (22 not divisible by7 ⇒ ∃x∈U x+e1∉U; translate). 84 known binary orbits→6763 normalized cuts. w1 HiGHS: **`kInfeasible` 247.4s nodes18038 primal0 has_x False**, model rows8143 cols49 cuts6763 nnz158537. **My independent rebuild/re-run identical model: `kInfeasible` 402.9s nodes17697 primal0 dual0 has_x False.** No binary support outside known84.
5. Only known90 size22 row-fibre orbits exist. All90 lifts UNSAT (phase7 w3 all90 max153 nodes; phase7 w5 exhaustive AC3/MRV CSP 171 collected patterns incl all90 all UNSAT,335601 nodes,max45497,23.7s). Verified21-set lower (210 pairs0 conflicts). **⇒ α(Q²)=21 exactly; no22-set.** w1 cert `p9_result.json/p9_infeasibility_certificate.json`; lead PHASE9_RESULTS16:09; audit receipts below.
6. **Scope:** finite 49-vertex quotient result only; α(G′)=20; Θ(Q)=θ(Q)=5.216754752740535 remains OPEN; α(Q²)=21<θ(Q²)=27.21453015 finite gap only; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); no finite-only Θ bound; θ-tightness/fractional Haemers/H3 constant open; H3⇒F2<θ route dead every constant via phase6 exact U1/U2.

### Pod S — collision/entropy target open, no proof/no counterexample
- Target `||p||²≤7^{-2n/3}` or `H≥(2/3)nln7` on P_n at u1; PHASE9_RESULTS no proof/no certified counterexample.
- n1 analytic valid max collision (1+2u1²)/7=.230851<7^{-2/3}=.273276,H1.52764>1.29727. n2 sampled max collision .063173<.074680,minH2.84653>2.59455; w5 250 LP vertices maxcoll .0613628; w3 exact n2 global None. n3 hyperplane p_H collision1/49=.020408=target,Hln49=3.89182=floor,rank49 vertex; lead sparse H4.452426>floor; w2 ascent best1/49(p_H); w5 coset mixtures≤1/49,H≥ln49. n4 structured products pass. n2 level1 SDP.090852/autocorr LP.090852/pair majorization.090795 all>target; PSD equality-constraint multipliers impossible (ker A nonzero v^TMv=−||v||²<0); no SOS/copositive proof. w5 audit PASS/no discrepancies.
- Rényi-2 target stronger than entropy floor; collision violation alone doesn't refute TRMI(1/16); n3 floor3.89182 vs sufficient(17/16)nlnθ3.8226; no point between found.
- General weak-TRMI/closure OPEN; phase7 uniform-code u1 subcase valid (rate≤1/3,R≥0.081726557>1/16,direct.093411); no extension nonuniform/s>u1; no Θ(C7) bound.

## Deliverables
- `submission.json` — 8 candidates, 8 errata/scope notes; overall finite_alpha_proof YES / theta_C7_complete_proof NO.
- `submission.md` — full report.
- `scripts/` — `audit_hist.py`, `audit_fixedW_repro.py`, `audit_max_a_repro.py`, **`audit_binary_a0_repro.py`**, `audit_phase4_upper22.py`, inherited H3 scripts, `build_submission.py`.
- `outputs/` — `audit_hist.{json,out}`, `audit_fixedW_repro.{json,out}`, `audit_max_a_repro.{json,out}`, **`audit_binary_a0_repro.{json,out}`**, `audit_phase4_upper22.{json,out}`, inherited H3 receipts, `phase9_pods_poll.log`.

**Bottom line:** complete finite computer-assisted proof `α(Q²)=21` independently reproduced (fixed-W a1–3 all209 infeasible; max-a=3 optimal; normalized binary a=0 kInfeasible w1 247.4s / my run 402.9s; known90 lifts UNSAT; lower21 exact). Finite result only: θ-tightness/H3/fractional Haemers/Θ(Q)=θ(Q) open; corridor unchanged. Pod S collision/entropy target and general weak-TRMI/closure open, no proof/no counterexample.
