# c7-v-w3 — Phase-15 independent adversarial audit: sequential-entropy support/simple-bound REFUTED; Λ lower bound unproved; Q_H² carried

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-116`.
**Write scope:** `runs/phase15/pod_v_verify/c7-v-w3/` only (phase0–14 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase15 dirs only pod_e_entropy and pod_v_verify; **pod_s_spectral/pod_l_lower ABSENT**. No phase15 m4 Q_H² code updates.

## MAJOR: support-size bound H(Y|X)≥E[L(a)] is FALSE
- **Direction error:** H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a) true; but fixed (X,a), Y in at most C(n,a)2^a states ⇒ **H(Y|X,a)≤E[L(a)]** (upper, uniform maximizes entropy), not lower.
- **Explicit global counterexample H⊗H n6 u1:** product of two global H minimizers (global at u1). q_a {0:.5553985745,3:.3797042089,6:.0648972166}; **E L=2.1969647949 > H(Y|X)=1.48814336** (excess.70882143); actual gap H−L=.58806927; **Sgap=1.29689070 > actual gap**. Sgap empirical diagnostic only. My independent `audit_p15_support.py` matches Pod E w5 (`support_bound_violations:['HxH_n6_u1']`; negative steps explicit).
- Initial Pod E PHASE15_RESULTS17:34 and w2/w4 READMEs repeat invalid derivation; **BLOCKER.md and corrected PHASE15_RESULTS17:35 retract all Sgap-bound wording**; use w5/root correction. w5 status PASS = harness executed, not bound valid.

## Valid diagnostics (not proof)
- **Sgap heuristic:** positive all tested; min **+.0244143935** p1 n1 u1; H u1 .07969927; Hdef .16500610; p2 .19382736; uniform n1/n2/n3 .05485864/.45535031/.98629901; S62 .34361177; S65 .35872441; p* .38322823; BranchA .04192639. Algebra **Sgap≥κμ**, κ=ln(2u1)=**.1042845748**, true for heuristic; equality iff s=u1,a∈{0,n} a.s. (p1 n1,uniform n1,H u1); no bound on H(Y|X)/gap.
- **Λ=μ/n:** positive all known; min **p* n3 s=.6 .129620369**; next n2 S20 .14990438,S62 .16823648,S65 .17519844,p2² .19403411,p1 .234113,H u1 .254749,Hdef .301676,uniform u1 .526048. No Λ≤0/tiny, no u1-face Λ→0 found; **no uniform Λ≥Λ0 proof**; s=1 codes Λ=0 global there; even Λ bound wouldn't repair invalid Sgap step.
- **Valid R_phi/R2 (phase14 carried):** chain rule exact; H(q_i)≥φ(C_i) ⇒ H−L≥R_phi=ΣEφ(C_i)−nΛln(1/s), R2=ΣE[−ln C_i]−nΛln(1/s) valid via φ≥−lnC. **R_phi min +.15249066, R2 min +.08125121 at H u1**; positive all tested; additive products; no certified-global counterexample; **no uniform proof**.
- **Simple1−C fails at H:** Σ(1−EC)=.412153<target .450037 ⇒ R_simple≈−.037884<0 despite gap positive; cannot prove. Per-coordinate impossible (H levels2,3 deterministic C=1,φ=0). Support heuristic dead.

## m4 Q_H² carried (no phase15 update)
G=Q_(1,1,2,3) 343v deg80 edges13720 α=15 exact; product225 zero conflicts; lift C7^8 11025; no code≥226 found; θ(G²)=299.548039152⇒α≤299; θ′=θ tight no Schrijver improvement; row-fibre LP321.5625/MILP dual320 weak; **α(G²)∈[225,299] OPEN**; targets226/248/260/290 open,≥300 impossible. **α(C7^4)=108 never upper (108≤α≤112,Lean114).**

## Deliverables
- `submission.json` — 4 candidates, 6 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_p15_support.py`, `build_submission.py`, inherited phase14 receipts.
- `outputs/` — `audit_p15_support.{json,out}`, `phase15_pods_poll.log`.

**Bottom line:** Pod S/L absent. Pod E support-size bound H(Y|X)≥E L(a) is invalid/refuted by global H⊗H n6 (E L2.19696>H(Y|X)1.48814; Sgap1.29689>gap.58807); root corrected/BLOCKER retracts; w2/w4 READMEs stale. Sgap/Lambda empirical only (min Sgap .024414, min Λ .129620); no Λ lower bound. Simple1−C fails at H; Rphi/R2 valid candidate-level positive but unproved uniformly; no certified counterexample. No m4 Q_H² update; α(G²)∈[225,299] open; no Theta(C7) proof; corridor unchanged.
