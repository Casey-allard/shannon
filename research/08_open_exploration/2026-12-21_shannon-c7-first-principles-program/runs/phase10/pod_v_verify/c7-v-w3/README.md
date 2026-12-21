# c7-v-w3 — Phase-10 independent adversarial audit: entropy-gap proof attempts/counterexamples (Pod S + Pod A)

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-99`.
**Write scope:** `runs/phase10/pod_v_verify/c7-v-w3/` only (phase0–9 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of `Θ(C7)=θ(C7)`/`Θ(C7)<θ(C7)`/entropy-gap/weak-TRMI after Phase10; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Both Pod S and Pod A: **no proof and no certified counterexample** to `||p||²≤7^{-2n/3}`, `H≥(2/3)nln7`, `H≥(17/16)L_n`, `H≥L_n+c n (c>0)` for all window global minimizers. All known candidates pass; min c=.0980115451 at u1 hyperplane n3; H−(17/16)L=+.069173.

### Pod S — valid weaker bound, negative/corrected copositive, no proof
- **w3 n2 max-atom fill entropy VALID WEAKER:** `M=θ^-2=.09085197228222658`, k=11, r=.0006283048955; `H≥−11M lnM−r lnr=2.4016489393520914 > L2=2.3985237751601` (margin+.003125164). Analytically provable via `p_x≤θ^-2`; my independent audit matches. **But <(17/16)L2=2.548431511 (−.14678) and <floor2.594546865**; insufficient for TRMI/Theta.
- **Structural (w2/w4):** independent count57 projective lines→exactly8 allowed (list matches w2); F7² none; 56 affine hyperplane cosets all equality Hln49,collision1/49; mixtures collision≤1/49,H≥ln49 span≤55 of218-dim face not exhaustive. Max atom n3 θ^-3=.027384293>1/49=.020408 ⇒ p_x≤1/49 false; atom cap insufficient. Single-swap p_H isolation14406 supports0 feasible reported only. n2 global DNN gap~3e-4 uncertified.
- **Copositive S+N VALID NEGATIVE/CORRECTED:** w1 all6 runs unbounded; lead unbounded; w5 literal max trivial (`M=−λbbᵀ,S=0,N=−I+λ11ᵀ`); meaningful min c SCS .0908519722814/CLARABEL .0908519729058≈θ^-2>.0746797084; no collision cert; earlier "infeasible at target" superseded.
- **SOS/relaxations:** naive degree2 PSD multiplier impossible on ker A; level1 .0908520328, autocorr .0908519723, pair majorization .0907952843, max atom .0908519723, Delsarte LP .090851972(n2)/.027384293(n3) all>targets; no higher-degree SOS/copositive proof.

### Pod A — new nonlinear CE lower bound positive at candidate; n1 exact; n2 KKT only; no proof
- **w3 CE VALID NEW PARTIAL:** Gibbs coupling marginals=p via KKT; `H(p)−L_n=H(Y|X)−nΛ_n ln(1/s) ≥ Σ p_x h(p_x/m_n)−nΛ_n ln(1/s)`; I verified algebra/constants. At u1 hyperplane n3: h(t)=.56749290875, nΛln(1/s)=.45003704701, RHS=.117455861744>0 (actual gap .294034635371). Uniform positivity open; Rényi-monotonicity family ≤L_n trivial; max atom alone insufficient.
- **w2 n1 exact global:** support{0,1,2,3,5}, m1=(1+s−s²)/(5−s−s²), p explicit; c.328–.331,gap17>0. **n2 KKT non-product:** s=.56 m.091162998<m1².09123726,c.215676; .58 m.092265388<.09274170,c.197340; .60 m.093257070<.09420645,c.181535; all c>0,gap17>0; global optimality NOT certified (DNN bracket gap~3.1e-4).
- **w1 u1 face:** Delsarte LP bounds .09085197228(n2),.02738429342(n3) > targets .07467970837,.02040816327; H2 bounds below floors; insufficient. n2 120 vertices minH2.846534 maxnorm².063173<target; no violation; sparse partial no violation. w4 `any_violation False`; lead/w5 checks constants/candidates/n1 rational intervals no discrepancies.
- **Overall Pod A:** no proof any positive uniform beta/c>0; no certified counterexample; no finite-only Theta claim.

## Deliverables
- `submission.json` — 9 candidates, 7 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_p10_entropy.py`, inherited phase4/H3 audit scripts, `build_submission.py`.
- `outputs/` — `audit_p10_entropy.{json,out}`, `audit_phase4_upper22.{json,out}`, `phase10_pods_poll.log`.

**Bottom line:** no entropy-gap/collision proof and no counterexample; Pod S w3 valid weaker `H≥2.40164894>L2` (not target17/16L2); Pod A w3 valid CE RHS+.11745586 at tightest candidate (uniformity open); n1 exact/n2 KKT only; copositive S+N trivial/too weak; all linear/SDP/Delsarte relaxations insufficient; n2 global uncertified. No complete proof of Θ(C7); corridor unchanged; exact α(Q²)=21 phase9 finite only.
