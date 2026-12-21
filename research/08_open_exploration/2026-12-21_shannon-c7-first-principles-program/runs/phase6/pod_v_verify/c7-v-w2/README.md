# c7-v-w2 — Phase 6 audit of Pod E: two exact refutations (u1 global minimizer; interior boundary KKT), global interior OPEN

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-83; tree-6be26c8968d658d3). **Scope:** only `runs/phase6/pod_v_verify/c7-v-w2/`; target read-only `runs/phase6/pod_e_entropy/`.
**Status:** FINAL. Root docs audited: PHASE6_BRIEF, PHASE6_RESULTS.md/json, LEDGER, BLOCKER, POD_REPORT.md, ROSTER; worker READMEs/submissions w1–w5. Root main text corrected at 15:34, LEDGER K3 at 15:35, after my interim alert; residual stale JSON headline/n3 and worker claims flagged below.

## Bottom line

**No complete proof of an all-n TRMI/RENI bound; no new certified-global Θ bound; corridor unchanged.** Pod E phase 6 produced **two exact rational refutations** plus an open target:

### A. EXACT RATIONAL GLOBAL-MINIMIZER COUNTEREXAMPLE at n=3, s=u1 (REFUTED)
`H={x∈Z7³ : x1+2x2+3x3≡0 mod7}`, |H|=49; **p=1/49 on H, 0 else**; `u=u1` root of `u³−2u²−u+1=0`; θ=7/(1+2u).
- **Exact global minimizer:** in Q[u]/(u³−2u²−u+1), I verified **W_{u1}^{⊗3} p = θ^{-3}·1 for all 343 coordinates** (Fraction coefficients, 0 error). Since R₃=W^{⊗3}−θ^{-3}J^{⊗3}⪰0, R₃1=0 and phase-5 theorem ker R₃∩Δ=Argmin₃(u1), p is a **global minimizer** with m=θ^{-3}=.02738429342151753. Also p uniform on subgroup H ⇒ Fourier dual span(1,2,3); every nonzero multiple has a coordinate 3/4 mod7 (zero modes) ⇒ p∈ker R₃.
- **60-digit Decimal stats:** H=ln49=3.8918202981106266; Δ=(ln49−3lnθ)/3=**.09801154512348406**; E_q[a]=.76424796311120050; Λ=.25474932103706683; **Iq=3.1477486157344568**; nΔ=3Δ=.2940346353704522; **TRMI ratio nΔ/Iq=.09341109194701235 < 1/8=.125** (margin −.03158890805). **RENI(3/2): D=3.2740858587354967; ratio 8nΔ/D=.7184530841448684 <1.** RENI-LP fails; Δ<lnθ/8=.14990773594750727; H< (9/8)·3lnθ=4.04750887058; q_x=.74525067896 > θ^{-3/8}=.63780466652.
- ⇒ **TRMI(1/8), RENI(3/2), RENI-LP and u1-face entropy/collision floors are FALSE as stated on the closed window [u1,3/5]** at s=u1. All phase-2..5 “no certified-global in-window counterexample” statements superseded; conditional Θ≤3.3093664483 not assertable on closed window. **Does not prove any strict Θ bound; does not refute global-minimizer TRMI on strictly (u1,3/5].**
- Independent receipts: my `outputs/71_face_counterexample_exact.txt`; w2 `03_global_counterexample_u1.json`; w1 exact hyperplane output; w3 `03_h_counterexample.json`; w5 exact interval certificate PASS. w2 rational face search: 14 points, 8 TRMI+8 RENI violations, min .093411.

### B. SAME p IS EXACT BOUNDARY KKT (worker-reported strict SOSC) FOR s=.56,.57,.58,.59,.60 ⇒ all-KKT/SOSC route REFUTED inside window
n=3, p=1/49 on H. For each rational s: on-support `Wp=m_H(s)=(1+2s³)/49` constant, off-support Wp>m strictly, p>0 ⇒ **exact KKT** (my Fraction solves). Values: .56 m=21113/765625, slack 2.364e−4; .57 m=685193/24500000, 7.063e−4; .58 m=86889/3062500, 1.177e−3; .59 m=705379/24500000, 1.649e−3; .60 m=179/6125, off Wp=192/6125, slack 13/6125=2.122449e−3. **TRMI ratios .09590618, .10096070, .10615385, .11148293, .11694495 <1/8; RENI ratios .73792,.77745,.81817,.86009,.90317 <1.** w1 reports SOSC tangent min eig .692(u1)/.6108(.6); I did not recompute SOSC; first-order KKT exact suffices to refute all-KKT/SOSC TRMI.
- **Not global for s>u1:** m_H(.6)=.02922449 > global candidate p* m≈.02844; so global-minimizer TRMI on (u1,.6] NOT refuted.
- Root corrected: all-KKT/SOSC TRMI false on (u1,~.614], RENI/LP through ~.626 (numbers at .62/.65 outside window; not independently audited by me); any KKT-universal constant ≤.0934110919 (inf s→u1+) / ≤.11694495 at s=.6. My receipts `outputs/72_Hbranch_s_gt_u1.txt` (numeric grid), `outputs/73_H_KKT_exact.txt` (exact rational 5 s values). w1 `u1_hyperplane_counterexample.json` deformation_support_H / `u1_hyperplane_deform.json`, w3 `03_h_counterexample.json` (exact_rational_s3over5 m=179/6125, off 192/6125) agree.

### C. OPEN: global-minimizer TRMI/RENI on strictly s∈(u1,3/5]
All known global candidates pass (p* .145288, RENI 1.1532; S62 .12729784, RENI 1.00439; etc.). No counterexample there; no all-n proof. Global certification unchanged: K1 n=2 exact rational lower .092765173, gap .000491897; K1 n=3 incomplete; no new cert; n=2 s<1, p*, n=4 global optimality open. Stationary-class all-n theorem (uniform unique stationary for s∈(u1,1]; TRMI/RENI proved there) unaffected. No finite-only Θ claim.

## Other audited items
- **Independent-set Δ=0 KKT barrier (VALID_FRAGMENT):** k(1+2s)^n≥7^n necessary; n1 k≥3.182>α1=3, n2 k≥10.124>α2=10, n3 at .6 k≥32.213 only k=33 possible (w4 reports all 1016 orbits fail coverage), n4 k≥102.495→{107,108} unresolved. My check confirms arithmetic; w4 script docstring wrongly says n3 k≥35.55/“no independent-set KKT n=3” — code/JSON correct; root corrected. Barrier only Δ=0 independent-support KKT; p_H is not independent-set. Support-stationary p=(1/2,1/2) on S={0,2} fails TRMI but fails KKT coverage — coverage essential.
- **Stationary class/global cert (PRIOR_ART):** phase-5 stationary theorem stands; full-support KKT=stationary uniform; K1/KKT-MILP status unchanged.

## Root-doc audit / residual overclaims (main text corrected, JSON/LEDGER/worker docs stale)
Main PHASE6_RESULTS.md (15:34), POD_REPORT.md, BLOCKER.md, LEDGER K7, PHASE6_RESULTS.json `remaining_open_range`, ROSTER now correct: two refutations + open global interior. **Residual stale claims to fix (LEDGER K3 was fixed at 15:35; JSON + w2/w4/w5 READMEs remain stale):**
1. `PHASE6_RESULTS.json` `headline` still says “Remaining open range is s>u1 boundary KKT / open interval”; `boundary_kkt_evidence.n3` still says “S62 .1272978422 tightest” — contradicted by `remaining_open_range` and p_H ratios .09341–.11694.
2. `LEDGER.md` K3 was stale at 15:34 but **corrected at 15:35**: now “S62 .1272978422 tightest among enumerated subclass excluding missed p_H … class refuted by p_H”; K7 consistent. Final LEDGER no longer contradicts the refutation; earlier version did.
3. w2 README/04_structured_kkt_search says s=3/5 structured search found no violation (its 276 exact KKT families missed H); w4 README says “No KKT counterexample found at s=3/5; s>u1 boundary KKT remains open”; w5 README says no counterexample yet for s>u1 — stale vs w1/w3 H deformation and corrected root main text. w1/w3 READMEs corrected.
4. Root beyond-window claim “all-KKT TRMI fails on (u1,~.614], RENI through~.626” based on s=.62,.65 outside [u1,.6]; not independently checked by me; inside-window refutation at .56–.6 is exact.
5. w2 03 stale stats per w1 note now fixed in root R3; w2 row0 stats match my receipt.

## Receipts (this scope)
- `scripts/60_entropy_indep.py` (carried independent entropy module), `scripts/75_build_submission_p6.py` → `submission.json` (8 entries, 7 doc issues; REFUTED×3, CONDITIONAL, VALID_FRAGMENT×2, PRIOR_ART, OVERCLAIM); `scripts/03,04,poll` carried.
- `outputs/71_face_counterexample_exact.txt` — exact Q(u) global-minimizer proof + Decimal60 stats.
- `outputs/72_Hbranch_s_gt_u1.txt` — numeric grid H-branch KKT through .6.
- `outputs/73_H_KKT_exact.txt` — exact rational KKT at 5 rational s and failing TRMI/RENI.
- `outputs/pod_e_poll.log`.

All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
