# c7-e-w5 — Phase 31: correct X-averaged quotient evaluator; vertex R2 .006290758767 / R_phi .516431574789; no R2/Rphi≤0

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-161`. **Harness PASS 4/4** (`outputs/ptc_phase31_report.json/.txt`).

## Correct quotient law (X-averaged)
n9 best-R2 plane K rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`; H=K⊥, |H|=7^6; G/H=F7³ (343 cosets). Box offsets 3^9=19683 grouped by syndrome; D0=K⊥∩box size **39**; syndrome counts 39–65, Z0=Σ_{Kd=0}W_d=Σ_{Kd=t}W_d=**2.41597735261586** constant.
For q∈Δ343, p_q(x)=q([x])/|H|. **Correct row at X syndrome s:** `P(Y=x+d | s)=q(s+Kd) W_d / Z0`; X syndrome has probability q(s). General:
`R2(q)=Σ_s q(s) F_R2(q(s+·)W/Z0)`, `Rphi(q)=Σ_s q(s) F_phi(q(s+·)W/Z0)` (trie functionals), NOT the single trie `q(Kd)W/Z0` except at s=0/uniform. Our evaluator implements this X-averaged law.

## Vertices, uniform q, sampled mixtures
- **q=δ_s (all 343 vertices):** p uniform on translate s+H; W translation-invariant ⇒ all identical: **R2=.006290758767102833**, **R_phi=.5164315747890063**, R_J=−.020822570099733, R_full=.003175785, Ea=2.801243955546, target1.649547815037; D0=39. Verified q=δ0 and five other syndromes.
- **CORRECTION:** this plane's uniform-H R_phi is **.516431574789**, not `.429682791149`. The `.429682791149` is the R_phi minimum of a **different** n9 shear (phase28/global n9 Rphi minimum). Brief baseline and old w1/w3 prose misattributed it; w3 JSON `vertex_baseline` is correct. Lead correction confirmed.
- **q uniform on343 cosets** = uniform F7^9: **R2=6.33239469706449**, **R_phi=6.659396019727586**, R_J=6.332394697; matches 9×uniform n1 R2 .703599410785 and 9×uniform n1 R_phi .739932891081 (not Rphi=R2).
- **Our sampled 60 pairwise mixtures** (12 nonzero g × t=.1,.25,.5,.75,.9): all positive; min R2 **.255556389117** at g=(0,0,1),t=.9; min Rphi **.770501813261** at g=(1,0,2),t=.1; no R2/Rphi≤0. Mixtures generally above vertices; e.g. g=(1,0,0),t=.5 gives R2=.954975816800,Rphi=1.361423107694 (both X syndromes equal by d→−d symmetry).

## Phase-31 audit
- **w1 `quotient_trie.json` (current corrected file):** vertices R2_min=max=.006290758767, R_phi_min=max=.516431574789 (all343 same); uniform_q matches ours (R2 6.332394697,Rphi 6.659396020); mixture_example g=(1,0,0),.5 has `true`=R2 .9549758168/Rphi 1.3614231077 and `cond_xH` same, matching our X-averaged evaluator. Earlier transient w1 vertex spread/mixture true values are no longer present; accepted corrected.
- **w2 `01_coset_mixture_scan.json`:** all **342** nonzero g, t grid 0,.05,…,1 + Brent t-optimization, **19,494 evaluations**; vertex R2=.006290758767,Rphi=.516431574789; minima both at t=0 vertex; **any_R2_le_0=False, any_Rphi_le_0=False**; max R2 **1.001204752295** at g=(3,5,6),t=.5; max Rphi **1.361423107694** at g=(1,0,0),t=.5 (matches our evaluator). No mixture lowers R2/R_phi below vertex; no counterexample.
- **w3 `01_quotient_theory.json`:** JSON `vertex_baseline` correct R2 .006290758767,Rphi .516431574789; syndrome_count343, Z0 constant; correct quotient row law matches ours. Prose still contains the misattributed `.429682791149`; flagged (correction message acknowledged; file prose not updated).
- **w4:** no JSON output; `quotient_opt.log` currently empty, earlier had SyntaxError at line54 (`if Z<=...` after semicolon); full 343-simplex optimization status **not delivered**; no w4 minima accepted. Our sampled60 + w2 342-g scan cover pairwise/vertex audit; full simplex remains untested by this member.
- **No R2/Rphi≤0** found in vertices, uniform q, sampled60, or w2 all342; no analytic/simplex global proof; no counterexample; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase31_harness.py`.
