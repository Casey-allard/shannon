# Pod E — Phase 27 brief (goal round 26): verify/scan n6/n9 hitting-plane crystals; R_full negative while R_J/R2/Rphi positive

**Program:** Shannon C7 first-principles program · **Phase:** 27 (goal round 26)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-149` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase27/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Verify the wildcard **n=6 hitting-plane crystal** and scan n6/n9 analogues for
`R_J`/`R2`/`R_phi≤0` (and record `R_full` failures). Deliver
PHASE27_RESULTS/blocker/ledger. No unconditional Theta claim; EOH out of
scope.

## K / p definition (lead pairs; lead verified K hits {3,4})

Pairs `(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)` specify coordinate functionals
`(v1_i,v2_i)` on a 2D subspace K≤F7^6:
`K={ (a+5b, a+3b, 2a+2b, 4a+b, 6a+5b, 4a+6b) : a,b∈F7 }`,
so basis `v1=(1,1,2,4,6,4)` and `v2=(5,3,2,1,5,6)`; `K⊥={y∈F7^6:
v1·y=v2·y=0}`, `|K⊥|=7^4=2401`.
Lead verified every nonzero k∈K has some coordinate in `{3,4}` (hitting set),
hence `K∩{0,±1,±2}^6={0}` and `K⊂A_6` (allowed u1 zero-mode union).
`p=uniform on K⊥` has Fourier support `K⊂A_6`; check P6
`W^{⊗6}p=θ^{-6}1`/energy θ^{-6}/KKT, so exact u1 minimizer.

Lead values to verify:
`E[a]=2.012287189`, `C_full=.3264058684`, `R_full=-.0653470008`,
`R_J=.105648767`, `R2=.190253473`, `R_phi≈.32882` (exact digits compute).
Here `R_full=−ln C_full−target` can be **negative** while `R_J/R2/R_phi`
remain positive; this kills only the R_full relaxation (not H−L; check actual
`H(p)−L_6=ln2401−6lnθ≈4.47989`). Note `C_full=E_q[∏q_j(Y_j)]`.

## Phase-27 tasks

1. **w1:** implement/enumerate K,K⊥ exactly; verify hitting property, K∩D6={0},
   K⊂A6, p=uniform K⊥ P6 membership/KKT/energy θ^-6/Fourier support; compute
   exact/high-precision E[a],C_full,R_full,R_J,R2,R_phi and actual H−L;
   compare lead values. Report support/rows/slice details.
2. **w2:** scan n6 hitting-plane crystals: enumerate/search 2D subspaces
   K≤F7^6 hitting {3,4} (up to GL2/permutation/symmetry), compute uniform K⊥
   (|K⊥|2401) R_full,R_J,R2,R_phi; seek R_J/R2/R_phi≤0 or further negative
   R_full hits; report orbit counts/representatives/min values.
3. **w3:** theory: why hitting K⊂A6 and K∩D6={0} gives exact u1 minimizer
   crystal; prove/support membership and identify which bounds fail at this
   point; analyze R_full negative vs valid H−L lower bound (R_full≤H−L still
   positive actual gap), R_J/R2/Rphi positivity; characterize hitting-plane
   construction, limits of crystal ansatz; no overclaim.
4. **w4:** n9 analogues: search 3D (or appropriate) hitting planes K≤F7^9
   hitting {3,4}; compute uniform K⊥ R_full,R_J,R2,R_phi where feasible;
   seek R_J/R2/R_phi≤0; check product/extension constructions from n6 K;
   report coverage/cost and any negative.
5. **w5:** PTC audit: independent K/hitting/P6 membership and exact values;
   audit w1–w4 scan/counterexample claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE27_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
