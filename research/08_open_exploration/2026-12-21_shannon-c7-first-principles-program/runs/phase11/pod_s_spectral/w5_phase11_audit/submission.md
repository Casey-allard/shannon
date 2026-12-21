# w5_phase11_audit — Phase 11 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-101** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only `runs/phase11/pod_s_spectral/w5_phase11_audit/`.

## Deliverables
`README.md`, `submission.md`; `scripts/ce_audit.py`; `outputs/ce_audit.json`, `outputs/verify_phase11_audit.json`, `outputs/coset_ce_witness.json` + logs. Pass true, with CE-positivity discrepancy.

## Findings
- **Identities verified:** `t=p/m`, `Σt=θ^n`, `W^⊗n t=1` (hyperplane residual 4.4e-16; n2 ≤8e-15; n3 sparse 4e-13), K row sums1, q marginals p; normal identity `H−L=mΣ t_x(−ln t_x)` exact; `H(Y|X)=H−L+nΛln(1/u1)` exact; `Λ=E_q[a]/n`; CE RHS=`mΣ t_x h_bin(t_x)−nΛln(1/u1)`.
- **Hyperplane n3:** H−L `.29403463537046` (equals strong per-n .0980115451×3); CE RHS `.117455861744` matches Phase6 `.11745586`; Λ=.2547493210; nΛln1/u1=.4500370470; Wt residual 4.4e-16. n1 vertex CE .242940381.
- **Uniform full-support p=1/7^n — CE positivity FALSE for n≥2:** Λ=2u1/(1+2u1)=.52604754180084; nΛln1/u1=.30976972621937 n; independent CE values: n1 **+.382019891**, n2 **−.086832451**, n3 **−.590250355**, n4 **−1.039214211**, n5 **−1.435940525**; actual H−L=n(ln7−lnθ)=.7466482615 n positive. Matches lead values. `H−L≥CE` holds; CE alone cannot prove positivity/gap.
- **Coset mixtures n3:** 8 Dirichlet coset mixtures all have negative CE RHS (min −.555359714; explicit weights in `coset_ce_witness.json`), H−L positive (min 2.15743). CE positivity false also here.
- **Other candidates:** n2 lead CE .188424107, w2 best-collision .142403177, w2 min-H .26120092; 30 random n2 LP vertices CE∈[.150212884,.239771612] all positive (min barely above weak target .1499078, below strong .19602309). n3 sparse lead CE .00113664 positive. All H−L≥CE.
- **w3 output:** H≥fill(θ^{-2})=2.401648939>L2=2.398523775 but <(17/16)L2=2.548431511; M1=θ^{-2}=.0908519723; no H−L/collision counterexample; notes task text target typo.
- **Discrepancy:** CE positivity is not universal: uniform n≥2 and nonuniform coset mixtures have negative CE RHS, though H−L positive and inequality valid. No collision/entropy-gap counterexample; no finite-only C7 claim.
