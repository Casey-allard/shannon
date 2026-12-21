# w5_phase26_audit — Phase 26 submission to lead `c7-pod-s` (FINAL)

**Worker:** `c7-s-w5` · **task-147** · **tree-6be26c8968d658d3**
**Status:** final re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancies empty. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase26_audit.py`, outputs `phase26_audit.json`, `phase26_audit.log`, `verify_phase26_audit.json`.

## Findings
- **Lead violation independently verified (n=2, alpha .05, seed0 18th sample):** p length49, p≥0, sum1.0000000000000002, min8.58e−37, support>1e−14=41. Our R_J=.19175301573019923 (lead .19175301573020034); EC=[.9853517585291542,.7100181376353513]; weighted slice R_J=.24042957340387072; **D=−.04867655767367<0**. Genuine violation of weighted-slice induction, not numerical error.
- **w1 best witnesses independently recomputed:** n2 support5 R_J=.2568868316, weighted=.3478361539, **D=−.09094932236** (matches min); n3 support5 R_J=.1942710378, weighted=.2630044204, **D=−.06873338256**. w1 reports 90 arbitrary-p D<0 (n2 52/959, n3 38/494); non-P_n only.
- **Known P_n values/surpluses match Pod E:** p2 .234696531/.110083539/.124612993; p1² .409999807/.204999903/.204999903; uniform2 1.407198822/.703599411/.703599411; p1³ .614999710/.409999807/.204999903; p1⊗p2 .439696435/.234696531/.204999903; uniform3 2.110798232/1.407198822/.703599411; H .081251211/≈0/.081251211. Induction holds at known points but fails at arbitrary-p witnesses; not universal.
- **Equality crystals:** H slices all seven support7 uniform affine-line independent sets, EC=1,target0, **R_J=4.44e−16≈0** (independently verified). w2 reports n1 size3,n2 size9,n3 size27 independent, R_J≈0 (≤2e−15) for uniform/Dirichlet weights, all slices crystal; JSON audited (not all supports independently rebuilt). w3 crystals n2 m10 α10 residual .009148028; n3 m33 α33 residual .002918737; R_J≈0,D≈0 ⇒ crystals have R_J=0 equality but are not in P_n; support residual quantitative distance. Equality slice examples n2 δ×p1 R_J=.204999903,D≈0; n3 δ×p2 R_J=.234696531,D≈5e−16.
- **No claim R_J≤0 on P_n or Θ; no finite-only Θ claim.** No exact proof beyond finite/numerical computation.
