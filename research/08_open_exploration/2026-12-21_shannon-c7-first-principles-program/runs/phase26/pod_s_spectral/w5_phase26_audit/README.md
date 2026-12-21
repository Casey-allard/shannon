# w5_phase26_audit — Phase 26 final audit (violation verified; equality/P_n exclusion)

**Worker:** `c7-s-w5` · **task-147** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase26/pod_s_spectral/w5_phase26_audit/`.
**Status:** final re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancies empty.

## Files
- `scripts/phase26_audit.py` — own arbitrary-p R_J/slice evaluator; `outputs/phase26_audit.json`.
- `outputs/phase26_audit.log`, `outputs/verify_phase26_audit.json`.

## Violation independently verified
Lead witness `lead/outputs/lead_violation_example.json` (n=2, alpha .05, rng seed0 18th sample):
- p length49, **all p≥0, sum1.0000000000000002**, min8.58e−37, support>1e−14 =41.
- Our evaluator (q(y|x)=p_yW_xy/rs_x; target=p@M1p/m·ln(1/u1); prefix weights p_x P(prefix|x)):
  **R_J=.19175301573019923** (lead .19175301573020034);
  **EC=[.9853517585291542,.7100181376353513]**;
  **weighted slice R_J=.24042957340387072** (lead .2404295734038709);
  **D=R_J−weighted=−.04867655767367 <0**. Genuine violation of weighted-slice induction at n=2 (not numerical error).
- **w1 witnesses also independently recomputed:** n2 best support5 R_J=.256886832, weighted=.347836154, **D=−.0909493224** (matches min); n3 best support5 R_J=.194271038, weighted=.263004420, **D=−.0687333826** (matches min). w1 reports 90 arbitrary-p D<0 (n2 52/959, n3 38/494); non-P_n distributions only.

## Known P_n values/surpluses (match Pod E)
p2 R_J .234696531, weighted .110083539, surplus .124612993; p1² .409999807/.204999903/.204999903; uniform2 1.407198822/.703599411/.703599411; p1³ .614999710/.409999807/.204999903; p1⊗p2 .439696435/.234696531/.204999903; uniform3 2.110798232/1.407198822/.703599411; H .081251211/≈0/.081251211. Candidate induction holds at these known points but **fails at arbitrary-p witnesses**; not universal.

## Equality crystals / P_n exclusion
- **H slices:** all seven uniform affine-line independent sets support7, EC=1,target=0,**R_J=4.44e−16≈0**; independent-set crystal equality verified.
- **w2:** crystals n1 size3, n2 size9, n3 size27 independent; uniform/Dirichlet weights R_J≈0 (≤2e−15), all slices crystal, first marginal independent; reported in JSON (not all supports independently reconstructed by w5).
- **w3:** crystals n2 m10 α10 support residual/lower bound .009148028; n3 m33 α33 residual .002918737; R_J≈0,D≈0. Thus crystals have R_J=0 equality but are **not in P_n** (face data row residual distances quantitative). Equality slice examples n2 δ×p1 R_J=.204999903,D≈0; n3 δ×p2 R_J=.234696531,D≈5e−16.
- No claim R_J≤0 on P_n or Θ; no finite-only Θ claim; no exact proof beyond finite/numerical computation.
