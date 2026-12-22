# w5_phase31_audit — Phase 31 final audit (envelope G corrected; w4 verified)

**Worker:** `c7-s-w5` · **task-162** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase31/pod_s_spectral/w5_phase31_audit/`.
**Status:** final re-audit; **`pass:true`, `audit_complete:true`**; our earlier envelope G is retracted/corrected. Discrepancy: our earlier envelope G error corrected; w1 corrected output now matches and is audited.

## Files
- `scripts/phase31_audit.py` — independent baseline C_i/Y_i moments; `outputs/phase31_audit.json`.
- `outputs/phase31_audit.log`, `outputs/verify_phase31_audit.json`.

## Baseline moments (independently verified)
D39,target=1.6495478150368095; EC=[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1]; Elog=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; Y means same as Elog, Y vars=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0].
- **ΣElog=1.6558385738039125; Σ−lnEC=1.628725244937079; Σgaps=.0271133288668336.**
- **R2=.006290758767103055; R_J=−.02082257009973043; R2−RJ=.0271133288668335;** C_full=.1915275531742883; Rfull=.003175784868794329; H−L=.8821039061113574.
- Full C/Y central κ3/κ4 per level in `phase31_audit.json`. Matches w2 baseline moments.

## CORRECTED envelope G (our earlier audit was wrong)
**Correct L=ln7=1.9459101490553132**, not .5888626. G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)], d=L−μ; extremizer {a=μ−v/d,L}, P(L)=v/(d²+v).
- Correct **G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]**, sumG=**.015618537452138882**, matching updated w2/w3 and lead. Earlier G=[.0021238,...]/sumG=.02509619 was wrong due wrong L and is **retracted**.
- Independent checks: v≤μd; extremizer gap equals G within1.6e−16 (sharp/lower envelope attaining); G≤actual gap all levels (actual gaps .00231944,.01728146,.00072653,.00678590).
- **−R_J=.02082257009973043; ΣG−(−R_J)=−.005204032648 <0 ⇒ ΣG≥−R_J FAILS (c=0).**
- Threshold −R_J+c0n=.0271133288668337 (c0=.0006989731963448); margin ΣG−threshold=−.0114947914147<0 ⇒ **ΣG≥−R_J+c0n FAILS.** c_env=(ΣG+R_J)/n=−.000578225850<0.
- Consequence: corrected lower envelope gives only R_J+ΣG=−.005204032648<0, proves nothing positive at baseline; earlier +.0042736 bound retracted. G is a valid lower envelope (G≤actual gaps), not exact gap sum.

## w4 flattening audit
Output present: tested14042; best_R2 baseline .006290758767; negative_R2_count0; R2_lower_than_baseline_count0; gap_lower_than_baseline_count1.
- **Best gap candidate** rows [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]], φ=[[1,5],[3,3],[4,1]]: independently verified K343,342 nonzero,0 hitting bad,D33; C_full=.197507888236,Ea=2.534639520717,target=1.492554432836; **R_J=.108207721679,R2=.125286163881,Rφ=.483797849567,R_full=.129422322167**; gap=R2−RJ=.017078442202 < baseline gap .027113328867. Matches w4; R2 much worse than baseline, baseline remains best R2.
- w1 corrected Y-distribution output now matches ours (means, variances, EC, κ3/κ4, gap sum, R2/RJ/Rφ); earlier erroneous intermediate output is superseded and flagged in w1 docs. No finite-only Θ claim; float64 finite sums, no exact interval/rational cert.
