# Submission — c7-pod-s/c7-s-w4, Phase 19 (task-127)

**Scope:** `runs/phase19/pod_s_spectral/w4_tangent_theory/` only. Prior dirs read-only.

## Results

- Exact tangent: `lnC≤lnC0+C/C0−1` ⇒ `R_full≥L_C0=1−lnC0−C_full/C0−T`. Multiplying by m² gives **Q_correct=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a**. Assigned Q formula differs after substituting Σ=m²C (gives m²[1−lnC0−(m²/C0)C−T/m]); recorded discrepancy, using exact Q_correct.
- C_full known range `.00228768` (uniform n6 =uniform n3²) to `.5878471828` (H n3); other values: uniform3 .04782975, p1³ .35751384, H×H .34556431, p_outer .01753829. R_full: H .081251211, uniform3 2.110798232, p1³ .614999710, H×H .162502422, p_outer 2.184750498.
- Intervals for `L_C0≥0`: H [.402908846,.905589638]; uniform3 [.010293,1.024285]; p1³ [.140103,1.389833]; H×H [.205302,.648711]; p_outer [.003699,.405824]. **Common interval [.4029088457,.4058243663]**; maximin at `C0*=.4048817487`, `min L=.0022247375>0`. H sets lower boundary, p_outer upper; H×H L(C0*)=.1504.
- Q_correct is cubic in p (collision quadratic times1/C0 + energy quadratic + constant); not convex/SOS-like; tangent exact only at C=C0 with gap `ln(C/C0)+1−C/C0≥0`. Universal cubic inequality on P_n unproved; single C0 certifies five known points with small positive margin only.
- n6: `C_full(p⊗q)=C_full(p)C_full(q)`, T additive, R_full additive ⇒ n3 proof extends to tensor products P3^{⊗m} (H×H, uniform n6), not to nonproduct P6 (p_outer). `L_C0` not multiplicative; products need separate check though H×H passes at C0*.
- Local R_full slopes at H finite positive (H→uniform slope1.18632; product ray doubles); no counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_C0_tangent.py`; `outputs/01_C0_tangent.json`.
