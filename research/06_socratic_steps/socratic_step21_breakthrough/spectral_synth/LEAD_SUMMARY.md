# task-11 lead summary — Face I spectral-point synthesis (spectral-synth)

**Bottom line: no new point below ϑ found; 3 live candidate mechanism sheets + 1 framework sheet; new negative import screened; all admissible-window arithmetic machine-checked. No claim of a drop.**

## Established (Proved/Numerical)
- **Admissibility filter** (screen_candidates.py; asserts pass): for f∈Δ(𝒢), x=f(C7), y=f(C7̄), c=f(C5):
  x∈[3.2588407547,ϑ), y∈(7/x,min(c,7/3)], c∈[√5,5/2]; hence y>θ(C7̄)=2.1099163, xy>7 (strict complement surplus);
  G1-tight (c=√5) forces W32.3 triple crossing Δ(7/3)>0, Δ(5/2)=0, Δ(3)=0, Δ(7/2)<0 and g(12/5)>2.143594 if x<3.265544.
  Window: x=3.25884→y∈(2.148003,2.236068]; x=3.30→(2.121212,2.236068]; x=3.31→(2.114804,2.236068].
- **New negative [Proved]:** the Oct-2026 Petz–Rényi continuum ϑ_α (Mghirbi–Douglas, arXiv:2610.20775; new to the record) is a genuine new continuum in the entanglement-assisted spectrum, but α↦ϑ_α nondecreasing, ϑ_0=ϑ, ϑ≤ϑ_α≤α*=3.5 on C7 ⇒ **all members ≥ϑ, cannot enter the window**. Same screen kills tracial Schatten-Lp (→ϑ), tracial Haemers (=3.5), Vrana log-convex interpolation (VT geometric mean), Körner entropy (α*=3.5), tensor/support/quantum functionals (≥3.5), O_p (locks 3.5), directed O_p, etc. (§2 ledger).
- **Tracial-NC sequence [Numerical]:** roots n=1,2,3 = 3.000000, 3.209582, 3.278639 (all <ϑ=3.317667; ratios to ϑⁿ 0.9043,0.9359,0.9651); Aitken Δ² = **3.312577 ∈ [Θ_lo,ϑ)**; naive geometric-deficit extrapolation 3.1795<Θ_lo → rejected; data compatible with L anywhere in [3.25884,3.31767] incl. ϑ. Need n=4.
- **Weighted pentagon [Numerical]:** ϑ_w(P*)=367.58856, root 3.25891023; α_w(P*^m)=367, 134753, 49475407; raw ratios to ϑ_w 0.998399, 0.998636, 0.998699 (C23 needs 0.999893); available gap to Θ_lo = 6.95e-5.

## Candidate sheets (all [Idea])
- **S1 weighted-pentagon fixed-type gap** (highest priority): prove C(C5,p*)<λ(C5,p*) for non-uniform p*, equivalently Θ_w(C5;p*)<ϑ_w(C5;p*) → Thm D2 ⇒ Θ(C7)<ϑ → new spectral point. Not sealed (frontier; no published sub-ϑ weighted odd cycle; HTS/θ*/minrk* all ≥ϑ_w; no type-LP done).
  First test: type-refined fractional Haemers H_f^F(C5^{⊠n}[T_p]) n=2,3 F∈{F2,F3,R}; or D5≀S_n-symmetrised type LP; do NOT rerun HTS.
- **S2 tracial asymptotic point**: L_NC:=lim Tracial_NC(C7ⁿ)^{1/n}; if <ϑ ⇒ Θ<ϑ directly. Not sealed (fixed-level tracial NPA supermultiplicative; Stage29 Open Lemma S29-Tracial-Mult). First test: Tracial_NC(C7^{⊠4}) (B4, 2401 vertices) — the one missing datum.
- **S3 mixed Lovász–Motzkin Θ_mix(θ)** (Cycle21, "100% virgin"): Θ(C7)≤Θ_COP(α_θ)≤Θ_mix(θ)≤ϑ, Θ_mix(θ)≥ϑ^{1−θ}Θ^θ; Θ<ϑ ⟺ ∃θ Θ_mix(θ)<ϑ; fixed-k seals stop at r≥n/2 = proportional rank. First test: d=4..6 values + "is θ↦log Θ_mix affine?"; transfer-matrix all-d bound.
- **S4 framework only**: Vrana convex-corner functor (Thm 5.10); FRAC/QSTAB trap gives f(C7)=2<α (invalid).

## Files (wick: /home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/)
README.md (full synthesis), LEAD_SUMMARY.md (this), screen_candidates.py, results_screen.json, refs/ (2610.20775, 1903.01857, wz_survey pdf+txt).
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B screen_candidates.py  (<1 s, asserts pass).
No existing source file modified; no commit.

## Remains
S1 type-LP/Haemers computation; S2 n=4 SDP; S3 Θ_mix(d=4..6)+affineness. Recommend S1 then S2 then S3. Nothing from this seat forces a next step; no drop found.
