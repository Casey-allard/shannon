# c7-v-w3 — Phase-32 independent adversarial audit: L=ln3 2-moment/support envelope FAILS baseline by .000944; 3-moment Hermite G3 numerically closes gap (+.0062625, baseline-only, not exact/all-n); w1 current valid; w5 pass with discrepancies; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-166`.
**Write scope:** `runs/phase32/pod_v_verify/c7-v-w3/` only (phase0–31 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase32 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE32_RESULTS absent audit close—worker outputs only; Pod E exists not audited.

## Support range valid
Baseline max conditional support [3,3,3,3,1,3,1,1,1] ⇒ C_i=Σq²≥1/3,Y=-lnC∈[0,ln3]; all actual Ymax≤ln3; deterministic support1 Y=0.

## 2-moment/support L=ln3 envelope — VALID NEGATIVE, fails baseline
My recompute G(μ,v;L3)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)],d=L3−μ from w4 EY/VarY: sumG2=.0198784628659468 matches w4 .019878463; support-specific L_i=ln(maxsupport) same .019878463 at baseline. R_J=−.020822570100,R2=.006290758767,gap .027113328867; R_J+sumG2=−.000944107234 NEGATIVE; shortfall −R_J−sumG2=+.000944107234 POSITIVE ⇒ cannot certify R2>0 at baseline (fail .0009441). w4 all-crystal table: only n9_bestR2 positive shortfall .000944107; others negative (2-moment would certify); random647 positive_shortfall_count0. No R2/Rphi≤0.

## 3-moment Hermite/skewness G3 — CONDITIONAL NUMERICAL BASELINE CERT
w3 Hermite two-point formula first3 moments: nodes inside[0,ln3]; sumG3=.0270850872719284; R_J+sumG3=.0062625171721949 POSITIVE; c3=.000695835241355 vs actual c0=.000698973196345; loss2.82415949e−5; max Hermite grid violation0.0; G3_certifies_positive True. Analytic Hermite cubic q≤e^-y via f^{(4)}=e^-y>0; E_actual q(Y) matches two-point moment value. w5 independent dual-adjusted sumG3=.0270851463530112; R_J+sumG3=.0062625762532808 POSITIVE; c_env3=.00069584180592; test sumG3>=-RJ True. Margin~.0062625 robust vs ~1e−7 errors. BUT baseline K only,float moments, no exact rational/interval certificate, no all-crystal G3/all-n/uniform proof; not complete Theta proof.
w2 raw LP: sum .0270853788867214; per-level G3 exceeds actual gaps at levels1,3 by +8.7e−8,+7.8e−8; dual slack~−1e−7 → raw values numerical overestimates/not valid upper comparison; w5 flags correct downward. Use w5 adjusted .027085146353 or w3 Hermite .027085087272.

## w1 current valid after correction
Current w1 n9_baseline baseline_validation all_matchTrue,diffs EC2.88e−13,mu4.29e−13,var4.28e−13,k35.28e−13; D39,Ea2.801243955546,EC0 .6502168169. Earlier erroneous state (D1,Ea0,EC all1,all_matchFalse) replaced before audit close; w5 discrepancy w1 erroneous is STALE (w5 ran earlier). Current moments usable within float accuracy.

## w5 pass with 3 discrepancies
w5 verify pass True,audit_complete True; discrepancies: (1) w2 raw G3 overestimates levels1,3/dual slack−1e−7 must correct downward; (2) w1 n9_baseline erroneous/stale (now corrected); (3) w4 is 2-moment/support not sharp 3-moment G3/not comparable; w4 baseline .019878463<−RJ,shortfall+.000944107 cannot certify. w5 independent atoms/adjusted G3 valid; pass not exact certificate.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p32_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p32_receipts.{json,out}, phase32_pods_poll.log.

**Bottom line:** L=ln3 2-moment/support envelope ΣG2 .019878462866 fails baseline by shortfall .000944107 (R_J+ΣG2 negative); only n9 row positive, others/random647 certify. 3-moment Hermite G3 Σ `.027085087272`, R_J+ΣG3 `.006262517172>0`; w5 adjusted `.027085146353`/`.006262576253>0` test True; w2 raw overestimates levels1,3~8e−8 must adjust. Baseline-only float, no exact/interval/all-crystal/all-n cert. w1 current valid all_matchTrue (prior error corrected; w5 stale). w5 pass with discrepancies; no R2/Rphi counterexample; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
