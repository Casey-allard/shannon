# Phase 102 / Pod S / worker `c7-s-w1` — B=n24new factor structure + rigorous rank1 full-gain no-go

**Write scope:** only `runs/phase102/pod_s_spectral/w1_n24_factor_bound/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Exact/rational audit; recurrence-only; no Θ overclaim.

## Bottom line

- B=n24new D=22755,L=24,Z=10.509473441956604,span14. **Factor decomposition verified:** D24new is F2 A=n21,B=n3: first3 coordinate patterns: y=0 rows7721 (Zsum7.832192218161073 = coset0 D21), y=±(-1,-1,1)/(1,1,-1) rows7517 each (Zsum1.338640611897765 each = u^3 Z21), total Z=Z21(1+2u^3)=10.509473441956604; y-block probabilities .7452506789629332 vs .12737466051853344 each. Best coordinate j13 in A-block corresponds n21 coordinate10 pmax .4968534946.
- **Search:** coords24 exhaustive best e13 P1=.4968534945908412; **weight2 all1656 exhaustive best P1=.49845663482408953** at (0,13,s=1) (exact .49845663482408279), still below p*=.5260475418008436 by **.027590907**; 200 random dense+6×1000 SA max-P1 no higher; best full cost coordinate j13 .9466020152669392 (weight2 best cost .9515976820 worse). **Exact global P1max over 7^14 NOT proven; no rigorous global P1 upper bound <p* claimed; no counterexample found.**
- **RIGOROUS rank1 full-gain NO-GO:** line costs R(c t*) and penalty_min=R2−R0=.0789523452564 ⇒ necessary bad-symbol mass Pbad≤**Pbad_max=.003573815102277495** (same as Phase101). Individual row masses: wt0 .095152, wt3 .016263, wt4 .009025, wt5 .00500864 all >Pbad_max ⇒ all23 rows wt≤5 must map into {0,±1}; wt6 individual .00277959 allows at most1 bad wt6 row; wt7 .00154255 allows at most2 bad wt7 rows.
  * Basis: 8 independent rows wt≤5 +4 wt6 +2 wt7. Enumerated **6,561** first8 allowed-value assignments; **3,213** survive all23 wt≤5 rows.
  * 4 wt6 basis values patterns with at most1 bad: **513**; check all26 wt6 rows bad count≤1 → **30,165** survivors.
  * All30,165×49 wt7 extensions scanned; weight7 budget prune leaves **8,431** tested full-row; **41** total bad≤Pbad_max qualified; all evaluated.
  * Among all qualified: **max P1=.4968534945908412** (coordinate e13), **min full cost=.9466020152669392** > Effstar=.9465846349920455 by **+1.738027489e−5**. Runtime5.81s.
  * Exact Decimal: coordinate j13 P1=.49685349459083358648… (note float from same distribution .4968534945908412 due sum order), cost=.946602015266929349…, Effstar=.946584634992051886…, cost−Effstar=.000017380274877463. Weight2 best P1 exact=.49845663482408279…; its cost .9515976820≫Effstar.
- **Conclusion:** rigorous **no rank1 linear F2 map with outer A=n21, B=n24new beats single-column gamma=.04507545880914533** (complete enumeration of all functionals that could possibly improve by bad-mass necessary condition). P1max global remains open (best below p* by .02759); no counterexample; no new record; recurrence-only; no Θ overclaim.
- **Note on prior status:** intermediate output `02_forced_rank1_enum.json` was briefly 31 bytes while rerun had a variable shadow bug; fixed and rerun completed; final file is valid complete (1.4KB, verified keys/counts); no proof claimed until completed run saved.

## Files/reproduce

- `scripts/01_search_B24.py`, `02_forced_rank1_enum.py`, `03_exact_decimal.py`.
- `outputs/01_search_B24.json`, `02_forced_rank1_enum.json`, `03_exact_decimal.json`, `forced_enum.log`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
