# Phase 64 / Pod S / worker `c7-s-w1` — I_q and I_q/R_phi ratios on known crystals

**Write scope:** only `runs/phase64/pod_s_spectral/w1_ratios_known/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Max observed I_q/R_phi among known crystals is `21.618258721112877` at the independently validated D133 archive crystal** (from Phase62 deep-anneal archive b/c). This is **above the D153new record ratio 21.496772364529** and D143 21.539456720127, but **still below 22**. It is not a lower-Rphi record: D133 has R_phi=.5640953422540909 (higher than D153new .5590882802896164) but **smaller target 2.196383598737044** and thus larger Iq **12.194759052223652**; ratio 21.61826. Validation: **rank4, hitting all2400 nonzero bad0, direct D133**, R2=.34586434164698, R_J=.28368175649036, R_full=−.00564941245048, Ea=3.729874468589, Z=3.2418318034649185; K rows in `02_adversarial_ratio_candidate.json`.

**Formula check:** uniform p on K⊥ has H(p)=logM with M=7^{n−rank}; Z=Σ_{d∈D}u1^{wt(d)}; H(Y|X)=logZ+target; **I_q=H(p)−H(Y|X)=logM−logZ−target=target−(logZ−logM)=nΛln s−log m_n**, matching Phase6. Products: logM, logZ, target, H(Y|X), I_q, R_phi additive; ratio is R_phi-weighted average of factor ratios, so no product exceeds its largest factor.

**Z discrepancy flagged:** direct weight sums give **Z_n9=2.4159773526158603** for n9 C0/C1/C4 (matches Phase30 baseline Z), not 3.2418318; the prompt's n9 Z=3.2418318 is the n12 value (copying error). n12 Z=3.2418318034649185; n6 Z=1.8005087623960394; n3 Z=1.3418303776543588. Values below use direct sums.

## 1. Main table (selected known factors/products)

All values natural logs. Hp=logM; HYX=logZ+target; Iq=Hp−HYX; ratio=Iq/Rphi.

| crystal/product | n/rank | D | H(p)=logM | H(Y|X) | Iq | Rphi | R2 | target | Iq/Rphi |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| n3 L3 |3/1|3|3.891820|.744072|3.147749|.152491|.081251|.450037|20.642238|
| n6 Rphi-min |6/2|11|7.783641|1.630587|6.153054|.296847|.171955|1.042517|20.728003|
| **n9_C0** |9/3|39|11.675461|2.531652|9.143809|.516432|.006291|1.649548|17.705752|
| **n9_C1** |9/3|41|11.675461|2.590564|**9.084897**|.429683|.261451|1.708460|21.143265|
| n9_C4bestgap |9/3|33|11.675461|2.374658|9.300803|.483798|.125286|1.492554|19.224564|
| n12_D141_ord |12/4|141|15.567281|3.421049|12.146233|.569253|.341589|2.244910|21.337131|
| n12_D141_orig |12/4|141|15.567281|3.421049|12.146233|.573899|.348600|2.244910|21.164403|
| n12_D153old |12/4|153|15.567281|3.552027|12.015254|.565017|.343297|2.375889|21.265314|
| **n12_D153new** |12/4|153|15.567281|3.548688|**12.018593**|.559088|.334066|2.372549|21.496772|
| n12_D171_minRphi |12/4|171|15.567281|3.607029|11.960252|.587187|.096357|2.430890|20.368726|
| n12_D171_minR2neg |12/4|171|15.567281|3.607029|11.960252|.631184|−.091654|2.430890|18.948910|
| n12_D149_minRphi |12/4|149|15.567281|3.491262|12.076019|.606525|.101049|2.315123|19.910180|
| n12_D149_ident_neg |12/4|149|15.567281|3.491262|12.076019|.658238|−.012315|2.315123|18.345974|
| n12_D149_minR2neg |12/4|149|15.567281|3.491262|12.076019|.643256|−.098153|2.315123|18.773282|
| n15 old D141+L3 |15/5|423|19.459101|4.165120|15.293981|.721744|.422?|2.694948|21.190314|
| **n15 new n12new+L3** |15/5|459|19.459101|4.292759|**15.166342**|.711579|.415318|2.822586|21.313647|
| n18 old n9phi² |18/6|1681|23.350922|5.181128|**18.169794**|.859366|.522903|3.416920|21.143265|
| n18 old D141+n6min |18/6|1551|23.350922|5.051635|**18.299287**|.866101|.513544|3.287427|21.128359|
| **n18 new n12new+n6min** |18/6|1683|23.350922|5.179274|**18.171647**|.855936|.506021|3.415067|21.230155|
| n21 old n9phi²+L3 |21/7|5043|27.242742|5.925199|**21.317543**|1.011856|.604154|4.316994|21.067758|
| n21 old D141+n9best |21/7|5781|27.242742|6.011612|**21.231130**|.998936|.603041|3.953370|21.253742|
| **n21 new n12new+n9best** |21/7|6273|27.242742|6.139252|**21.103491**|.988771|.595518|4.081009|21.343151|
| n24 new n12new² |24/8|23409|31.134562|7.097375|24.037187|1.118177|.668133|4.745098|21.496772|
| n24 old D141² |24/8|19881|31.134562|6.842097|24.292465|1.138507|.683179|4.489820|21.337131|
| **D133 archive adversarial** |12/4|**133**|15.567281|3.372522|**12.194759**|.564095|.345864|**2.196384**|**21.618259** |
| D143 archive |12/4|143|15.567281|3.482108|12.085173|.561071|?|2.305970|21.539457|

Full exact values for all factors/products/archive candidates in `01_iq_ratios.json`; R2 for n15 old check JSON.

## 2. Adversarial ratio search over archive

Scanned **197 unique valid RREF K12** from Phase61/62 archive top50 states; top ratios:
1. **D133**: Iq/Rphi **21.618258721112877**, Rphi=.5640953422540909, Iq=12.194759052223652, target=2.196383598737044, R2=.34586434164698, R_J=.28368175649036, R_full=−.00564941245048, Z=3.2418318034649185. Direct validation in `02_adversarial_ratio_candidate.json` (rank4,bad0,D133).
2. D143: ratio 21.53945672012738, Rphi=.5610713880050922, Iq=12.08517287883748, target=2.305969772123217.
3. D153new record: ratio 21.496772364529036.
D133 is an adversarial ratio crystal: lower target (2.1964 vs2.3725) outweighs slightly higher Rphi; Iq larger (12.1948 vs12.0186). It is **not** a lower Rphi or Rphi≤0 example. No known crystal ratio exceeded D133; all observed ratios ≤21.6183 <22. A constant C=22 would cover every tested crystal/product, but no universal proof of Iq≤C Rphi is provided.

## 3. Plausibility / limits

- Products ratio weighted average of factor ratios, so powers/products cannot exceed max factor; best known ratio is factor D133 21.6183; n12new 21.4968, D143 21.5395, D141 21.3371, n9C1 21.1433.
- No counterexample to Iq≤22 Rphi among tested crystals; no proof that universal C<∞; no Rphi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_iq_ratios.py` (9.43 s: all factors/products/archive scan), `02_validate_ratio_candidate.py` (independent D133 validation).
- `outputs/01_iq_ratios.json`, `02_adversarial_ratio_candidate.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
