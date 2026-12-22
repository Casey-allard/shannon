# Phase 98 / Pod S / c7-s-w2 — alternative A factor coset-rate bounds

**Write scope:** this directory only (`runs/phase98/pod_s_spectral/w2_alt_A_cosets/`).
Exact coset formulas / full small spectra / nested exact minima; no D-slicing.
Target rate **.04507545880914533** at p*=.5260475418008436.

## Result: no validated A with effective rate below target; n42 ideal-only flagged
- **Full small spectra n3(7),n6(49),n9(343):** all minima at baseline R0; rates
  n3 .05083022,n6 .04947457,n9 .04655170 > target.
- **n12,n15,n18:** prior Phase95 full spectra unique baseline minima; rates
  .04659069,.04583233,.04556382 > target.
- **n21:** effective rate `.04507545880914502`≈target (current best).
- **n24 exact nested full minimum:** Rmin=1.0992368116128441 = baseline
  (no lower coset found across all7^8 syndromes via exact nested F2 coset
  formula); rate .04580153 > target.
- **n42 EXACT global coset minimum:** Rmin=**1.892904489177364** at syndrome
  (a=0,b=−t*) vs baseline R0=1.8934998254351374.
  - **Ideal rate_min=1.892904489177364/42=.045069154504222955 < target**
    (beats by ~6.30e−6).
  - **Effective at p*: (R0−(R0−Rmin)p*)/42=.04507587262524264 > target**
    (worse by ~4.14e−7) ⇒ **no new recurrence record at current p*.**
  - Required p to beat target: **p_req≈.55524** (>current p*=.52605).
  - Min proved exact over all7^14 syndromes: for b not ±t*, lower bound
    R21coset(b)+R21min≥1.893200284>Rmin; b=0 min1.893499825; b=±t* all
    a∈F7^7 searched exactly.
- **n63 lower bound only:** minR42+R21min=2.839206963085572 ⇒ ideal bound
  `.04506677719`<target and effective bound `.04507339347`<target; **only a
  lower bound, actual n63 coset rows/min not computed/achievable unconfirmed**
  (n42→n63 coset rows enormous; not submitted as record).
- **Other alternative records lower bounds all > target:** n30 .04550893,
  n33 .04551027, n36 .04538298, n39 .04529362, n45 .04545643, n48 .04552951,
  n54 .04534150, n57 .04526474, n60 .04521256 — cannot beat target even if
  factor coset minima simultaneously achieved.
- **No validated candidate with effective rate below target; no propagation/
  new record.** n42 is flagged ideal-only requiring higher pmax; n63 bound-only.

## Method
Loaded exact R21 full coset spectrum (7^7) and R12 full spectrum; computed small
atoms by exact ev on all cosets; n24 exact nested min over all syndromes using
D3 cosets and R21 spectrum; n42 exact min over b categories using direct n21
coset rows (sizes7721/7517), coordinate weights q_b and shifted R21 tables over
all a∈F7^7; composite lower bounds sum factor coset minima. Script runtime and
raw numbers in `01_altA_bounds.json`.

## Caveats
Numeric double; coset formulas exact structurally; no exact rational certificate;
no global-min/all-n proof; no finite-only Theta(C7) claim. n63 bound not realized;
n42 ideal bound lies below target but effective at current p* does not.

## Files
- `scripts/01_altA.py`
- `outputs/01_altA_bounds.json`, `02_summary.json`, `run.log`
