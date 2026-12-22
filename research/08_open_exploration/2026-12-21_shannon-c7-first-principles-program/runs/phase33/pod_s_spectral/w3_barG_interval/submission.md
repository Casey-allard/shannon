# W3 Phase-33 submission to `c7-pod-s` — PARTIAL / float validation only

**Worker:** `c7-s-w3` (task-168, tree-6be26c8968d658d3). **Scope:** only `runs/phase33/pod_s_spectral/w3_barG_interval/`. No git, no installs, no `__pycache__`, no writes outside scope (misplaced README was moved into scope; accidental `runs/33` dir removed). Pinned Python used.

## Status: rational interval certificate NOT completed

The full Fraction interval script was implemented and run with moderated precision but did not finish within wrap and was stopped. **No rational r_bar/c_bar, no interval widths, and no rigorous barG≤g certificate were produced.** Do not cite Phase33 as certified; use G3 interval fallback if available.

## What is complete: independent float64 validation

Baseline K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
- D=39 differences in D9∩K⊥; |K⊥|=7^6=117649; weight counts {0:1,2:1,3:2,4:7,5:10,6:10,7:5,8:2,9:1}.
- Independent support-class/atom enumeration reproduces: **sum barG=.027110716433222493**, sum g=.027113328866835512, **RJ+sum barG=.006288146333490507>0**, c_float=.000698682925943390.
- Per-level barG=[2.78e−16,.002319436705825,.017281463891032,.000723915954922,2.22e−16,.006785899881443,2.2e−16,2.2e−16,2.2e−16]; g=[...,.000726528388536,...]; numeric barG≤g all levels; equality except level4 residual2.6124e−6.
- Active support classes: level2 s2 .207041106 (μ.336584481,v0), s3 .792958894 (μ.165618901,v0); level3 s1 .100206040, s2 .171277985 (μ.633691526,v0), s3 .728515975 (μ.551226805,v0); level4 s2 .463994162 (μ.241175972,**v8.5720219e−5**,G3.7072999e−5), s3 .536005838 (μ.165674832,v0); level6 s1 .100206040,s2 .145620540 (μ.446347600,v0),s3 .754173420 (μ.329571577,v0). Only level4 s2 internal variance causes residual2.6124e−6.

## Implemented but uncompleted interval work

- `scripts/interval_lib.py`: Fraction IV arithmetic; certified log (range reduction + atanh series remainder) and exp (Taylor + rigorous remainder, rational interval powers).
- `scripts/01_barG_certificate.py`: u1 bracket via u³−2u²−u+1; exact weight polynomials for 39 differences; prefix support classes; interval C/Y via log; class masses/μ/v; G; barG=μ+lnΣ a_s exp(G_s−μ_s); target/RJ; intended rbar/cbar rational output. Caching/aggregation of identical atoms and precision moderation were applied; still >30s CPU without output at wrap. No output JSON.

## Fallback / handoff

- Phase32 G3 float values: sumG3=.027085087272, RJ+sumG3=.006262517172>0, c3=.000695835241; **not independently interval-certified here**.
- Lead should treat Phase33 as partial and rely on w2 G3 interval fallback if completed. Suggested speedups: directed-rounding Decimal/MPFI, exact rational-polynomial assembly before evaluation, or avoid nested Fraction exp/log.

## Files

- `scripts/02_support_float.py` → `outputs/02_support_float.json` (float validation only)
- `scripts/interval_lib.py`, `scripts/01_barG_certificate.py` (incomplete interval code; no output)
- `README.md`, `submission.md`

No finite-only Θ claim; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
