# c7-e-w2 — Phase 32: moment envelope and **valid support-conditioned envelope closes n9 gap**

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-164`) |
| Target | derive/solve sharp moment problem `G(μ,v;L)`; verify Phase31 formula; support/atomic envelope candidates at n9 baseline/all crystals; test gap closure |
| Status | **valid support-conditioned envelope** (w3 formula independently verified): at n9 baseline `ΣG_support=.0271107164332`, `R_J+ΣG_support=.0062881463331>0` (valid lower bound on R2!), closing the `.0009441` gap of unconditional `L=ln3` envelope `ΣG=.0198784628659` (`R_J+ΣG=−.0009441072<0`). All 7 tested crystals pass `R_J+ΣG_support≥0`; no R2/Rphi counterexample. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/{01_moment_envelope.py,02_support_envelope.py,03_lp_refine.py,05_support_conditioned.py}`, `outputs/{01_moment_envelope.json,02_support_envelope.json,03_lp_refine.json,05_support_conditioned.json}` |

---

## 0. Sharp moment problem — derivation / verification

`Y=−ln C∈[0,L]`, `E[e^{-Y}]=E[C]`. Since `E[Y]=μ` fixed,
`G=μ+ln(min E[e^{-Y}])` over `Y∈[0,L]`, `E[Y]=μ`, `Var=v`.
Set `d=L−μ`; when `v≤μ d` (all nonzero-g levels here satisfy this), the
extremal distribution is the **two-point law**
`Y=a:=μ−v/d` with weight `p=d²/(d²+v)` and `Y=L` with weight `q=v/(d²+v)`.
It has mean μ and variance v, and
`E[e^{-Y}]=p e^{-a}+q e^{-L}=e^{-μ}(d²e^{v/d}+v e^{-d})/(d²+v)`, hence
`G(μ,v;L)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)]`.
Independent check: reconstructing this two-point law gives the formula
exactly; discrete two/three-point numerical scans are ≥ formula (consistent
with minimum). Valid region `v≤μ(L−μ)`; our nonzero-g levels verify `a≥0`.

## 1. n9 baseline: exact per-level data and envelopes

Baseline K = Pod S shear rows; `R_J=−.0208225701`, `R2=.0062907587671`,
actual gap `Σg=.0271133288668`. `D0=H∩{0,±1}^9` size39; `Y_i` distributions
from quotient prefix trie.

| level | μ_i | Var_i | g_i actual | `G_L=ln3` | `G_support` | support classes (mass; μ_s, v_s) |
| ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 1 | .43044941 | 0 | 0 | 0 | 0 | s3:1 (.43045,0) |
| 2 | .20101580 | .00479871 | .00231944 | .00181929 | **.00231944** | s2:.20704 (.33658,0); s3:.79296 (.16562,0) |
| 3 | .51011494 | .02992228 | .01728146 | .01255585 | **.01728146** | s1:.10021 (0,0); s2:.17128 (.63369,0); s3:.72852 (.55123,0) |
| 4 | .20070692 | .00145749 | .00072653 | .00055213 | **.00072392** | s2:.46399 (.24118,.0000857); s3:.53601 (.16567,0) |
| 5 | 0 | 0 | 0 | 0 | 0 | s1:1 |
| 6 | .31355150 | .01261325 | .00678590 | .00495120 | **.00678590** | s1:.10021(0,0); s2:.14562(.44635,0); s3:.75417(.32957,0) |
| 7–9 | 0 | 0 | 0 | 0 | 0 | s1:1 |
| **sum** | — | — | **.02711332887** | **.01987846287** | **.02711071643** | |

- `ΣG_L + R_J = −.0009441072 < 0` (unconditional L=ln3 envelope insufficient
  by `.0009441`; matches lead).
- **Support-conditioned envelope:** for each support-size class
  `s∈{1,2,3}`, `Y∈[0,ln s]` (since `C_i=Σ q_i²∈[1/s,1]`), with conditional
  mean `μ_s`, variance `v_s`, `mass_s`; using the sharp two-point
  `G_s=G(μ_s,v_s;ln s)`:
  `E[e^{-Y}|s] ≥ exp(G_s−μ_s)` (valid, from class-wise moment problem), so
  `g = μ+ln Σ_s mass_s E_s[e^{-Y}] ≥ μ+ln Σ_s mass_s exp(G_s−μ_s) =: Gcond`.
  This is a **lower bound**, unlike naive `Σmass_s G_s` (which is an upper
  bound by Jensen; flagged invalid).
- Result: **`ΣGcond=.0271107164332`**, `R_J+ΣGcond=.0062881463331>0` —
  closes the gap and certifies `R2>0` at the n9 baseline. Difference from
  actual g `.0000026124` comes only from level4 s2 class having a small
  nonzero conditional variance.

## 2. All tested crystals

Valid support-conditioned envelope computed with the same per-level
support-class moment formula (D-trie from columns; exact row weights):

| crystal | n | D | `Σg` actual | `ΣG_L=ln3` | `ΣG_support` | `R_J` | `R2` | `R_J+ΣG_support` | nonneg? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| H n3 | 3 | 3 | 0 | 0 | 0 | +.08125121 | .08125121 | **+.08125121** | yes |
| n6 lead K | 6 | 13 | .08460471 | .07165458 | .08460471 | +.10564877 | .19025347 | **+.19025347** | yes |
| n6 K* | 6 | 11 | .05114523 | .04092832 | .05114523 | −.02039812 | .03074711 | **+.03074711** | yes |
| n9 best-R2 shear | 9 | 39 | .02711333 | .01987846 | .02711072 | −.02082257 | .00629076 | **+.00628815** | yes |
| n12 K*⊕K* | 12 | 121 | .10229046 | .08185663 | .10229046 | −.04079624 | .06149422 | **+.06149422** | yes |
| n15 K*⊕n9shear | 15 | 429 | .07825856 | .06080678 | .07825594 | −.04122069 | .03703787 | **+.03703525** | yes |
| n15 lead⊕n9shear | 15 | 507 | .11171803 | .09153304 | .11171542 | +.08482620 | .19654423 | **+.19654162** | yes |

All pass `R_J+ΣG_support≥0`; in many crystals support-conditioned bound is
essentially equal to actual g (because each support-size class has constant
or nearly constant C), leaving tiny slack. No R2/R_phi counterexample.

## 3. Candidate invalidity notes

- **Naive support-stratified sum** `Σ_s mass_s G_s` = `.03647484` at n9
  exceeds actual `Σg=.02711333`: **invalid as lower bound** (Jensen gives an
  upper bound for sum of conditional g); our early `G_stratified` values are
  flagged accordingly (corrected in output note).
- Deterministic-mass grid LP (`Σ≈.02623205`) and third-moment grid LP
  (`Σ≈.02708512`) are numerically stable across grids 401/1201/4801 but are
  **grid-restricted candidates**, not rigorous continuous lower bounds
  without a verified dual/error certificate; they are not needed for the
  valid support-conditioned proof above.
- Support-conditioned formula is valid and independently reproduces w3/w4:
  n9 `Gcond sum=.0271107164`, `R_J+sumG=.0062881463>0`.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_moment_envelope.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_support_envelope.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_lp_refine.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_support_conditioned.py
```

| file | content |
| :--- | :--- |
| `scripts/01_moment_envelope.py` → `outputs/01_moment_envelope.json` | per-level μ,v,g,G(L=ln3), distributions; formula checks |
| `scripts/02_support_envelope.py` → `outputs/02_support_envelope.json` | support classes, invalid naive stratified candidate, det-mass/third LP candidates (flagged noncertified) |
| `scripts/03_lp_refine.py` → `outputs/03_lp_refine.json` | grid refinement of candidate LPs (not certificates) |
| `scripts/05_support_conditioned.py` → `outputs/05_support_conditioned.json` | valid support-conditioned Gcond per level and all 7 crystals; passing table |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- **Valid support-conditioned envelope verified:** n9 `ΣGcond=.02711071643`,
  `R_J+ΣGcond=.00628814633>0`; closes unconditional `.0009441` gap. All 7
  crystals `R_J+ΣG_support≥0` (list above).
- **Formula verified:** two-point extremal `{μ−v/d,L}`, weights
  `d²/(d²+v), v/(d²+v)`; `G=ln[(d² e^{v/d}+v e^{-d})/(d²+v)]`, valid
  `v≤μ(L−μ)`.
- **Invalid candidate flagged:** direct sum of conditional G_s (naive
  stratified) is an upper bound and exceeds actual gap; don't use. Grid LP
  det/third candidates not certified without dual; support-conditioned bound
  is the valid lower bound.
- No R2/Rphi counterexample; support-conditioned only proves at tested
  crystals (no all-crystal uniform proof); no exact algebraic certificate;
  no unconditional Theta claim; EOH out of scope; corridor unchanged.
