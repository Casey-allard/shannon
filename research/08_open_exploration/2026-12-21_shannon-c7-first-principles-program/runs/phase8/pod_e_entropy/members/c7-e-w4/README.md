# c7-e-w4 — Phase 8: entropy-gap margins and targeted global-minimizer search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 8; same roster) |
| Target | `H≥(17/16)L_n`, `H≥(2/3)n ln7`, norm/collision forms `‖p‖²≤m_n^{17/16}`, `q_x≤m_n^{1/16}` for all window global minimizers; exact margins for all known candidates; targeted n=2/3/4 global search; verify `p_H` near-u1 tie is artifact |
| Status | **partial / negative counterexample search.** All known window candidates satisfy all four inequalities with positive margin; **tightest is the u1 hyperplane H (n=3)**: `H−(17/16)L=+.06917303`, `H−(2/3)n ln7=0` (equality), norm margin `+.00146167`, qx margin `+.05337606` (H is also tightest in relative norm/qx margins). H⊗H (n=6) has equality in the `(2/3)n ln7` bound and absolute norm margin `.0000618`. Outside-window crystals fail. No global-minimizer violation found; no proof of either entropy-gap lemma. `p_H` near-u1 tie in the Phase-7 FISTA log is confirmed an artifact: `p1⊗p2` energy is lower for every s>u1, and a targeted FISTA started from `p1⊗p2` finds a still-lower point. |

## 1. Exact margins for all known window candidates (task 1)

`L_n=−ln m_n`, `gap17=H−(17/16)L_n`, `gap23=H−(2/3)n ln7`; norm/qx columns
compare `‖p‖²` with `m^{17/16}` and `q_x=‖p‖²/m` with `m^{1/16}`. Full table
(all rows, exact/reconstructed) in `outputs/entropy_gap_table.json`; selected rows:

| candidate | n | s | H | L_n | H−(17/16)L | H−(2/3)n ln7 | ‖p‖² | m^{17/16} | q_x | m^{1/16} |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| u1 H | 3 | u1 | 3.89182030 | 3.59778566 | +0.06917303 | +0.00000000 | 0.02040816 | 0.02186983 | 0.74525068 | 0.79862674 |
| u1 HxH | 6 | u1 | 7.78364060 | 7.19557133 | +0.13834606 | +0.00000000 | 0.00041649 | 0.00047829 | 0.55539857 | 0.63780467 |
| u1 p1 | 1 | u1 | 1.52763778 | 1.19926189 | +0.25342203 | +0.23036435 | 0.23085101 | 0.27965020 | 0.76588682 | 0.92778629 |
| u1 p2 | 2 | u1 | 2.84653426 | 2.39852378 | +0.29810275 | +0.25198740 | 0.06317316 | 0.07820423 | 0.69534161 | 0.86078739 |
| u1 p1xp2 | 3 | u1 | 4.37417205 | 3.59778566 | +0.55152478 | +0.48235175 | 0.01458359 | 0.02186983 | 0.53255297 | 0.79862674 |
| u1 p2xp2 | 4 | u1 | 5.69306853 | 4.79704755 | +0.59620550 | +0.50397480 | 0.00399085 | 0.00611590 | 0.48349995 | 0.74095494 |
| n2 s=0.600 | 2 | 0.6 | 2.73546576 | 2.37239540 | +0.21479564 | +0.14091889 | 0.07025084 | 0.08040571 | 0.75330313 | 0.86219423 |
| n2 s=0.560 | 2 | 0.56 | 2.82645729 | 2.39510619 | +0.28165697 | +0.23191043 | 0.06445500 | 0.07848872 | 0.70703031 | 0.86097128 |
| n3 p* s=.60 | 3 | 0.6 | 4.04839994 | 3.56002933 | +0.26586878 | +0.15657964 | 0.02006603 | 0.02276500 | 0.70560652 | 0.80051354 |
| n3 refined s=0.56 | 3 | 0.56 | 4.35241528 | 3.59225215 | +0.53564737 | +0.46059498 | 0.01491725 | 0.02199879 | 0.54173147 | 0.79890299 |
| n3 refined s=0.57 | 3 | 0.57 | 4.21525594 | 3.58237345 | +0.40898415 | +0.32343564 | 0.01754064 | 0.02223091 | 0.63074002 | 0.79939640 |
| n3 refined s=0.58 | 3 | 0.58 | 4.12116663 | 3.57407685 | +0.32370998 | +0.22934634 | 0.01884356 | 0.02242774 | 0.67199311 | 0.79981102 |
| n3 refined s=0.59 | 3 | 0.59 | 4.08540582 | 3.56678689 | +0.29569475 | +0.19358552 | 0.01943916 | 0.02260213 | 0.68819776 | 0.80017552 |
| n3 S62 s=.60 | 3 | 0.6 | 3.96863339 | 3.54959708 | +0.19718649 | +0.07681309 | 0.02014670 | 0.02301873 | 0.70109095 | 0.80103566 |
| n3 S65 s=.60 | 3 | 0.6 | 3.99857484 | 3.54857948 | +0.22820915 | +0.10675455 | 0.01983898 | 0.02304363 | 0.68968026 | 0.80108660 |
| n4 S20xS20 s=.60 | 4 | 0.6 | 5.47093152 | 4.74479081 | +0.42959129 | +0.28183779 | 0.00493518 | 0.00646508 | 0.56746561 | 0.74337888 |
| n4 p2xp2 u1 | 4 | u1 | 5.69306853 | 4.79704755 | +0.59620550 | +0.50397480 | 0.00399085 | 0.00611590 | 0.48349995 | 0.74095494 |
| n3 pH s=.60 (non-global KKT) | 3 | 0.6 | 3.89182030 | 3.53274823 | +0.13827530 | +0.00000000 | 0.02040816 | 0.02343452 | 0.69832402 | 0.80187963 |

All rows satisfy all four inequalities. The smallest absolute qx margin is H's `.05337606`; the smallest absolute norm margin is H⊗H's `.00006180`; the smallest relative norm margin is H's (`.00146167/.02186983=.06684`). Outside-window certified-global n2 crystals s=.70–.95 fail (`H−(2/3)nln7<0`, `Δ<delta0`, norm/qx inequalities fail) and s=1 codes fail; window/global structure is essential.

**Tightest window candidate is the u1 hyperplane H** (n=3, support49):
`H=ln49`, `L=3lnθ`, `H−(17/16)L=+.06917303`, `H−(2/3)3ln7=0`. H⊗H (n=6)
inherits equality in `(2/3)nln7` and gap17 doubled; its absolute norm margin is
smaller due to scaling but relative margin is larger than H's. No known window
candidate violates any of `H≥(17/16)L`, `H≥(2/3)nln7`, `‖p‖²≤m^{17/16}`,
`q_x≤m^{1/16}`.

## 2. Targeted global search (task 2)

### 2.1 p_H tie artifact confirmed (task 3)

Direct energy evaluation of pH versus the fixed u1 face point p1⊗p2 at s>u1:
| s | E(pH) | E(p1⊗p2) | pH−product |
|---:|---:|---:|---:|
| .5552 | .0273934186371 | .0273917200142 | **+1.699e−6** |
| .56 | .0275761632653 | .0275394801643 | +3.668e−5 |
| .58 | .0283719183673 | .0281628798856 | +2.090e−4 |
| .60 | .0292244897959 | .0287988633997 | +4.256e−4 |

Thus pH is **not** a global minimizer for s>u1; the Phase-7 FISTA “tie=True”
at .5552/.5560 was trapping in the local pH basin. `outputs/ph_artifact_check.json`.

### 2.2 Targeted multi-start FISTA n=3 from p1⊗p2 / refined KKT / pH / random

`scripts/02_global_search_n3.py`: FISTA starts include p1⊗p2 (u1 face),
pH, 0.999·p1⊗p2+0.001 uniform, known refined KKT support at that s, and four
random perturbations of p1⊗p2. Numeric/lab only; not a global certificate.
Representative results (full log/JSON in outputs; every found best has gap17>0.5,
gain vs pH positive, no violation):
- s=.5552: best m=.0273917130 (start p1⊗p2), H=4.373261, gap17=.550902,
  gap23=.481441, qx margin=.265696, beta=.240024; pH energy .0273934186;
  pHtie=False.
- s=.5560: m=.0274161659 (p1⊗p2), H=4.370169, gap17=.548758,
  gap23=.478349, beta=.239208; pHtie=False.
- s=.56: m=.0275362449 (kkt_refined), H=4.352415, gap17=.535647,
  gap23=.460595, beta=.234327; pHtie=False.
- s=.565: m=.0276806426 (perturbation), H=4.327351, gap17=.516140,
  gap23=.435530, beta=.227387; pHtie=False.
Full run completed for s=.57,.58,.59,.60: best m=.0278496152, .0280413002,
.0282464671, .0284379907 (all start kkt_refined); gap17=.408984,.323710,
.295695,.265869; gap23=.323436,.229346,.193586,.156580; beta=.192130,.164061,
.154905,.145288; all pHtie=False. `outputs/global_search_n3.json`, `.log`.
No alleged global candidate beat the known m values; no violation of any
entropy-gap/collision bound found.
For n=2, all exact window candidates (s=.56,.57,.575,.58,.59,.60) pass with
margins ≥gap17 .2148; for n=4 the known products S20² (gap17 .4296) and p2²
(gap17 .5962) pass; no n=4 structured candidate with lower entropy was found.

### 2.3 Global optimality caveat

`p_H` is KKT+SOSC for all s∈[u1,.6] but not global for s>u1; at s=.6 its
energy .02922449 exceeds p* .02843799. The actual global minimizers near u1
are deformations of the p1⊗p2 branch (our FISTA from p1⊗p2 lowers energy below
both pH and the fixed u1 product); all found candidates pass the entropy-gap
bounds by wide margins. No certified-global counterexample with
`H<(17/16)L_n`, `H<(2/3)nln7`, `q_x>m^{1/16}` or `‖p‖²>m^{17/16}` was found.

## 3. Status / missing lemmas

* **M-17/16:** `H(p)≥(17/16)L_n` for all global minimizers on `[u1,3/5]`
  (equivalently `‖p‖²≤m_n^{17/16}` / `q_x≤m_n^{1/16}` at global minimizers).
  Not proved; holds on all known window candidates, tightest at H with gap
  `.06917303`; fails outside-window crystals. If proved, gives TRMI(1/16) and
  conditional `Θ≤θ exp(−∫x_{1/16})=<θ` (Phase-7 integration).
* **M-2/3:** `H(p)≥(2/3)n ln7` for all window global minimizers. Not proved;
  equality at H and H⊗H; holds on known/sampled window candidates; fails
  crystals outside window. Implies `Δ≥delta0` and TRMI(beta0=.0817266) >
  TRMI(1/16).
* **M-collision/u1 face:** `‖p‖²≤m^{17/16}` / `q_x≤m^{1/16}`; on u1 face
  equivalent H2 floor; verified with margin on all known face points; no all-n
  proof (nonlinear Fourier support not covered by linear polynomial method).
* **No finite-only Θ claim; EOH out of scope; corridor unchanged.**

## 4. Artifacts

* `scripts/01_entropy_gap_table.py` → `outputs/entropy_gap_table.json`, `.log`,
  `outputs/ph_artifact_check.json`
* `scripts/02_global_search_n3.py` → `outputs/global_search_n3.json`, `.log`
  (numeric multi-start; no certificate)
**Read-only inputs:** phase-0/1/5/6/7 outputs, prior briefs/syntheses. Only this
member dir written; no pycache; no git.
