# c7-e-w4 — Phase 10: E2/D/PZ and two-moment margins; targeted global/PZ checks

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 10; same roster) |
| Target | E2, D=nE−E2, Paley–Zygmund and two-moment LP bounds, E2max deficits for all known candidates; targeted global/search n=2/3/4 and structured candidates; check entropy/collision/PZ violations |
| Status | **partial / no counterexample.** All 28 known window candidates pass PZ and the two-moment LP target for `q_x≤m_n^{1/16}`; PZ/two-moment min margins listed. Trivial bound `q_x≤1−Λ` fails 11/28 window candidates, so the second moment is essential. No global candidate with c≤0 or entropy/collision/PZ violation found. No proof of the sufficient E2/PZ lemma. EOH out of scope; corridor unchanged. |

## 1. E2/D/PZ/two-moment table (`outputs/pz_table.json`)

Definitions: `E=E_q[a]=nΛ`; `E2=E_q[a²]`; `D=nE−E2=E_q[a(n−a)]≥0`;
`q_x=Pr_q[a=0]`. PZ: `q_x≤1−E²/E2`. Two-moment LP: maximize `q0` over
`q_a≥0, ∑q=1, ∑a q=E, ∑a² q=E2`, giving `q0max_LP`. Target `q_x≤m^{1/16}`
⇔ `E2≤E2max_PZ:=E²/(1−m^{1/16})`; `E2max_LP` is the largest E2 passing the
LP bound. All rows (28 window + 6 outside crystals) in `pz_table.json`.

**Window summary:** PZ passes on all 28/28; two-moment LP passes all 28/28;
trivial `q_x≤1−Λ` **fails 11/28** (e.g. p*, S62, S65, H×H, n4 S20²), so the
second moment is essential. Tightest rows:
| candidate | n,s | E | E2 | D | q_x | target m^{1/16} | PZ bound | PZ margin | E2max_PZ | E2 deficit PZ | q0max_LP | LP margin | E2max_LP | E2 deficit LP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **n3 S62** | 3,.6 | .504709 | 1.056110 | .458018 | .701091 | .801036 | .758802 | **.042234** | 1.280288 | .224178 | .755427 | .045609 | 1.329761 | .273651 |
| u1 H×H | 6,u1 | 1.528496 | 5.753638 | 3.417338 | .555399 | .637805 | .593944 | .043861 | 6.450386 | .696749 | .587847 | .049957 | 6.512557 | .758919 |
| n3 S65 | 3,.6 | .524004 | 1.103617 | .468394 | .689680 | .801095 | .751200 | .049895 | 1.380459 | .276842 | .747266 | .053829 | 1.426590 | .322973 |
| u1 H | 3,u1 | .764248 | 2.292744 | .000000 | .745251 | .798627 | .745251 | .053376 | 2.900459 | .607715 | .745251 | .053376 | 2.292744 | .000000 |
| n3 p* | 3,.6 | .388861 | .597992 | .568591 | .705607 | .800514 | .747132 | .053381 | .758011 | **.160019** | .715705 | .084809 | .767610 | .169618 |
| n3 refined .59 | 3,.59 | .414674 | .642042 | .601979 | .688198 | .800176 | .736201 | .068000 | .881153 | .218485 | .739068 | .073643 | .924124 | .232380 |
| n2 S20 | 2,.6 | .299809 | .406033 | .193585 | .753303 | .862194 | .778625 | .083569 | .652261 | .246228 | .753303 | .108891 | .599618 | .193585 |
| n4 S20² | 4,.6 | .599618 | .991836 | 1.406634 | .567466 | .743379 | .637499 | .105880 | 1.401058 | .409223 | .596492 | .146887 | 1.458361 | .466525 |
| n3 pH (non-global) | 3,.6 | .905028 | 2.715084 | 0 | .698324 | .801880 | .698324 | .103556 | 4.134232 | 1.419148 | .698324 | .103556 | 2.715084 | 0 |

* Tightest PZ margin: **S62 `.042234`** (then H×H `.043861`, S65 `.049895`, H `.053376`, p* `.053381`).
* Tightest E2 deficit vs PZ E2max: **p* `.160019`** (S62 `.224178`, S65 `.276842`); tightest LP E2 deficit is 0 at H and pH (their `a∈{0,n}` gives `E2=nE`, so the second-moment LP has no room, yet they pass).
* `D` is not universally positive: H and pH have `D=0` (only `a∈{0,n}`), while S62 `D=.458018`, p* `.568591`, S20 `.193585`, etc. All D≥0; no lower positive bound.
* Outside-window n2 crystals s=.70–.95 **fail PZ and LP** (e.g. s=.70 PZ margin −.058321, E2 deficit −.066419; LP margin −.048905), confirming window/global structure is essential. s=1 codes fail too.

## 2. Targeted checks / structured candidates (`outputs/structured_pz.json`, `n3_global_pz.json`)

* **n=4, n=5 K^⊥ structured global minimizers at u1** pass comfortably:
  n4 K=343: E=1.789801, E2=5.202294, D=1.956909, PZ margin .356719,
  E2 deficit PZ 7.163842, gap17 = H−(17/16)L =? (row in json) positive.
  n5 K=2401: E=2.421208, E2=7.681768, D=4.424273, PZ margin .450586,
  E2 deficit 11.074298. No violation.
* **n=6 H×H direct sum:** E=1.528496, E2=5.753638, D=3.417338, PZ margin
  .043861, E2 deficit .696749; pass, equality in H floor.
* **n=3 random multistart FISTA at s=.6** (12 random Dirichlet starts, 3000
  iterations): best found local support73, m=.028734677425 > global p* m=.028437990688,
  H=4.099026, c=.183125, gap17=.327522, gap23=.207206, norm²=.0185746,
  qx=.646418, E=.535108, E2=.972431, D=.632893, PZ margin .095491,
  E2 deficit .466705, trivial margin −.020598. It passes PZ/LP/H floors but is
  NOT global (energy above known p*); no new global candidate or violation.
* **Carried searches/structural checks:** Phase-8 n=3 targeted FISTA from
  p1⊗p2/refined supports and Phase-9 n=2 multistart (.5552–.6) all had positive
  entropy/collision margins; pH is non-global KKT; no global counterexample.
* No new exact rational candidate arose; no certified-global violation.

## 3. Missing lemma / status

Sufficient unproved PZ lemma: `E_q[a²]≤(nΛ_n)²/(1−m_n^{1/16})` (or the
two-moment LP analogue `E2≤E2max_LP`) for all window global minimizers ⇒
`q_x≤m_n^{1/16}` ⇒ `H≥H2≥(17/16)L_n` ⇒ TRMI(1/16) ⇒ conditional
`Θ≤3.3141480544`. Not proved; all known candidates pass with tightest PZ margin
S62 `.042234` and tightest E2 deficit p* `.160019`. Thresholds: window/global
structure essential (crystals fail). No proof of any positive c either. No
finite-only Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_pz_table.py` → `outputs/pz_table.json`, `outputs/pz_table.log`
* `scripts/02_structured_pz.py` → `outputs/structured_pz.json`
* `scripts/03_n3_global_pz.py` → `outputs/n3_global_pz.json`, `.log`
**Read-only inputs:** phase-0/1/5/6/7/8/9 outputs, prior briefs/syntheses. Only
this member dir written; no pycache; no git.
