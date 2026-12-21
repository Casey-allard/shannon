# c7-e-w2 — Phase 17: `R_J=Σ−ln(E C_i)−nΛln(1/s)` search and hierarchy — all positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-120`) |
| Target | search `R_J≤0` (valid intermediate Jensen bound) and `R_rep/R2/Rphi≤0` on LP vertices/mixtures/products/candidates; report min `R_J`, per-coordinate `E C_i` |
| Status | **negative-coverage** — no negative `R_J`, `R2`, `Rphi`, or `R_rep` among 53 tested points; min `R_J=+.08125121` at H u1; `R_J≤R2` all points; lead pilot reproduced |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_rj_search.py`, `outputs/01_rj_search.json` |

---

## 0. Implementation / hierarchy

`q_i` sequential conditionals, `C_i=Σq_i²`. Per-level Jensen:
`E[−ln C_i]≥−ln(E C_i)`, so
`R_J=Σ_i −ln(E C_i)−target ≤ R2=Σ_i E[−ln C_i]−target`, with
`target=nΛln(1/s)`. Also computed `R_rep=−ln E_q[∏C_i]−target`,
`Rphi=Σ_i Eφ(C_i)−target`, and `EH=Σ_i EH(q_i)`, gap `EH−target`.
Verified all points: `R_J≤R2`, `R_rep≤R2`, `R2≤Rphi`.

## 1. Pilot verification and minima

| point | n | s | `E C_i` per level | `R_J` | `R_rep` | `R2` | `Rphi` |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| p1 | 1 | u1 | [.709737] | **+.20499990** | .20499990 | .26396303 | .32795693 |
| p2 | 2 | u1 | [.739722,.850667] | +.23469653 | .25355816 | .31146875 | .43168535 |
| p1² | 2 | u1 | [.709737,.709737] | +.40999981 | .40999981 | .52792605 | .65591386 |
| p1³ | 3 | u1 | [.709737]×3 | +.61499971 | .61499971 | .79188908 | .98387080 |
| p1⊗p2 | 3 | u1 | [.709737,.739722,.850667] | +.43969643 | .45855807 | .57543177 | .75964228 |
| uniform n1 | 1 | u1 | [.362994] | +.70359941 | .70359941 | .70359941 | .73993289 |
| uniform n2 | 2 | u1 | [.362994]×2 | +1.40719882 | 1.40719882 | 1.40719882 | 1.47986578 |
| uniform n3 | 3 | u1 | [.362994]×3 | +2.11079823 | 2.11079823 | 2.11079823 | 2.21979867 |
| H u1 | 3 | u1 | [.587847,1,1] | **+.08125121** | .08125121 | .08125121 | .15249066 |
| Hdef s=.6 | 3 | .6 | [.533161,1,1] | +.16662106 | .16662106 | .16662106 | — |
| S62 s=.6 | 3 | .6 | [.770136,.874110,.929762] | +.21074461 | .23303594 | .28790137 | — |
| S65 s=.6 | 3 | .6 | [.759284,.856054,.932274] | +.23244166 | .25151389 | .31564481 | — |
| p* s=.6 | 3 | .6 | [.831871,.859100,.890986] | +.25273391 | .22822529 | .34380106 | — |
| n2 S20 s=.6 | 2 | .6 | [.803039,.880569] | +.19338871 | .20374654 | .26209752 | — |

- Lead pilot reproduced: p1 `.205000`, p2 `.234697`, S62 `.210745`,
  S20 `.193389`, p* `.252734`, H `.081251`.
- **Min `R_J` overall:** H u1 `+.08125121` (`R_J/n=.02708374`);
  **min by n:** n1 p1 `+.20499990`; n2 S20 s=.6 `+.19338871` (u1 min p2
  `+.23469653`); n3 H u1 `+.08125121`.
- **Min by (n,s):** n1 u1 p1 `.20499990`; n2 u1 p2 `.23469653`; n2 s=.6 S20
  `.19338871`; n3 u1 H `.08125121`; n3 s=.6 Hdef `.16662106`.
- `any_R_J_le_0=false`, `any_R2_le_0=false`, `any_Rphi_le_0=false`,
  `any_Rrep_le_0=false`; `all_RJ_le_R2=true`.

## 2. Coverage and per-coordinate data

53 points: p1,p2,p1²,p1³,p1⊗p2,uniform n1-3,H u1,Hdef s=.6,p*,S62,S65,n2 S20;
20 n2 random LP vertices +5 n2 mixtures; 10 n3 random LP vertices +4 n3
mixtures. JSON stores full per-coordinate `EC`, `ElogC`, `Ephi`, `EH`,
`target`, and all four R values per point. At H u1, `E C=[.587847,1,1]`:
levels 2,3 deterministic C_i=1; all cost carried by level1 but `R_J` positive.
p* E C=[.831871,.859100,.890986]; S20 [.803039,.880569]; S62
[.770136,.874110,.929762]; S65 [.759284,.856054,.932274].
R_J is often smaller than R_rep (p2 `.234697<.253558`, S20
`.193389<.203747`, S62 `.210745<.233036`, S65 `.232442<.251514`) but larger
at p* (`.252734>.228225`); both remain positive and ≤R2.

No negative R_J/R2/Rphi/R_rep; no exact rational negative candidate; no
unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase17/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rj_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_rj_search.py` → `outputs/01_rj_search.json` | per-level E C_i/E[-lnC]/Ephi/EH, R_J/R_rep/R2/Rphi for 53 points; hierarchy and minima |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No negative `R_J`/`R2`/`Rphi`/`R_rep`** among 53 points; min
  `R_J=+.08125121` at H u1; `R_J≤R2` all points.
- **Pilot verified:** p1 `.20499990`, p2 `.23469653`, H `.08125121`, S62
  `.21074461`, S65 `.23244166`, p* `.25273391`, S20 `.19338871`, Hdef
  `.16662106`; E C lists match lead.
- **Min R_J per (n,s):** n1 u1 `.20499990`; n2 u1 `.23469653`; n2 s=.6
  `.19338871`; n3 u1 `.08125121`; n3 s=.6 `.16662106`.
- R_J is smaller than R_rep at p2/S20/S62/S65 but larger at p*; both positive
  and ≤R2. No exact rational counterexample; no finite-only Theta claim; EOH
  out of scope; corridor unchanged.
