# c7-e-w2 — Phase 16: Jensen collapse `R_rep=−ln E_q[∏ C_i]−nΛln(1/s)` — all positive; identity fails at p2 and 43/51 points

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-117`) |
| Target | search `R_rep≤0` on u1-face LP vertices/mixtures/products, H/uniform/p1/p2; check candidate identity `E Z = m^{-2}Σ p_x p_y² W_xy²` |
| Status | **negative-coverage** — `R_rep>0` at all 51 tested points; min `R_rep=+.08125121` at n=3 hyperplane u1; **candidate identity FAILS at p2 and 43/51 points** (holds only 8: p1,p1²,p1³,uniform n1-3,H u1,Hdef s=.6) |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_rrep_search.py`, `outputs/01_rrep_search.json` |

---

## 0. Definitions / implementation

Sequential conditionals `q_i` and `C_i=Σ q_i²` as in Phase 14; actual
`E_q[Z]` with `Z=∏_i C_i` computed by exact nested recursion over `x` and
`y`-prefixes under `K_x(y)=p_yW_xy/m`; `R_rep=−ln E_q[Z]−nΛln(1/s)`;
`R2=E_q[−ln Z]−nΛln(1/s)`. Candidate formula
`cand=m^{-2}Σ_{x,y}p_xp_y²W_xy² = Σ_x p_x Σ_y K_x(y)²`; `identity_holds` iff
`|cand−E[Z]|<1e−9`. All points: `R_rep≤R2` (`Rrep_le_R2_all=true`),
consistent with Jensen.

## 1. Pilot verification and key values

| point | n | s | `E_q[Z]` | cand | diff `cand−EZ` | identity | `R_rep` | `R2` | `R2−R_rep` |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: |
| p1 | 1 | u1 | .7097372833 | .7097372833 | +2e−16 | holds | **+.20499990** | .26396303 | .05896312 |
| p2 | 2 | u1 | .6174995000 | .6129735246 | **−.0045259754** | **FAILS** | +.25355816 | .31146875 | .05791059 |
| p1² | 2 | u1 | .5037270113 | .5037270113 | −1e−16 | holds | +.40999981 | .52792605 | .11792624 |
| p1³ | 3 | u1 | .3575138405 | .3575138405 | −2e−16 | holds | +.61499971 | .79188908 | .17688937 |
| p1⊗p2 | 3 | u1 | .4382624176 | .4350501641 | **−.0032122535** | **FAILS** | +.45855807 | .57543177 | .11687370 |
| H u1 | 3 | u1 | .5878471828 | .5878471828 | −2e−16 | holds | **+.08125121** | .08125121 | ≈0 |
| Hdef s=.6 | 3 | .6 | .5331606379 | .5331606379 | −1e−16 | holds | +.16662106 | .16662106 | ≈0 |
| uniform n1 | 1 | u1 | .3629939408 | .3629939408 | −6e−17 | holds | +.70359941 | .70359941 | 0 |
| uniform n2 | 2 | u1 | .1317646010 | .1317646010 | −1e−16 | holds | +1.40719882 | 1.40719882 | 0 |
| uniform n3 | 3 | u1 | .0478297518 | .0478297518 | +3e−17 | holds | +2.11079823 | 2.11079823 | 0 |
| S62 | 3 | .6 | .6121031635 | .6069009151 | **−.0052022484** | **FAILS** | +.23303594 | .28790137 | .05486544 |
| S65 | 3 | .6 | .5945196897 | .5897995414 | **−.0047201482** | **FAILS** | +.25151389 | .31564481 | .06413093 |
| p* | 3 | .6 | .6525513127 | .6459789193 | **−.0065723934** | **FAILS** | +.22822529 | .34380106 | .11557578 |
| n2 S20 | 2 | .6 | .6998449034 | .6952839361 | −.0045609673 | **FAILS** | +.20374654 | .26209752 | .05835098 |

- **Identity verification:** holds at n=1, p1, p1², p1³, uniform n1-3, H u1,
  Hdef s=.6 (8 points); **FAILS at p2** (`cand−EZ=−.0045259754`, matching lead
  `.004525975445`), p1⊗p2, S62, S65, p*, S20 and 43/51 total; max |diff|
  `.02260814`. Reason as lead: candidate is the full-row collision
  `Σ_yK_x(y)²`, not the product of sequential conditional collisions `∏C_i`.
- **No negative R_rep:** `any_R_rep_le_0=false`, `any_R2_le_0=false`; min
  overall `+.08125121` (H u1), `R_rep/n=.02708374`.

## 2. Minima and coverage

- **Min `R_rep` by n:** n1 p1 `+.20499990`; n2 `n2_S20_s0.6` `+.20374654`
  (u1 min `n2_LP_17` `+.25314334`, p2 `+.25355816`); n3 H u1 `+.08125121`.
- **Min by (n,s):** n1 u1 p1 `.20499990`; n2 u1 `n2_LP_17` `.25314334`;
  n2 s=.6 S20 `.20374654`; n3 u1 H `.08125121`; n3 s=.6 Hdef `.16662106`.
- **s=.6 candidates:** p* `+.22822529`, S62 `+.23303594`, S65 `+.25151389`,
  n2 S20 `+.20374654`, Hdef `+.16662106`; all positive, all fail identity
  except Hdef.
- **Coverage (51 points):** p1,p2,p1²,p1³,p1⊗p2,uniform n1-3,H u1,Hdef s=.6;
  p*,S62,S65,n2 S20; 20 n2 random LP vertices +5 n2 mixtures; 8 n3 random LP
  vertices +4 n3 mixtures. `R_rep≤R2` all; identity holds8/fails43.
- Uniform/H-like points have large Jensen gap (`R2−R_rep≈.059–.12` at p2/p*/
  S20 etc); H/Hdef and uniform have equality. S62/S65 values differ slightly
  from lead pilot if reconstruction tolerance; all positive.
- No negative `R_rep` found; only the stronger Jensen relaxation could die at
  a negative point, none exists in tested set. No exact rational negative
  candidate; no unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rrep_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_rrep_search.py` → `outputs/01_rrep_search.json` | actual E_q[Z] by prefix recursion, candidate identity check, R_rep/R2 for 51 points; minima/identity fail summaries |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No `R_rep≤0`:** 51 points all positive; min `+.08125121` at H u1
  (`R_rep/n=.02708374`); R2 likewise min `+.08125121`.
- **p2 identity failure reproduced:** `EZ=.6174995000`,
  `cand=.6129735246`, diff `−.0045259754`; identity holds only 8 points
  (p1,p1²,p1³,uniform n1-3,H,Hdef) and fails43/51 incl p1⊗p2,S62,S65,p*,S20.
- **Min R_rep per (n,s):** n1 u1 p1 `.20499990`; n2 u1 `n2_LP_17`
  `.25314334`, n2 s=.6 S20 `.20374654`; n3 u1 H `.08125121`, n3 s=.6 Hdef
  `.16662106`; S62 `.23303594`, S65 `.25151389`, p* `.22822529`.
- R_rep≤R2 all points; Jensen gap can be `.059–.12` at p2/S62/S65/p*/S20;
  no negative, no exact rational counterexample; no finite-only Theta claim;
  EOH out of scope; corridor unchanged.
