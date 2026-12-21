# c7-e-w2 — Phase 23: direct search/optimization of R_J and B2 on n=2 u1 face P2 — p2 remains minimum

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-138`) |
| Target | direct optimization/search of `R_J` and `B2` over `P2=ker R_2∩Δ` (dim24): random LP vertices, convex mixtures, deformed directions, SLSQP/Powell/multistart |
| Status | **negative-coverage** — no negative and no below-p2 point among 340 tested; min `R_J=+.2346965315`, min `B2=+.2261146694`, both exactly at p2; all tested right slopes at p2 positive; SLSQP/Powell return p2 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_p2_opt.py`, `outputs/01_p2_opt.json` |

---

## 0. Definitions / evaluator

`P2={p≥0: W2 p=theta^{-2}1}`, `W2=W_{u1}^{⊗2}`, affine dim24; `N=49`.
Sequential conditionals `q_i` from `K_x(y)=p_yW2_xy/m`; `C_i=Σq_i²`,
`E C_i`; `z_i=1−E C_i`; `target=2Λln(1/u1)`, `Λ=E_q[a]/2`;
`R_J=Σ−ln(E C_i)−target`; `B2=Σ(z_i+z_i²/2)−target≤R_J`.
Evaluator uses exact prefix recursion over positive prefixes; float64.
No interval B&B/exact SOS certificate completed here.

## 1. Verified base values

| point | `EC` | `R_J` | `B2` |
| :--- | :--- | ---: | ---: |
| p2 (support21) | `[.739722,.850667]` | **`.2346965315`** | **`.2261146694`** |
| p1² (support25) | `[.709737,.709737]` | `.409999807` | `.389056883` |
| uniform n2 | `[.362994,.362994]` | `1.407198822` | `1.060249386` |
| S20 s=.6 (outside u1 P2) | `[.803039,.880569]` | `.1933887094` | `.1897704214` |

All match Phase-22/lead known values. p2 `z=[.260278,.149333]`.

## 2. Search coverage / minima (340 points)

- **LP vertices:** 150 random LP vertices of P2; min `R_J=.27683538`,
  min `B2=.25710358` (both >p2).
- **Convex mixtures:** 120 random convex mixtures of `{p2,p1²,uniform}∪150 LP
  vertices`; all above p2.
- **Deformed directions from p2:** 70 points `(1−t)p2+tq` with
  q∈{uniform,p1²,LP_0..LP_4}, t∈{1e−4,1e−3,1e−2,.05,.1,.2,.4,.7,1}.
- **Right slopes at p2** (t=1e−4) all positive:
  `R_J` slopes `1.10379–1.55735`; `B2` slopes `1.02054–1.43369`
  (uniform 1.40247/1.30442; p1² 1.45185/1.34464; LP_0 1.36103/1.25923;
  LP_1 1.10379/1.02054; LP_2 1.55735/1.43369).
- **SLSQP/Powell convex hull** (softmax over p2,p1²,uniform +7 LP vertices):
  - SLSQP `R_J`: `.2346965494` success (p2; numeric tolerance).
  - SLSQP `B2`: `.2261146720` success.
  - Powell `R_J`: `.2346965315` success (p2 exact value).
  - Powell `B2`: `.2261146694` success.
- **No below-p2 and no negative:** `below_p2_RJ=false`, `below_p2_B2=false`,
  `any_RJ_le_0=false`, `any_B2_le_0=false`.
- **Summary minima:** `R_J=.23469653145681` at p2; `B2=.22611466941223` at p2.

## 3. Limitations / files

Full dim24 global interval B&B/exact algebraic SOS proof of
`min_{P2}R_J=R_J(p2)` was **not** completed; search is finite/nonexhaustive
(340 points + four optimizer runs). p2 is a numerically stored distribution
(phase0 w1); its exact algebraic certificate/Q(u1) membership not re-proved
here. No exact rational negative candidate; no unconditional Theta claim;
EOH out of scope; corridor unchanged.

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_p2_opt.py
```

| file | content |
| :--- | :--- |
| `scripts/01_p2_opt.py` → `outputs/01_p2_opt.json` | R_J/B2 evaluator, p2/p1²/uniform/S20 check, 150 LP vertices, 120 mixtures, 70 deformed directions, slopes, SLSQP/Powell multistart |

## 4. Handoff

- **p2 remains minimum on tested P2:** `R_J=.2346965315`,
  `B2=.2261146694`; no negative/below-p2; all slopes at p2 positive
  (`R_J` 1.10–1.56, `B2` 1.02–1.43).
- SLSQP/Powell over convex hull return p2 (values above). p1² `.409999807`
  /B2 `.389056883`; uniform `1.407198822`/B2 `1.060249386`; S20 `.1933887094`
  /B2 `.1897704214`.
- Nonexhaustive; no interval B&B/SOS certificate; no finite-only Theta claim;
  EOH out of scope; corridor unchanged.
