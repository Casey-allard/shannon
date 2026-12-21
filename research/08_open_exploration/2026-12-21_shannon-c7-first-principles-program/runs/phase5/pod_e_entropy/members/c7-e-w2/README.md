# c7-e-w2 — Phase 5: TRMI(1/8) on the stationary and KKT classes

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-72`) |
| Target | exhaustive/computational test of TRMI(1/8) on STATIONARY and KKT classes + exact rational falsifier hunt |
| Status | **partial-negative** — stationary classification proved and all stationary/u1-face points pass TRMI with huge margin; exhaustive n=1 KKT over 127 supports × 11 rationals and n=2/n=3 multistart exact-rational KKT search found **zero** TRMI violations; no exact rational KKT falsifier found |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/{verification_lib.py,k1_lib.py,01_stationary_class.py,02_kkt_search.py}`, `outputs/{01_stationary_class.json,02_kkt_search.json}` |

---

## 0. Outcome in one screen

1. **Stationary classification [proved + numerically verified].** For
   `s in (u1,1]`, `W_s` has eigenvalues `1+2s cos(2πk/7)`; the only zero in
   `[u1,1]` is the `k=3,4` eigenvalue `1-2s cos(π/7)` at `s=u1`. Hence `W_s`
   is invertible for `s>u1` up to 1 and `W_s^{⊗n} p = m·1` has the unique
   solution `p=uniform`, `m=(1+2s)^n/7^n`. At `s=u1`,
   `R_n := W_{u1}^{⊗n} - theta^{-n} J_n` is PSD with `R_n 1=0`; stationarity
   gives `R_n p=(m-theta^{-n})1`, forcing `m=theta^{-n}` and
   `p in ker(R_n) ∩ Delta = Argmin_n(u1)`. Verification at n=1,2,3 in
   `outputs/01_stationary_class.json`.

2. **Uniform stationary point: exact all-n TRMI/RENYI(3/2) formulas [proved].**
   For `p=uniform`, `q=q_1^{⊗n}` with
   `q_1(x,y)=W_1(x,y)/(7(1+2s))`; hence
   ```
   Delta_n = log(1+2s),  Lambda_n = 2s/(1+2s),
   I_q/n = log(7/(1+2s)) + (2s/(1+2s)) log s .
   ```
   At `s=3/5`: `Delta=.78845736`, `Lambda=.54545455`, `I_q/n=.87882063`,
   TRMI ratio `Delta/(I_q/n)=.89717666` (margin `+.7722` over `1/8`).
   At `s=.56/.58`: ratios `.84602270/.87188979`. Holds for all `n>=1`
   (all three quantities are n-independent after dividing by n).
   `RENYI(3/2)` likewise holds with huge margin at all tested stationary
   points (min ratio `2.31` at n=1, see below).

3. **s=u1 face (`Argmin_n(u1)`).** n=1: the face is a 2-dimensional polytope
   inside the 6-simplex; all **7 vertices** (support size 5) were enumerated
   from the kernel of `W_{u1}-theta^{-1}J`; min TRMI ratio `.30937956`, min
   RENYI(3/2) ratio `2.44116`. n=2: 30 random LP vertices of
   `{p>=0: W_n p=theta^{-n}1}`; min TRMI ratio `.25316209`; min RENYI(3/2)
   ratio `1.97471`. n=3: 30 random LP vertices; min TRMI ratio `.28415922`;
   min RENYI(3/2) ratio `2.20284`. Products of n=1 vertices were also tested
   for n=2,3 and pass. **No stationary violation.**

4. **KKT class exhaustive/multistart exact-rational search — zero TRMI
   violations.** (KKT only; not global.)
   - **n=1, all 127 supports × 11 rational `s` in `[u1,.6]`**
     (`111/200,139/250,14/25,113/200,57/100,23/40,29/50,117/200,59/100,119/200,3/5`):
     15 valid strict KKT points at each `s`, all exact rational; **0 TRMI
     violations**; min TRMI ratios range `.29152725` (s=.60, new support
     `{0,1,2,3,4,5}`, m=.3074074) to `.31080055`; all RENYI(3/2) ratios ≥
     `2.3106` (threshold 1).
   - **n=2, 40 FISTA starts at each of 5 rational s** (`14/25,57/100,29/50,
     59/100,3/5`), found supports re-solved **exactly over Q**:
     40/40/40/39/39 distinct strict exact KKT points; **0 violations**;
     min TRMI ratios `.19764613 / .18488532 / .17910182 / .17210966 /
     .16360081`; all RENYI(3/2) ratios ≥ `1.29770`.
   - **n=3, 12 starts at `14/25,29/50,3/5`**, found supports re-solved
     exactly over Q: 7/11/12 distinct strict exact KKT points; **0
     violations**; min TRMI ratios `.24356170 / .17839816 / .15331925`;
     all RENYI(3/2) hold.
   - **S62/S65 support continuation across the window:** exact KKT on the
     S62/S65 support is positive with nonnegative off-slack only at
     `s=3/5` (for `s<3/5` the minimum off-support slack becomes negative:
     S62 `.6` slack `+3.54e-5`, at `.59` `-5.48e-4`, at `.58` `-1.32e-3`,
     at `.57` `-2.05e-3`, at `.56` `-2.74e-3`; S65 analogous). At `s=3/5`
     exact ratios are `.1272978422` (S62) and `.1371898634` (S65), both
     `>1/8`; S62 is the lowest TRMI ratio found anywhere in the KKT class
     and `<1/7` (so TRMI(1/7) fails there). **No exact rational KKT
     falsifier of TRMI(1/8) found.**

5. **No global certificate/counterexample in this round.** The KKT points
   above are not global minimizers in general. Phase-4 status is unchanged:
   K1 n=2 exact rational lower bound `92765173/1000000000`, gap
   `.000491897` to `143104/1534511`; K2 prior dual `<=.093122280`, gap
   `1.35e-4`; K1 n=3/KKT-MILP incomplete; n=3 `p*` and n=2 `s<1` global
   optimality open. No finite-only Theta claim.

---

## 1. Stationary classification proof (all n)

Let `A=A(C7)` with eigenvalues `2cos(2πk/7)` (`k=0,...,6`). Then
`W_s=I+sA` has eigenvalues `λ_k(s)=1+2s cos(2πk/7)`.
- `k=0`: `1+2s>0`.
- `k=1,6`: `1+2s cos(2π/7)>0` for `s>=0`.
- `k=2,5`: `1+2s cos(4π/7)>1-2cos(4π/7)/?`; `cos(4π/7)≈-.22252`, so for
  `s<=1`, `1+2s cos(4π/7) >= 1-0.44504>0`.
- `k=3,4`: `1+2s cos(6π/7)=1-2s cos(π/7)`, which is `0` exactly at
  `s=1/(2cos(π/7))=u1`, negative for `s>u1`, and nonzero for `s≠u1`.
Thus for `s in (u1,1]`, `W_s` is invertible (in fact `λ_{3,4}<0` for
`s>u1`, which is why the quadratic form is indefinite). `W_s 1=(1+2s)1`, so
`W_s^{⊗n}1=(1+2s)^n1`. If `W_s^{⊗n}p=m1`, invertibility gives
`p=m(W_s^{⊗n})^{-1}1 = m(1+2s)^{-n}1`; summing gives
`m=(1+2s)^n/7^n` and `p` uniform. (No positivity assumption on `p` needed.)

At `s=u1`, set `J_N=1_N1_N^T=J^{⊗n}`. Since `W_{u1}` is PSD with kernel
dimension2 (the `k=3,4` eigenspace) and `1` is eigenvector with eigenvalue
`1+2u1=7/theta`, `R_n=W_{u1}^{⊗n}-theta^{-n}J_N` is PSD:
`R_n 1=0`, and on `1^{⊗n}` both terms cancel; on its orthogonal complement
`J_N=0` and `W_{u1}^{⊗n}` is PSD. For stationary `p`,
`R_n p=(m-theta^{-n})1`; pairing with `1` and using `1^T R_n=0` gives
`m=theta^{-n}`, then `R_n p=0`. Hence `p in ker R_n∩Delta`, which is
exactly `Argmin_n(u1)` because for `p in Delta`,
`p^T R_n p=p^T W_{u1}^{⊗n}p-theta^{-n} >=0` and equality iff `p` is a
global minimizer. This is the complete classification.

Exact uniform formulas: `H(p)=n log7`, `ln m=n log((1+2s)/7)`, so
`Delta=log(1+2s)`. `q_1` has 7 diagonal entries `1/[7(1+2s)]` and 14
adjacent entries `s/[7(1+2s)]`; `E_q[a]=7·14?` summing gives
`E_q[a]=n·2s/(1+2s)`, so `Lambda=2s/(1+2s)`. Then
`I_q=nΛ log s - n log((1+2s)/7)` gives the formula in §0.2. Since
`1+2s>=1+2u1` and `I_q/n<=log7` (or directly the displayed ratio), TRMI
ratio is `.846`–`.897` across the window, far above `.125`.

---

## 2. KKT search details

All supports from numeric multistart were re-solved exactly over `Q` with
`verification_lib.kkt_solve`; accepted points have all support weights `>0`,
exact on-support residual `0`, and off-support slack `>=0` (strict local
KKT; no global claim). Entropies use 70-digit `Decimal` logs; RENYI(3/2)
uses `D_{3/2}=2 ln(p^T W_{s^{3/2}}p/m^{3/2})` (float evaluation).
Outputs: `outputs/02_kkt_search.json`.

Key exact points:
- n=1 s=3/5: lowest-ratio KKT support `{0,1,2,3,4,5}`,
  `m=83/270=0.3074074074`, `Delta=.31357786`,
  `Lambda=.20348059`, `I_q=1.07563825`, TRMI ratio `.29152725`.
- n=2 s=3/5: 39 distinct exact KKT supports found; min ratio `.16360081`
  (equals the known candidate `m_2=143104/1534511` ratio).
- n=3 s=3/5: 12 distinct exact KKT supports found; min ratio `.15331925`
  (support size 70, `m=.028722272`), above S62's exact `.12729784`.
- S62/S65 continuation: positive KKT only at `s=3/5`; below that the exact
  off-support slack is negative, so they are not KKT points at lower `s`.

No exact rational KKT point with TRMI ratio `<1/8` was found. Since all
tested KKT points are exact rational, any future violation found on a
rational support/s can be re-verified by the same `kkt_solve` + Decimal
pipeline.

---

## 3. Other items / negative steps

- **Random non-stationary p:** lead's clue (non-stationary p can violate
  TRMI by large margins) is consistent with our stationary/KKT results;
  stationarity/KKT is doing real work. We did not re-enumerate random
  non-stationary points.
- **RENYI-LP:** owned by w3 in Phase 4; not recomputed here. We tested
  TRMI(1/8) and RENYI(3/2); both hold on all tested stationary and KKT
  points.
- **All-n proof:** no new all-n derivation; the stationary class is proved
  exactly but global minimizers at `s>u1` are non-stationary (they are KKT
  boundary points with support much smaller than `7^n`), so stationarity
  alone does not prove TRMI for global minimizers.
- **Global certification:** unchanged from Phase 4; K1 n=2 rational
  certificate replayed (Phase-4 artifact), K2/K1 n=3/KKT-MILP remain
  incomplete/open; no global counterexample.

---

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_stationary_class.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_kkt_search.py
```

| file | content |
| :--- | :--- |
| `scripts/verification_lib.py` | exact Fraction KKT solver + 70-digit Decimal stats |
| `scripts/01_stationary_class.py` → `outputs/01_stationary_class.json` | eigenvalue/stationary classification, uniform closed formulas, u1-face vertices/products, RENYI(3/2) |
| `scripts/02_kkt_search.py` → `outputs/02_kkt_search.json` | n=1 exhaustive 127 supports × 11 rational s; n=2/n=3 multistart exact KKT; S62/S65 continuation; TRMI and RENYI(3/2) |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

---

## 5. Handoff to `c7-pod-e`

- **Stationary class:** proved classification (s>u1 unique uniform;
  s=u1 `Argmin_n(u1)`); exact all-n uniform formulas
  `Delta=log(1+2s)`, `Lambda=2s/(1+2s)`,
  `I_q/n=log(7/(1+2s))+2s/(1+2s)log s`; TRMI ratios `.846–.897` on the
  window (huge margin). s=u1 faces: n=1 7 vertices (min ratio `.30938`),
  n=2/n=3 random LP vertices min `.25316/.28416`; RENYI(3/2) all hold.
- **KKT class:** n=1 all 127 supports × 11 rational s (15 strict KKT each)
  zero violations; n=2 40-start/s multistart exact-rational KKT 0
  violations (min `.16360` at s=.60); n=3 12-start exact KKT 0 violations
  (min `.15332`); S62/S65 valid KKT only at s=.60 (ratios `.12730/.13719`,
  both >1/8 and <1/7), for s<.60 off-support slack negative. **No exact
  rational KKT falsifier of TRMI(1/8); no violation found.**
- **No global certificate/counterexample; corridor unchanged; no
  finite-only Theta claim.**
