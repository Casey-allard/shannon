# c7-e-w5 — Phase 20: Bellman A/B backward & LP verifier; corrected nonproduct n6 mixture audit (`c_cap` retracted)

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-129` (phase 20).
**Harness status:** `PASS`, **4/4 checks** (`outputs/ptc_phase20_report.json/.txt`).
**Status:** `partial` — independent backward harmonic potentials for operators
A (`C`-collision) and B (path-probability) verified on 8 n3 candidates plus
H×H n6; terminal `V_n=1`, residual `TV−ρ³V<1e−9`; roots match `exp(−R+nc)`.
Independent LP on H/Hdef reproduces min roots. **Correction:** the nonproduct
n6 mixture `0.8 H×H+0.2 H2×H2` has **correct `R_full=.403201620267`**
(`C_full=.199885639488`, target `1.206808258269`), not `.11489899`;
**`c_cap=.01914983` is retracted**. `R_full/6=.06720027>c_H=.027083737`; at
`c_H` its root `=.786078<1`; H/H×H root `=1` at `c_H`; H remains tightest
per-coordinate. No `c_cap` update; no uniform proof; no unconditional Θ;
EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase20_harness}.py`,
`outputs/ptc_phase20_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase20_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `C_j=Σq_j²`; `q_j(Y_j)` path conditional probability;
prefix `u=(x,y_1..y_i)`, weight `w_u=p_x∏_{j≤i}q_j`;
`T_A V(u)=E[∏_{j=1}^3C_{i+j}V(u_{i+3})|u]`;
`T_B V(u)=E[∏_{j=1}^3q_{i+j}(Y_{i+j})V(u_{i+3})|u]`;
`ρ³=exp(−3Λln(1/s)−3c_H)`, `c_H=.027083737029551`.
Terminal `V_n=1`. Backward recursion `V_i(u)=ρ^{-3}T V(u)`; finite DAG gives
`TV=ρ³V` exactly and root weighted mean `=product/ρ^n=exp(−R+nc)` where
`product=E Z` for A (R_rep) and `C_full` for B (R_full), n multiple of 3.

---

## 1. Backward harmonic potentials and LP verification

**Backward potentials** (8 n3 candidates: H u1, Hdef s=.6, p1³, p1⊗p2,
uniform n3, S62, S65, p*; plus H×H n6):
- Terminal `V_n=1` all prefixes; max residual `|TV−ρ³V|<1e−9` at every
  tested prefix for both A and B.
- Root weighted mean `=exp(−R+nc_H)` verified:
  - **H u1:** A root `=1.000000`, B root `=1.000000` at `c_H` (saturation;
    H is tightest per-coordinate `R_full/3=.027083737`).
  - **H×H n6:** A root `=1.000000`, B root `=1.000000` at `c_H`
    (`R=6c_H=.162502422`).
  - Hdef s=.6: A=B root `=.9181726389` (`exp(−.166621057+.081251211)`).
  - Other n3: A/B roots vary and are generally `<1` at `c_H`
    (e.g. p1³ `exp(−.614999710+.081251211)=.5865`); roots nonconstant over x
    for non-symmetric candidates.
- **LP** (`scipy.optimize.linprog` HiGHS) for H u1 and Hdef s=.6:
  variables `V0(x)` (49 roots) and `V3(x,z)` (147 terminal prefixes),
  constraints `V0≥ρ^{-3}T V3`, terminal `V3≥1`, minimize weighted root.
  Min roots: H B/A `0.9999999999999999`; Hdef B/A `0.9181726388755288`,
  equal backward harmonic roots `<1e−7`; both A/B, LP success.
  Thus finite-DAG LP min-root equals harmonic `product/ρ³`; arbitrary-V
  Bellman is equivalent to the target, not an independent shortcut.
- Root arrays/stats stored in report JSON (`potentials`).

---

## 2. Nonproduct n6 mixture — corrected values (`c_cap` retracted)

Mixture `p=0.8 p_H⊗p_H+0.2 p_H2⊗p_H2`, `H=ker(1,2,3)`,
`H2=ker(1,2,4)`; support 4753, `p∈P6`, `m=theta^-6`, row sums
`(Wp)_x=theta^-6` (stationary/global).

| quantity | corrected true value | w2 double-p artifact |
| :--- | ---: | ---: |
| C_full | **.199885639488** | .266679625290 |
| target `μln(1/u)` | **1.206808258269** | same target |
| R_full | **.403201620267** | .114898988056 |
| R_full/6 | **.0672002700** | .0191498317 |
| c_cap=R_full/6 vs c_H | **.06720027 > .027083737** | claimed .01914983 |

- **Correct R_full `.403201620267`**; at `c_H` `B` root
  `exp(−R_full+6c_H)=exp(−.24069918)=.786078<1`. At `c_cap=R_full/6` root
  `=1`, but `c_cap=.06720027` is **larger** than `c_H`, so it does not
  tighten the target. **`c_cap=.01914983` retracted.**
- Cause of w2 error: `rowmix` weights `W_xy p_y` were passed to `add()`,
  which multiplied by `p_y` again, yielding normalized weights
  `∝W_xy p_y²` (double-count `p_y`). Reproducing that formula gives
  `C_full=.2666796253`, `R_full=.1148989881` exactly; using true
  `K_xy=p_yW_xy/m` gives `C_full=.1998856395`, `R_full=.4032016203`.
- Mixture R_rep (reported by lead/Pod V, not independently recomputed in our harness): `.50236505`; A root at c_H `exp(−R_rep+6cH)=.711868`. B root (independently verified) `.786078`; both <1 at cH.
- **H remains tightest per-coordinate** for R_full at `.027083737`; H/H×H
  saturate root 1 at `c_H`; mixture root `.786<1`; H2×H2 also has
  R_full=.162502422 (λ=0 product; not a counterexample). No point below
  H per-coordinate found in corrected audit.
- A vs B: A root uses `E Z` (R_rep), B root uses `C_full` (R_full); at
  H/Hdef/H×H and p1³ they coincide, but differ at p1⊗p2 (R_rep
  `.45855807` vs R_full `.46591458`), S62 (.23303594 vs .24157123), S65
  (.25151389 vs .25948500), p* (.22822529 vs .23834819). Path-probability
  B controls C_full/R_full; A controls E Z/R_rep.

---

## 3. Audit / status

- Phase-19/20 lead target update based on w2 mixture is **invalid** (double
  `p_y`); corrected independently and reproduced artifact. Pod V correction
  matches. No `c_cap=.01914983`; use `c_H=.027083737` only; H/H×H saturate.
- `bellman.LP_verifier` / `bellman.backward_potentials` / mixture /
  inventory checks all PASS. w1–w4 phase20 outputs inventoried; any LP root
  or c_cap claims relying on w2 mixture must be corrected to `.40320162`/
  root `.786078`/no c_cap; no admissible root<1 at H/H×H cH.
- No proof uniform `R_full≥c n`/`R_rep≥c n`; no negative R_full/counterexample
  after correction; no unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-20 brief + correction message, PHASE19 synthesis; phase-5
w1 n2_minimizers; phase-0 pstar/W6; phase-19 w2 `01_bellman.json`; phase-20
w1-w4 output inventory. Writes only in this member dir.
