# c7-e-w5 — Phase 22: independent R_J evaluator, collision moments, and valid/invalid `−ln` moment bounds

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-134` (phase 22).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase22_report.json/.txt`).
**Status:** `partial` — independent `R_J` evaluator matches all known values
(within 3e−6); **H u1 min `.0812512111`**; all 19 rows positive; tensor
additivity verified. Collision moments and truncated `−ln` series computed.
**Critical audit:** the brief's proposed variance/second-moment bound
`R_J≥Σ(1−E C_i)+½ΣVar+…` is **FALSE**; `K2` using `E[(1−C)^k]` lower-bounds
`R2`, not `R_J`, and exceeds `R_J` at 13/19 rows (e.g. p1 `.220217>.2049999`).
The valid mean-Taylor bound uses `z_i=1−E C_i`: `J_K=Σ_iΣ_{k≤K}z_i^k/k−target
≤R_J`; `J_1` fails H (`−.037884`), **`J_2` positive on all rows, min H
`+.04705074`**. No negative `R_J`/counterexample; no proof uniform positivity;
no unconditional Θ; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase22_harness}.py`,
`outputs/ptc_phase22_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase22_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: prefix tree under q; `q_i` sequential 7-symbol conditionals;
`C_i=Σq_i²`; target `=μln(1/s)=nΛln(1/s)`;
`R_J=Σ_i−ln(E C_i)−target`; `R2=Σ_iE[−ln C_i]−target`;
`R_J≤R2≤R_phi≤H−L` (valid).

---

## 1. R_J table — independent values (all positive)

| candidate | n | R_J | per-n | E C levels |
| :--- | ---: | ---: | ---: | :--- |
| p1 u1 | 1 | **.204999903** | .204999903 | [.709737] |
| p2 u1 | 2 | **.234696531** | .117348266 | [.739722,.850667] |
| p1² u1 | 2 | .409999807 | .204999903 | [.709737,.709737] |
| p1³ u1 | 3 | .614999710 | .204999903 | [.709737×3] |
| p1⊗p2 u1 | 3 | .439696435 | .146565478 | [.709737,.739722,.850667] |
| **H u1** | 3 | **.0812512111** | **.027083737** | [.587847,1,1] |
| H s=.6 | 3 | .166621057 | .055540352 | [.533161,1,1] |
| uniform n1 | 1 | .703599411 | .703599411 | [.362994] |
| uniform n2 | 2 | 1.407198822 | .703599411 | [.362994×2] |
| uniform n3 | 3 | 2.110798232 | .703599411 | [.362994×3] |
| S62 s=.6 | 3 | .210744610 | .070248203 | [.770136,.874110,.929762] |
| S65 s=.6 | 3 | .232441664 | .077480555 | [.759284,.856054,.932274] |
| p* s=.6 | 3 | .252733911 | .084244637 | [.831871,.859100,.890986] |
| n2 S20 s=.6 | 2 | .193388709 | .096694355 | [.803039,.880569] |
| n1 BranchA s=.6 | 1 | .208504672 | .208504672 | [.721824] |
| H×H n6 u1 | 6 | .162502422 | .027083737 | [.587847,1,1]×2 |
| p1⁴ n4 u1 | 4 | .819999614 | .204999903 | [.709737×4] |
| p2² n4 u1 | 4 | .469393063 | .117348266 | [.739722,.850667]×2 |
| p1²⊗p2 n4 u1 | 4 | .644696338 | .161174085 | [.709737,.709737,.739722,.850667] |

- **Min H u1 `R_J=.0812512111`** (per-n `.027083737`); H×H `.162502422=2H`;
  H s=.6 `.166621057`; no negative or below-H point found.
- **Tensor additive:** R_J(p⊗r)=R_J(p)+R_J(r); verified H×H, p1⁴ (4×p1),
  p2² (2×p2), p1²⊗p2; C_i sequence/moments concatenate.

---

## 2. Collision moments and truncated `−ln` bounds

For each path/prefix, computed `E C_i`, `E C_i²`, `Var(C_i)`,
`Cov(C_i,C_j)`, `E[(1−C_i)^k]` (k≤12). Key rows:
- H u1: `EC=[.587847,1,1]`, `Var≈0` all levels (C2,C3 deterministic; C1
  constant across x); max Cov≈0. H×H n6: EC sequence repeated; Cov≈0.
- p1: EC=.709737, Var=.0513769; p2: EC=[.739722,.850667],
  Var=[.0421436,.0369240], max|Cov|=.0117576.
- S62: EC=[.770136,.874110,.929762], Var=[.0323577,.0354449,.0235204],
  max|Cov|=.00881224; S65 similar; p* Var≈[.04150,.03243,.03047],
  max|Cov|≈.0097468. Uniform n3: EC=.362994 each, Var≈0.

**Two distinct `−ln` expansions — do not mix:**

1. **Valid for `R_J` (mean Taylor):** `z_i=1−E C_i∈[0,2/3]`;
   `−ln(E C_i)=Σ_{k≥1}z_i^k/k`. Truncation
   `J_K=Σ_iΣ_{k=1}^K z_i^k/k−target ≤R_J`. Verified `J_K≤R_J` all rows.
   - `J_1=Σ(1−EC)−target`: H `−.037884` (fails), H×H `−.075768` (fails);
     linear alone insufficient.
   - **`J_2` positive on ALL 19 rows**, min H `+.04705074`; H×H
     `+.09410149`; p1 `.19452844`; p2 `.22613`; H s=.6 `.113497`; S62/S65/p*
     positive; J3/J12 approach exact R_J (H J3 `.070388`).
     This bound uses only means `E C_i` (no variance). No uniform proof that
     `J_2>0` for all window minimizers.
2. **Valid for `R2` only (expectation Taylor):**
   `K2=Σ_iE[(1−C_i)+(1−C_i)²/2]−target`. Since `E[−ln C_i]≥K2` pointwise
   truncation, `K2≤R2`; **not** ≤`R_J` in general because
   `R2≥R_J`. Computed `K2≤R2` all rows, but **`K2>R_J` at 13/19 rows**:
   p1 `.220217>.2049999`; p2 `.265648>.2346965`; p1² `.440434>.4099998`;
   p1³ `.660651>.6149997`; p1⊗p2 `.485865>.4396964`; S62 `.250644>.2107446`;
   S65 `.273428>.2324417`; p* `.301609>.2527339`; S20 `.227883>.1933887`;
   BranchA `.223424>.2085047`; p1⁴ `.880867>.8199996`; p2²
   `.531297>.4693931`; p1²⊗p2 `.706082>.6446963`.
   `K2≤R_J` only at H/Hdef/H×H/uniform-like rows (where variance/levels
   vanish or gap small). Hence the brief's proposed variance lower bound on
   `R_J` is **false**; variance terms lower-bound `R2`, not `R_J`.
   At H `K2=.047051` equals J2 because Var=0; at W=nonconstant points K2
   overshoots R_J but remains below R2.

---

## 3. Phase-22 audit

- **w3 `01_moment_bounds.json`:** numerical R_J/K2 rows match ours; min H
  `.081251`; BUT its definition claims
  `K2=ΣE[(1−C)+(1−C)²/2]−target ≤ R_J`, which is **false** — rows p1
  `.220217>.2049999`, p2, p1³, S62, p* etc show `R_J−K2<0`. Flagged; this
  K2 is a bound on R2 only. w3's min K2/B2 values correct as R2-type bounds.
- **w4 `collision_moments.json`:** correctly separates `RJ_series_lower`
  (mean-Taylor z=1−EC, matches our J_K: p1 K2 `.194528`, H `.047051`) from
  `R2_moment_lower` (matches our K2 `.220217` etc; w4 R2 from moments K10
  `.263640` vs exact `.263963`, truncation). `linear_RJ_bound_negative=[H,
  HxH]`, `K2_RJ_bound_negative=[]`, `kmin_RJ_max=2`, `any_RJ_le_zero=[]`;
  all consistent with our audit. w4's K2 mean positive at all tested rows.
- **w1/w2:** outputs inventoried; w1 rj_bound/optimize_rj etc present;
  w2 no output at run time. No independent negative R_J claim accepted;
  known table all positive; no below-H/negative found in our evaluation.
- **No proof** of uniform `J_2>0` (mean collision lower bounds) or `R_J≥c n`;
  no KKT/moment variance proof valid for R_J (variance bound is for R2);
  no negative R_J/counterexample found. No unconditional Θ claim; corridor
  unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-22 brief, PHASE20/21 syntheses; phase-5 w1 n2_minimizers;
phase-0 pstar/W6 supports; phase-22 w3 `01_moment_bounds`, w4
`collision_moments`, w1/w2 output inventory. Writes only in this member dir.
