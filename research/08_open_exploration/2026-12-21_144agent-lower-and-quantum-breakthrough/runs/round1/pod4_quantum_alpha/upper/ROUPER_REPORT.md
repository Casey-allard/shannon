# Pod 4 Upper — Round-1 Report (`ROUPER_REPORT`)

| Field | Value |
| :--- | :--- |
| Tree / tasks | `tree-cf3b9aaf4be9b9c1` / `lq-pod4`; shared task `task-25` |
| Pod / half | `pod4_quantum_alpha` / **upper** |
| Round | 1 (2026-12-21 campaign) |
| Lead | `lq-pod4-upper` |
| Roster | **12 seats** = 1 lead + 11 direct workers (`ROSTER.json`, `ROSTER.md`) |
| Mission | Prove `alpha*(C7 ⊠²) ≤ 10` (or rigorous falsifier/obstruction) via degree-4 NPA with explicit 2×2 clique localizers and via the Gap Lemma `Σ_Q d(Q) ≥ 9` |
| Evidence | `ROUPER_REPORT.json` (machine-readable), `agents/*/submission.json`, runnable scripts + captured outputs |
| Scope | Writes only under `.../pod4_quantum_alpha/upper/`; no git; no protected paths; `CUDA_VISIBLE_DEVICES=""`; `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; **zero SCS-only claims** |

## 0. Bottom line (honest proof status)

**`alpha*(C7⊠²) ∈ {10,11}` remains open after Round 1.** The upper half did **not**
obtain a certified exclusion of `m=11`, did **not** obtain a degree-4 CLARABEL
primal/dual solution, did **not** construct an `m=11` protocol, and did **not**
prove the Gap Lemma `Σ_Q d(Q) ≥ 9`. The sharpest upper bound certified in this
half remains the theta/Beigi floor `alpha*(C7⊠²) ≤ ⌊θ(C7)²⌋ = 11`
(`θ(C7)² = 11.006915699018139`; CLARABEL `θ′ = 11.006915829155902`,
duality gap `2.29e-9`). The sharpest proved global Gap bound remains `D ≥ 5`
from theta; since `D = 49 − 4m ≡ 1 (mod 4)`, the entire gap is the exclusion of
`D = 5`.

New exact / partial results delivered:

1. **Exact degree-4 NPA reduction** (w01, w02, w03; independently cross-checked):
   orbit slots `k=1..4` are `(1,17,371,33784)` at `m=10,11`; sum-rule ranks
   `(0,1,23,2340)`, leaving **31,809 free moment parameters** (31,444 before all
   equalities depending on convention; w01/w02 agree on the free count).
   Raw `M_4` decomposes under `S_m×D4` into **20 Hermitian blocks**, max block
   **1592**, `Σ size² = 8,475,301`; the un-merged full-`Aut` `M_2` has **80
   blocks**, max 148, `Σ size² = 226,483`. The full degree-4 symmetric SDP is
   **not tractable** with CLARABEL in this environment.
2. **Explicit degree-4 2×2 clique localizers and minimal lift** (w06, w02):
   `K_i(Q) = [[L_{H²}, L_{H B_i(Q)}], [L_{B_i(Q)H}, L_{B_i(Q)²}]] ⪰ 0` with
   `B_i(Q)=Σ_{u∈Q} A_i^u`, new degree-4 functionals
   `X=τ(A_b H² A_c)`, `T=τ(A_b H B_0(Q0) A_c)`, `E=τ(A_b B_0(Q0)² A_c)`;
   **4,957 real parameters**, doubled blocks
   `[42,20,12,6,24,12,24,12,48,24]`; full-vs-reduced reconstruction at `m=3`
   matches to `7.73e-12`. This lift was **built but not solved** before lock-in.
3. **Normalization/algebra corrections** (w06, w09, w03): `τ=Tr/d, τ(1)=1,
   τ(H)=1/d`; **`τ(HX)=τ(X)` is invalid** in general; **`Σ_i A_i(Q) ⪯ H` is
   false for non-uniform `H`** (explicit full `m=2` protocol counterexample with
   `H−V_Q` eigenvalue `−1/4`). Only `0 ⪯ A_i(Q) ⪯ H`, `A_i(Q)A_j(Q)=0`,
   `d(Q)≥0`, `Tr V_Q ≤ Tr H`, and `R_Q²⪰0` (not `R_Q⪰0`) are valid.
4. **CLARABEL receipt pipeline** (w04, w05): explicit-form primal/dual receipt,
   Farkas/phase-I/scaling machinery, verified conic conventions. Degree-3
   `m=10` positive control reproduced numerically (own receipt: primal
   `p*=0.02040816326585`, dual `D=0.02040816329158`, gap `2.57e-11`, primal
   min eig `−1.19e-12`, dual min eig `−3.93e-9`, stationarity `3.22e-7`);
   exact rational Hales primal at `m=10` satisfies equalities/inequalities
   exactly (`p=1/49`), but exact PSD passes only 9/12 blocks because stored
   reduced blocks are floating-point approximations. **No exact dual certificate.
   No degree-4 receipt.** `m=11` remains undecided.
5. **Falsifier / extraction** (w08): no exact `m=11` operator/POVM tuple. Exact
   obstructions on the old degree-3 SCS `p=0.0005` pseudo-moment:
   `d=1/(49p)=40.816` non-integer, purity `Tr(H²)=S/p=0.0281902` gives `d≥36`,
   moment rank 530 gives `d≥24`; a rank-16 GNS truncation yields a near-feasible
   PSD `16×16` candidate with orthogonality residual `4.90e-6` (not exact).
   Commuting/diagonal protocols are rigorously excluded for `m=11`
   (`α(C7⊠²)=10` exact MILP).
6. **Gap Lemma operator inequalities** (w07): new proved local lemmas
   **L3** `ψ ≥ ||R||₁²/(1+√t)² ≥ (1−√t)²` and **L4**
   `0≤u=Tr(B²)≤s=Tr(HB)≤(ρ+u)/2≤ρ≤1`, `t≤F≤√t`, `F≥√u`, `F²≥u`, plus exact
   global sum rules `Σ_Q V_Q=4mH`, `Σ_Q R_Q=DH`; eight natural candidates
   refuted with explicit local matrices (`||R||₁≤2d`, `F²≥Tr(HB)`, …).
7. **Strip-defect reduction** (lead, verified by w07/w08/w10): for row-pair
   `P_a={rows a,a+1}`, `S_a:=Σ_b d(Q_{a,b}) = 7 − 2 Tr V_{P_a}` and
   `D=Σ_a S_a=49−4m≡1 (mod 4)`; hence `S_a≥1` for every row-pair
   (equivalently `Tr V_{P_a}≤3`) ⇒ `D≥7` ⇒ `D≥9` ⇒ `m≤10`. So the single
   sufficient target is a 2×7 **strip inequality**. Exact strip-local attainment
   `Tr V_P=3` was constructed in `d=3` (subspace dims `[2,1,2,1,1,1,1]`);
   no strip-local `>3` was found. One-message-per-column projection families
   attain `Σ rank P_b = 3d` (`d=4`, ranks `[1,2,2,2,1,2,2]`), and all tested
   `Σ rank > 3d` patterns have positive orthogonality-defect floor
   `≈0.3466` (numerical only, not a proof). `θ(strip)=3.317667>3`,
   pairwise-trace LP `=3.5`, scalar clique LP allows `m=12`.
8. **Red-team audit** (w11): 0 `npa_degree4` manifests, 0 CLARABEL degree-4
   certificates, 0 SCS-only claim flags, 0 overclaim flags. w11's audit cutoff
   was 22:13 EST (7/11 submissions present then); the lead's final check after
   all seats finalized confirms **all 11 workers have `submission.json`,
   `README.md`, runnable scripts and outputs**.

## 1. Seats and deliverables (12 total)

| seat | agent | status in `submission.json` | core result | dir |
|---:|---|---|---|---|
| 1 | `lq-p4u-w01` | computer-assisted (exact arithmetic) | Degree-4 reduction: mod-p ranks `(0,1,16,1035)` m=2, `(0,1,23,2138)` m=3, `(0,1,23,2340)` m=10/11; free params 19,847 / 30,276 / 31,809; `M_4` 20 blocks max 1592; no independent degree-4 clique-localizer PSD beyond `M_4`. | `agents/lq-p4u-w01/` |
| 2 | `lq-p4u-w02` | computer-assisted (exact arithmetic) | Exact `Aut(C7²)` 20 irreps, `Σd²=392`; full `M_2` 80 blocks max 148; 31,444 free vars; tractable 4,957-var clique lift specified; **not solved**. | `agents/lq-p4u-w02/` |
| 3 | `lq-p4u-w03` | computer-assisted (exact arithmetic) | Independent verification: 15 PASS / 3 INFO / 4 NOT_AVAILABLE / 0 real FAIL; w01 counts cross-check PASS; baseline 540×540 reconstruction reproduced; SCS-only rejected; no degree-4 receipt to verify. | `agents/lq-p4u-w03/` |
| 4 | `lq-p4u-w04` | numerical | Explicit-form CLARABEL dual receipt pipeline; degree-3 m=10 numerical receipt (gap 2.57e-11, dual min eig −3.93e-9); exact rational Hales primal (`p=1/49`); no exact dual; no degree-4 receipt. | `agents/lq-p4u-w04/` |
| 5 | `lq-p4u-w05` | numerical | Direct-CLARABEL API, scaling/phase-I/Farkas machinery; degree-3 m=10 control reproduced (`AlmostSolved`, `p=0.020408163408`); degree-4 minimal instance built (412 vars mode X / 4,957 full K); **m=11 SDP aborted by wrap-up, no result**. | `agents/lq-p4u-w05/` |
| 6 | `lq-p4u-w06` | numerical | Exact 2×2 clique-localizer algebra, corrections (`τ(HX)≠τ(X)`, `V_Q≰H` counterexample), `K_i(Q)` master localizer, 4,957 vars / doubled blocks, m=3 validation 7.73e-12; **no CLARABEL status** (m=3 attempt killed after ~6m26s). | `agents/lq-p4u-w06/` |
| 7 | `lq-p4u-w07` | proved (written proof) — local only | Proved L3/L4 local operator inequalities valid for indefinite `R_Q`, exact global sum rules; refuted 8 candidates with explicit matrices; strip reduction verified; strip equality attained; **global W1/W2 open**. | `agents/lq-p4u-w07/` |
| 8 | `lq-p4u-w08` | numerical | No exact m=11 tuple; exact obstructions on the degree-3 SCS pseudo-moment; near-feasible rank-16 GNS candidate (residual 4.90e-6); commuting m=11 excluded; projection strips `Σr≤3d` numerically with loss floor ≈0.3466. | `agents/lq-p4u-w08/` |
| 9 | `lq-p4u-w09` | computer-assisted (exact arithmetic) | Independent baseline audit 52/52 checks pass; 392 slots, blocks `[21,10,6,3,12,6,12,6,24,12]`+`[50,49]`, rank 24/27; prior art: α*≤11 (Beigi), α_q=10 not α*, Mergen claim unverified; no published degree-4 NPA calc located. | `agents/lq-p4u-w09/` |
| 10 | `lq-p4u-w10` | numerical | No alternative route below 11; θ/θ′/Delsarte = 11.0069; θ(strip)=3.3177>3; pairwise trace LP=3.5; scalar LP 12.25 (m=12 feasible); degree-4 dual raw invariant parameter count 175,943. | `agents/lq-p4u-w10/` |
| 11 | `lq-p4u-w11` | numerical (red-team audit) | Receipt checker + self-tests 7/7; baseline m=10 CLARABEL reproduced bit-for-bit; baseline m=11 SCS pseudo-moment min eig −1.9203529896e-9 (SCS-only, rejected); 0 npa_degree4 manifests/certificates; scope clean, 0 pycache/pyc. | `agents/lq-p4u-w11/` |
| 12 | `lq-pod4-upper` | computer-assisted (exact arithmetic) | Lead: strip-defect arithmetic, projection probe, integration, `ROUPER_REPORT.md/json`, `ROSTER.json`, final verifier check. | `agents/lq-pod4-upper/` |

## 2. Degree-4 NPA thrust — exact specification, receipts, status

### 2.1 Protocol, normalization, and corrected algebra

Unrestricted ensemble/CLMW form: finite-dimensional `H ⪰ 0`, `Tr H=1`,
`A_i^u ⪰ 0` (`i=1..m`, `u∈Z7²`), `Σ_u A_i^u = H`, and
`A_i^u A_j^v = 0` for `i≠j`, `u≃v` (equal or cyclic `L∞`-adjacent in
`C7⊠²`). The campaign normalization is `τ(X)=Tr(X)/d`, `τ(1)=1`,
**`τ(H)=1/d`**, so `τ(HX)=τ(X)` is **not** a valid reduction. Consequence:
degree-4 functionals with `H` insertions (`X=τ(A_b H² A_c)`,
`T=τ(A_b H B_0(Q0) A_c)`) are new and must be kept. Also `Σ_i A_i(Q) ⪯ H`
is false for non-uniform `H`; only `Tr V_Q ≤ Tr H` (i.e. `d(Q)≥0`), the
individual bounds `0⪯A_i(Q)⪯H`, the zero products `A_i(Q)A_j(Q)=0`, and the
square `R_Q²=(H−V_Q)²⪰0` are valid localizers.

### 2.2 Exact reduction counts (three independent implementations)

- Group `Aut(C7²)` order **392**, vertex stabilizer **D4** order 8, multiplicities
  `(A1,A2,B1,B2,E) = (10,3,6,6,12)`; character table 20 irreps, `Σ dim²=392`.
- Cyclic+reversal real moment slots by degree `k=1..4`:
  `m=2: (1,17,317,20564)`, `m=3: (1,17,371,32049)`, `m=10,11: (1,17,371,33784)`.
  The `k=3` count `371` matches the old baseline (`109+208+54`).
- Homogeneous message-sum-rule ranks: `(0,1,16,1035)` (m=2),
  `(0,1,23,2138)` (m=3), `(0,1,23,2340)` (m=10,11); total free degree ≤4
  moment parameters **19,847 / 30,276 / 31,809** (w01, exact rank mod
  `1,000,000,007`; w02 counts 31,444 free for a slightly different equality
  convention; both agree the full SDP is huge). w03 independently matched the
  slots and ranks (m=2 rank cross-checked; m=3/10/11 k=4 rank reported by w01,
  not independently recomputed by w03).
- Raw `M_4` on reduced words of length ≤2 (index dim 242,551 at `m=11`):
  w01 `S_m×D4` **20** Hermitian blocks, sizes
  `triv (595,510,551,551,1102)`, `std (853,741,796,796,1592)`,
  `[m−2,2]` and `[m−2,1,1]` each `(259,231,245,245,490)`; max 1592,
  `Σ size² = 8,475,301`. w02/w03 full-`Aut` `M_2`: **80** blocks, max 148,
  `Σ size² = 226,483`, dim 291,061 (m=11) / 240,591 (m=10) — different
  decomposition stages (full word space vs zero-product-reduced), both consistent.
- Localizer blocks for one representative site: orders
  `[21,10,6,3,12,6,12,6,24,12]`, sum 112; plus degree-2 blocks `[50,49]`.
- **Tractability verdict:** full degree-4 symmetric SDP ≈31.8k variables,
  20 blocks up to 1592 (Σm³≈8.4e9) is not solvable here with CLARABEL.

### 2.3 Explicit 2×2 clique localizers at degree 4

For `Q0={(0,0),(0,1),(1,0),(1,1)}`, `A_i(Q)=Σ_{u∈Q} A_i^u`,
`B_i(Q)=A_i(Q)` (w06 notation), the degree-3 clique localizers
`L_{B_i(Q)}`, `L_{H−B_i(Q)}` are sums of site localizers (redundant). At degree
4 the genuinely new master block is

```
K_i(Q) = [[ L_{H^2},            L_{H B_i(Q)} ],
          [ L_{B_i(Q) H},       L_{B_i(Q)^2} ]]  ⪰ 0,
```

equivalently `L_{(cH+dB_i(Q))²} ⪰ 0` for all real `c,d`; it yields
`L_{B_i(Q)²}`, `L_{(H−B_i(Q))²}`, `L_{H²}` by principal/compressed blocks.
New degree-4 moments: `X[b,c]=τ(A_b H² A_c)`,
`T[b,c]=τ(A_b H B_0(Q0) A_c)`, `E[b,c]=τ(A_b B_0(Q0)² A_c)`.
Symmetry `H0=S_{m−1}×D4(Q0)`, D4 multiplicities `(10,3,6,6,12)`; blocks plain
`[21,10,6,3,12,6,12,6,24,12]`, doubled `K`
`[42,20,12,6,24,12,24,12,48,24]`. Orbit counts at m=10,11: `X` 20 real,
`E` 1463 active real (1625 orbits, 162 zero), `T` 1541 active complex = 3082
real (1625 orbits, 84 zero); old 392 + new 4565 = **4957 variables**. Full-vs-
reduced m=3 check: spectrum error `7.73e-12`, Hermiticity 0, dimension 296.
The lift is a compression of the full `M_4`; `M_4` is the only genuinely new
PSD object at D=4. **No CLARABEL status was obtained for this lift** (m=3
CVXPY/CLARABEL attempt killed after ~6m26s under load; m=10/m=11 not run).

### 2.4 CLARABEL results and receipts (zero SCS-only claims)

- **Degree-3 m=10 positive control:** old CLARABEL `optimal_inaccurate`,
  `p=0.02040816326787014≈1/49`, all blocks PSD within `1e-8`; reproduced bit-for-bit
  by w11. w05 direct-CLARABEL: `AlmostSolved`, 16 iters, `p=0.0204081634079`,
  eq residual `4.29e-13`, ineq violation `6.99e-9`, primal min eig `−1.22e-12`,
  dual objective `0.0204081714155`, dual min eig `−1.20e-6`, stationarity `1.0e-4`
  (numerical only, not exact). w04 explicit-form receipt: primal
  `0.02040816326585`, dual `0.02040816329158`, gap `2.57e-11`, max eq residual
  `1.76e-12`, max ineq violation `2.66e-11`, primal min eig `−1.19e-12`, dual
  min eig `−3.93e-9` (`E_triv`), `λ_min=5.97e-11`, stationarity `3.22e-7`,
  `zᵀs=5.50e-10`; passes numeric flags at 1e-6, fails strict dual PSD at 1e-8/1e-9.
- **Degree-3 m=11:** still no certificate. Old unscaled CLARABEL
  `SolverError/NumericalError` (w11 fresh run: `SolverError`, no x, 146 s);
  scaled fixed `p=0.001` `optimal_inaccurate` with min eig `−1.09e-6`; SCS
  `p=0.0005` near-feasible pseudo-moment has worst block eig
  `−1.9203529896e-9` (full L `−1.9203529896e-9`, M min `−1.661932e-12`,
  equality residual `3.82e-13`), SCS-only and **rejected** as a certificate.
  `x=0` is always primal feasible, so primal infeasibility cannot occur; no dual
  Farkas certificate was obtained.
- **Degree-4:** no CLARABEL primal/dual solution, no objectives, no residuals,
  no dual-eigenvalue receipt, no `npa_degree4` manifest. Pod 6's shared verifier
  (`checks/verify_lower_and_quantum.py --schema`) requires exactly such a
  manifest (level 4, CLARABEL-only, dual_receipt `threshold=11`, positive margin
  `>=1e-6`, `psd_min_eigenvalues`, `residuals<=1e-6`); **0 manifests were
  produced** because there is no certificate.
- **Exact-rational attempt (w04):** symmetry-averaged Hales primal at m=10,
  `S=[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]`, `p=1/49`,
  35 nonzero slots, common denominator 282240; exact Fractions give 54/54
  equality residuals 0 and max inequality violation 0; exact PSD on
  `2^-44`-rationalized block data passes 9/12 blocks, fails `A1_triv,A1_std,
  M2_triv` only from float64 rounding of irrational D4 eigenvectors. Exact
  dual-rational reconstruction was implemented but not executed (raw duals not
  persisted). **No exact certificate.**

### 2.5 Falsifier / extraction and restricted classes (w08)

No exact `m=11` tuple. Exact necessary identities for any protocol:
`p=1/(49d)`, `S=Tr(H²)/(49d)`, so the old SCS `p=0.0005` point forces
`d=40.816` non-integer and `Tr(H²)=0.0281902 ⇒ d≥36`; `rank(M2)=530` (540−10
message-sum zero modes) ⇒ `d²≥530`, `d≥24`. Rank-`r` GNS truncation: `d=4,r=16`
gives PSD `G_a` (min eig `+1.63e-6`), message sums equal `H₀` (`max diff
8.7e-17`, `Tr H₀=0.46224`), but confusable-pair products max `4.895e-6` (not
exact, needs polish or a no-go proof). Commuting/diagonal protocols excluded for
m=11 via exact MILP (`α(C7⊠²)=10`, 196 edges, HiGHS optimal). Covariant ansatz:
vertex-transitive covariance forces `d≥11`; irreducible `Aut(C7²)` reps have
dims `{1,2,4,8}`. Explicit `D=5` local models exist for positivity/trace
constraints, but adding all per-square cross-message products enforces global
orthogonality.

## 3. Gap Lemma thrust — operator inequalities and strip reduction

Status: `W1 Σ_Q d(Q) ≥ 9` and `W2 Σ_Q ψ(Q) ≥ 9` remain **open** for `n=7`.
No global `m=11` (`D=5`) protocol was constructed.

**Proved local lemmas (valid for indefinite `R_Q`; complete proofs in w07 README):**
`d(Q)=Tr R_Q≥0`; `ψ(Q)=||H^{1/2}−V_Q^{1/2}||₂² ≤ d(Q)`;
`Tr(R_+)≤1`, `Tr(R_-)≤1−d`, `||R||₁≤2−d`; **L3** reverse Powers–Størmer
`ψ ≥ ||R||₁²/(1+√t)² = (p+q)²/(1+√(1−d))² ≥ (1−√(1−d))²`; **L4**
`0≤u=Tr(B²)≤s=Tr(HB)≤(ρ+u)/2≤ρ=Tr(H²)≤1`, `t≤F=Tr(H^{1/2}B^{1/2})≤√t`,
`F≥√u`, `F²≥u`. 5000 valid local samples (3011 indefinite `R`), 0 violations
of all proved candidates (max roundoff 2.2e-15).

**Exact global sum rules:** `Σ_Q V_Q=4mH`, `Σ_Q R_Q=DH`,
`Σ_Q Tr(H V_Q)=4mρ`, `Σ_Q Tr(R_Q)=D`, `Σ_Q Tr(R_Q V_Q)≥0`,
`Σ_Q Tr(R_Q²)≤Dρ`; residuals `≤2.2e-14` on six explicit protocols. Hales
`n=7`: `D=Σψ=9` (W1/W2 saturated); `n=5`: `D=Σψ=5` (both false, explaining
`n≥7`); fractional/noncommuting `m=1` protocols give `Σψ<D`.

**Refuted candidates (explicit matrices in `w07/outputs/gap_operator.json`):**
`||R||₁≤2d` (44/5000 violations, max 0.121, worst ratio 3.43; old witness 16.97),
`F²≥Tr(HB)` (685), `ψ≤2d−||R||₁` (67), `p≥2q` (18), `F≤Tr(HB)` (5000),
`Tr(HB)≥(TrB)²` (1310), `Tr(B²)≥(TrB)²` (4422), `ψ≥d/2` (1619).

**Strip-defect reduction (lead; verified w07/w08/w10):** with
`P_a = rows {a,a+1}`, `Q_{a,b}` the 7 squares in `P_a`,
`S_a := Σ_b d(Q_{a,b}) = 7 − 2 Tr V_{P_a}`; each square belongs to exactly one
row-pair and each strip vertex lies in exactly 2 squares; `D=Σ_a S_a=49−4m≡1
(mod 4)`. Hence `S_a≥1` for every row-pair ⇔ `Tr V_{P_a}≤3` ⇒ `D≥7` ⇒
`D≥9` ⇒ `m≤10`. General odd `n`: strip bound `(n−1)/2` gives `D≥n` and the
Hales bound. At the symmetric degree-3 `m=11` pseudo-moment every `d(Q)=5/49`,
so `S_a=5/7<1`: the missing degree-4 tightening must lift `S_a` to at least 1.

**Strip-local / projection investigations:** exact strip-local attainment
`Tr V_P=3` in `d=3`, `H=I₃/3`, subspaces of dims `[2,1,2,1,1,1,1]` with
consecutive orthogonality (so any strip-local upper bound is ≥3). No strip-local
`>3` found. One-message-per-column projection subfamily: explicit `d=4`
attainment `Σ rank P_b=12=3d` (`[1,2,2,2,1,2,2]`); all tested `Σ rank>3d`
patterns for `d=4..9` have positive orthogonality-defect floor `≈0.346609`
(multiples thereof) — a numerical conjecture `Σ rank P_b≤3d`, **not a proof**
(lead probe `strip_projection_probe*.py`; independently reproduced by w08 on
`d=1..9` with loss floor ≈0.3466 and by w07 `strip_search.py` for d=3..6 top
patterns, no feasible `>3d`). `θ(C7[K2])=3.317667>3`; pairwise-trace
expectation LP `=7/2`; scalar clique LP allows `m=12` (`D=1`). Thus no tested
theta/trace/LP relaxation proves the strip inequality.

**Alternative routes (w10):** best bound `⌊θ′⌋=11`; θ/θ′/Delsarte LP all
`11.0069157`; no alternative below 11. Degree-4 dual certificate structure:
`D−9 = ⟨X,M^(2)⟩ + ⟨Y,L_{a0}⟩ + Σν_e(E_e x−b_e) + Σμ_j g_j(x)` with
`X,Y⪰0`, `μ≥0`; at `m=11` constant `D−9=−4`; raw `S_m×Aut`-invariant dual has
174,277 (X) + 1,666 (Y) + multipliers = 175,943 real parameters — not
low-dimensional; a restricted small-block ansatz would be needed.

## 4. Verification, audit, and scope ledger

- **w03 independent verification** (`outputs/verify.json`): 15 PASS, 3 INFO,
  4 NOT_AVAILABLE, 0 real FAIL (the single "FAIL" entry `D_VQ_le_H_counterexample`
  is the confirmation of the counterexample to the false claim `V_Q≤H`).
  Verified: own orbit counts `k≤4` (33784 at m≥4), w01 count comparison,
  `M_2`/localizer block sizes, degree-3 equality ranks, baseline 540×540
  reconstruction, SCS-only rejection, degree-4 clique-localizer novelty
  (`L_{B²}`, `L_{(H−B)²}` new; `L_B`,`L_{H−B}` sums of site localizers).
  NOT_AVAILABLE: degree-4 SDP solution/receipt, independent k=4 rank, m=10
  primal vector from old JSON.
- **w09 independent baseline audit**: 52/52 checks pass; 392 slots, blocks
  `[21,10,6,3,12,6,12,6,24,12]` sum 112, M2 `[50,49]`, full dim 540, equality
  rank 24 on 50 rows (+3 closed-b zero rows = 27), nullity 365; full-vs-reduced
  residual `7.3e-15/9.96e-14/1.21e-13` at m=3/10/11; spectra match old
  implementation `≤1.42e-13`. Old campaign numeric content consistent; wording
  fragilities: rank 24 vs 27 depends on including 3 closed-b rows; old JSON
  stores no m=10 x-vector and no verbose m=11 NumericalError detail; m=10 is
  `optimal_inaccurate` numerical (exact feasibility rests on classical Hales);
  `−1.92e-9` is not m=11 feasibility.
- **w11 red-team audit**: receipt checker + selftests 7/7 PASS; 0
  `npa_degree4` manifests, 0 `sdp_receipt_v1` receipts, 0 certificates,
  0 SCS-only flags, 0 overclaim flags; baseline m=10 CLARABEL reproduced,
  baseline m=11 SCS pseudo-moment recomputed (`−1.9203529896e-9`, SCS-only
  rejected); no `__pycache__`/`.pyc`; all files under allowed upper locations.
  *Audit cutoff note:* w11's saved audit was taken at 22:13 EST with 7/11
  worker submissions present; the remaining four (`w01,w03,w04,w08`) finalized
  afterwards. The lead's final check (`ROUPER_REPORT.json` `seats`) confirms
  **12/12 seats have `submission.json` + `README.md` + scripts + outputs**.
- **Prior art (w09 `prior_art.md`)**: strongest established upper bound
  `alpha*(C7⊠²) ≤ ⌊θ(C7)²⌋ = 11` (Beigi arXiv:1002.2488v2; DSW/CLMW
  Schrijver variant collapses to θ on odd-cycle strong powers); classical
  lower bound 10 (Hales); bracket `{10,11}`. Projective `α_q(C7⊠²)=10` is not
  an α* upper bound. Mergen's author-site claim `α*=10` has only a 4-of-25-page
  preview, no proof/Lean/code located: **unverified, not refuted**. No published
  degree-4 NPA calculation for α*(C7⊠²) located.
- **Scope/safety:** all observed upper-half writes lie under
  `.../pod4_quantum_alpha/upper/`; no writes to old campaign, lower half, other
  pods, protected paths; no git operations; no `__pycache__`/`.pyc`; every
  script run with `CUDA_VISIBLE_DEVICES=""` and the mandated Python; no SCS-only
  claims or certificates.

## 5. What is proved vs numerical vs open

| Claim | Status |
| :--- | :--- |
| `alpha*(C7⊠²) ∈ {10,11}` | open; bracket unchanged |
| `alpha*(C7⊠²) ≤ 10` | **not proved**; no degree-4 CLARABEL certificate; no m=11 tuple |
| Exact degree-4 reduction counts (31,809 free params; 20 blocks max 1592; 80-block M2 max 148) | computer-assisted exact arithmetic, independently cross-checked (w01/w02/w03; w11 recomputed key counts) |
| Exact 2×2 clique-localizer algebra `K_i(Q)` / 4,957-var lift; m=3 reconstruction | proved algebra + numerical m=3 validation (7.73e-12) |
| Degree-4 CLARABEL primal/dual solution or dual-eigenvalue receipt | **not obtained** |
| Degree-3 m=10 CLARABEL feasibility | numerical reproduction (p≈1/49), classical Hales existence; exact rational equalities/slacks verified, exact PSD only 9/12 blocks due to irrational basis rounding |
| Degree-3 m=11 SCS p=0.0005 point | numerical pseudo-moment; SCS-only; rejected; min eig −1.92e-9 |
| Gap local lemmas L0–L4 + global sum rules | proved (written proof, self-verified; independent audit pending) |
| Gap W1 `Σ_Q d(Q)≥9`, W2 `Σ_Q ψ(Q)≥9` | **open/unproved** |
| Strip-defect reduction `S_a=7−2Tr V_{P_a}`, `D≡1 mod4`, `S_a≥1⇒D≥9` | exact arithmetic (lead; verified w07/w08/w10) |
| Strip-local bound `Tr V_{P_a}≤3` | **open/unproved**; exact attainment 3; no >3 found; projection numerical floor ≈0.3466 for `Σr>3d` |
| `θ(strip)=3.3177`, pairwise-trace LP 3.5, scalar LP 12.25 | exact/numerical diagnostics; insufficient for the target |
| Old degree-3 baseline reduction 392 slots / blocks / rank 24–27 | independently reproduced (w09, w03, w11) |
| No alternative route below 11; raw degree-4 dual 175,943 params | numerical/structural accounting (w10) |

## 6. What would be needed to close the decision

1. **Degree-4 NPA:** solve the minimal clique-localizer lift (4,957 vars,
   doubled blocks) or a full/sector relaxation with CLARABEL on an unloaded
   machine, with stable scaling/phase-I. A positive-margin dual objective
   `<11` (threshold 11, margin ≥1e-6) plus verified PSD dual blocks and
   residuals would give an `npa_degree4` manifest acceptable to Pod 6's shared
   verifier; alternatively a primal feasible `m=11` point would show the
   relaxation cannot exclude it (though not yet a code).
2. **Exact/interval receipt:** round/shift the numeric dual to exact rational
   PSD blocks in a rational symmetry basis, or give interval eigenvalue bounds
   with margin `ε·T_block + δ‖ν‖ < 4` at `m=11` (`D−9=−4`).
3. **Gap Lemma:** prove the strip inequality `Tr V_{P_a}≤3` (equiv. `S_a≥1`)
   or another global multi-clique operator inequality beyond L0–L4; local,
   theta, trace and scalar relaxations are provably insufficient
   (`θ(strip)>3`, LP 3.5, scalar LP m=12 feasible).
4. **Falsifier:** polish the rank-16 GNS near-feasible extraction
   (orthogonality residual `4.90e-6`) to `<1e-12` or prove a rank/dimension
   obstruction; or construct any exact m=11 POVM.

## 7. Reproduce / file map

Run from the upper directory:

```bash
# lead exact strip arithmetic
cd agents/lq-pod4-upper
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/strip_defect_arithmetic.py

# assemble machine-readable report
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/assemble_report.py
```

Key paths (under `runs/round1/pod4_quantum_alpha/upper/`):

- `ROSTER.json`, `ROSTER.md`, `COORDINATION.md`, `ROUPER_REPORT.md`, `ROUPER_REPORT.json`
- `agents/lq-p4u-w01/`: `d4_reduction.py`, `FORMULATION.md`, `outputs/reduction.json`, `README.md`, `submission.json`
- `agents/lq-p4u-w02/`: `scripts/run_clique_lift.py`, `scripts/save_structure.py`, `outputs/orbit_counts.json`, `outputs/block_structure.json`
- `agents/lq-p4u-w03/`: `d4_verify.py`, `outputs/verify.json`, `outputs/w01_crosscheck.json`
- `agents/lq-p4u-w04/`: `dual_receipt.py`, `explicit_sdp.py`, `npa2_explicit.py`, `exact_rational.py`, `outputs/dual_receipt.json`, `outputs/hales_exact_primal.json`
- `agents/lq-p4u-w05/`: `direct_sdp.py`, `npa3_data.py`, `clique_data.py`, `d4_conditioning.py`, `outputs/conditioning.json`
- `agents/lq-p4u-w06/`: `clique_localizers.py`, `notes/DEFINITIONS.md`, `outputs/clique.json`
- `agents/lq-p4u-w07/`: `gap_operator.py`, `outputs/gap_operator.json/log`, `README.md` (proofs), `strip_search.py`
- `agents/lq-p4u-w08/`: `falsifier.py`, `outputs/falsifier.json`, `outputs/strip_matrices.npz`, `README.md`
- `agents/lq-p4u-w09/`: `baseline_audit.py`, `outputs/baseline_audit.json`, `prior_art.md`
- `agents/lq-p4u-w10/`: `alt_bounds.py`, `outputs/alt_bounds.json`
- `agents/lq-p4u-w11/`: `receipt_checker.py`, `AUDIT.md`, `outputs/audit.json`, `outputs/baseline_clarabel_fresh.json`
- `agents/lq-pod4-upper/`: `scripts/strip_defect_arithmetic.py`, `scripts/strip_projection_probe*.py`, `scripts/assemble_report.py`, `outputs/strip_defect_arithmetic.json`, `outputs/strip_projection_probe*.json`, `README.md`, `submission.json`

Shared verifier check (read-only, Pod 6 owned):

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --schema
```

No `npa_degree4` manifest was submitted because no CLARABEL degree-4 certificate
exists.
